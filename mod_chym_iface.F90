module mod_chym_iface

!-----------------------------------------------------------------------
!     Used module declarations
!-----------------------------------------------------------------------

  use, intrinsic :: iso_fortran_env
  use mpi
  use mod_chym_param
  use mod_chym_io
  use mod_chym_model
  use mod_chym_reservoir

  implicit none

  logical :: model_standalone

  private

!-----------------------------------------------------------------------
!     Public subroutines
!-----------------------------------------------------------------------

  public :: chym_init
  public :: chym_start
  public :: chym_run
  public :: chym_finalize

  contains

    subroutine chym_init(mpiCommunicator)
      implicit none
      integer, intent(in), optional :: mpiCommunicator
      integer :: iprov, ierr, irank, nproc
      character(len=256) :: namelistfile
      real(8) :: resadd

!-----------------------------------------------------------------------
!     Read configuration parameters
!-----------------------------------------------------------------------

      write(output_unit, *) 'This is CHYM - coupled runoff version'
      write(output_unit, *) 'Version coupled in RegCM-ES-1.0'
      write(output_unit, *) 'CHYM - Reading namelist files'

      if (present(mpiCommunicator)) then
        call mpi_comm_dup(mpiCommunicator,mycomm,ierr)
        if ( ierr /= 0 ) then
          write(error_unit,*) 'Cannot get communicator!'
          call mpi_abort(mpiCommunicator,100,ierr)
        end if
        model_standalone = .false.
      else
        call mpi_init_thread(mpi_thread_single,iprov,ierr)
        if ( ierr /= mpi_success ) then
          write(error_unit,*) 'Cannot initilize MPI'
          stop
        end if
        call mpi_comm_dup(MPI_COMM_WORLD,mycomm,ierr)
        if ( ierr /= 0 ) then
          write(error_unit,*) 'Cannot get communicator!'
          call mpi_abort(mpiCommunicator,100,ierr)
        end if
        model_standalone = .true.
      end if

      call mpi_comm_rank(mycomm, irank, ierr)
      if ( ierr /= 0 ) then
        write(error_unit,*) 'mpi_comm_rank Failure!'
        call mpi_abort(mycomm,3,ierr)
      end if
      call mpi_comm_size(mycomm, nproc, ierr)
      if ( ierr /= 0 ) then
        write(error_unit,*) 'mpi_comm_size Failure!'
        call mpi_abort(mycomm,4,ierr)
      end if

      if ( nproc > 1 ) then
        write(error_unit,*) 'CHyM for coupling runs on a single MPI process'
        call mpi_abort(mycomm,5,ierr)
      end if

#ifdef CPL
      namelistfile = 'chym.namelist'
#else
      call getarg(1, namelistfile)
#endif
      call read_config(trim(namelistfile))

!-----------------------------------------------------------------------
!     Initialize variables
!     Read parameter, restart and masking files
!-----------------------------------------------------------------------

      write(output_unit, *) 'CHYM - Initialize variables'
      call read_init()

      ! Reservoirs and lakes: locate the dams and lakes, fill the active
      ! ones found empty (cold start, or a restart written without them)
      ! and set the first release from the actual storage.
      call res_init(dnresv, dnlake, chym_year)
      if ( nres > 0 ) then
        resadd = res_fill(h2o, resfill)
        if ( resadd > 0.0d0 ) write(output_unit,'(1x,a,f10.3,a)') &
          'CHYM - Reservoirs and lakes initially filled with ', resadd*1.0d-9, &
          ' km3 (not counted in the budget)'
        if ( isread == 1 ) call res_rst_read(trim(dnini))
        call res_start(h2o)
      end if

!-----------------------------------------------------------------------
!     Open output files
!-----------------------------------------------------------------------

      write(output_unit, *) 'CHYM - Initialize output files'
      if (iswrit /= 0) then
        call chym_out_init()
        call chym_rst_init()
        ! the state of the release rule of the dams
        if ( nres > 0 ) call res_rst_def(chymrst%ncid, chymrst%dimid(3), &
                                         res_rst_vid)
      end if

    end subroutine chym_init

    subroutine chym_start(imon,iday)
      implicit none
      integer, intent(in) :: imon, iday

      write(output_unit, *) 'CHYM - Initializing data space'

      if ( isread == 1 ) then
        write(output_unit, *) 'CHYM - WARM RESTART.'
        call mouth_snapshot( )
        call coupler(imon,iday)
      else
        write(output_unit, *) 'CHYM - COLD START.'
        chym_dis(:,:) = 0.0
      end if
      write(output_unit, *) 'CHYM - Ready for time integration !!!!'

    end subroutine chym_start

!-----------------------------------------------------------------------
!       Run the model
!-----------------------------------------------------------------------

    subroutine chym_run(istart, iend, imon, iday, iyear)
      implicit none
      integer, intent(in) :: istart
      integer, intent(in) :: iend
      integer, intent(in) :: imon , iday
      ! Year of the first day, from the driver clock (optional: without
      ! it the year starts from sdate and advances on each 1 January)
      integer, intent(in), optional :: iyear

      integer :: istep, y, m, d
      integer, save :: irrkey = -1

!-----------------------------------------------------------------------
!     Run the model
!-----------------------------------------------------------------------

      write(output_unit, *) 'CHYM - Time integration step'
      if ( present(iyear) ) then
        chym_year = iyear
        year_from_driver = .true.
      end if
      y = chym_year
      m = imon
      d = iday
      do istep = istart, iend
        ! date of this day, when the call spans more than one day
        if ( istep > istart ) then
          call next_day(y, m, d)
          if ( year_from_driver ) chym_year = y
        end if

!-----------------------------------------------------------------------
!       Get input
!-----------------------------------------------------------------------

#ifndef CPL
        ! information comes from input file
        if (istep == istart .and. istart /= 1) then
          write(output_unit,*) "CHYM - Restarting the model ..."
        end if
#endif

        ! irrigation of this month (reloaded when year or month change)
        if ( chym_year*100+m /= irrkey ) then
          call read_irrigation(chym_year, m)
          irrkey = chym_year*100+m
        end if
        call chymmodel(chym_runoff, chym_dis, m, d)
        y = chym_year

        if (iswrit /= 0) then
          if (mod(istep,iswrit) == 0) then
            call chym_rst(istep)
            if ( nres > 0 ) call res_rst_put(chymrst%ncid, res_rst_vid, &
                                             chymrst%nrec)
            call chym_out(y, m, d)
            write(output_unit,fmt='(1x,A,I8)') &
                    'CHYM - Out and restart data are written', istep
          end if
        end if
      end do
      write(output_unit, *) 'CHYM - Time integration done!!!'
    end subroutine chym_run

    ! Next day in the model calendar (namelist timeparam calendar)
    subroutine next_day(y, m, d)
      implicit none
      integer, intent(inout) :: y, m, d
      d = d + 1
      if ( d > days_in_month(y, m) ) then
        d = 1
        m = m + 1
        if ( m > 12 ) then
          m = 1
          y = y + 1
        end if
      end if
    end subroutine next_day

!-----------------------------------------------------------------------
!   Model finalize
!-----------------------------------------------------------------------

    subroutine chym_finalize()
      implicit none
      integer :: ierr
      call chym_dispose( )
      if ( model_standalone ) then
        call mpi_finalize(ierr)
      end if
      write(output_unit, *) 'CHyM model finalized. Goodbye!'
    end subroutine chym_finalize

end module mod_chym_iface

!
!    Simple reservoir module for CHyM (coupled version, serial).
!
!    Release rule of Hanasaki, Kanae and Oki (2006, J. Hydrol. 327, 22-41)
!    for non-irrigation reservoirs:
!
!      c  = C / (annual mean inflow volume)
!      k  = S(start of operational year) / (alpha C),   alpha = 0.85
!      r' = k * imean                                   (target release)
!      r  = r'                               if c >= 0.5
!      r  = (c/0.5)^2 r' + (1-(c/0.5)^2) i   if c <  0.5  (i: current inflow)
!
!    plus spill of any storage above capacity. The reservoir storage is the
!    storage (h2o) of the CHyM cell holding the dam. Losses: net open-water
!    evaporation from the surface (scaled with the filling S/C and with a
!    fixed monthly weight) and a constant consumptive withdrawal.
!
!    The table of reservoirs is a text file, one reservoir per line:
!      name lon lat upa_km2 cap_km3 surf_km2 evap_mm_yr use_m3s year0 opmon
!      qmean_m3s
!    upa_km2   : upstream area used to pick the dam cell: the river cell
!                within 25 km minimising |log(upa_cell/upa_km2)| + 0.02/km
!                * distance, as gdw_to_reservoirs.py (0: largest river
!                within 25 km)
!    year0     : first year of operation (the cell is a plain river before)
!    opmon     : first month of the operational year (k is reset then)
!    qmean_m3s : mean inflow (0: the mean discharge 'dis' of the static file;
!                in both cases it is then updated with a 1-year running mean)
!    Lines starting with '#' are comments.
!
!    Natural lakes (second table, hydrolakes_to_lakes.py from HydroLAKES)
!    use the same cells and accounting, with the outflow of WaterGAP (Doll,
!    Kaspar and Lehner, 2003, J. Hydrol. 270, 105-134) instead of the
!    release rule:
!
!      Q = k S (S/Smax)^1.5      Smax = area * active depth
!
!    S is the active storage, the storage of the cell (the water below the
!    outlet level is not modelled). An empty lake (cold start) is filled to
!    the storage of equilibrium with its mean inflow. One lake per line:
!      name lon lat upa_km2 area_km2 depth_m k_day evap_mm_yr qmean_m3s
!    depth_m   : active depth (WaterGAP: 5 m)
!    k_day     : outflow coefficient (WaterGAP: 0.01 1/day, MED: 0.03)
!    evap_mm_yr: net evaporation from the lake surface (0: none)
!    The dams are placed first: a lake on a cell taken by a dam is ignored.
!
module mod_chym_reservoir
  use iso_fortran_env, only : output_unit
  use mod_chym_param
  implicit none
  private

  type reservoir
    character(len=40) :: name
    real(8) :: lon, lat, upa, cap, surf, evap, use, qmean0
    integer :: year0, opmon
    integer :: ic = -1, jc = -1      ! dam cell (lon index, lat index)
    logical :: active = .false.
    logical :: lake = .false.        ! natural lake (WaterGAP outflow)
    real(8) :: smax = 0.0d0          ! lake: active storage at the outlet level (m3)
    real(8) :: klak = 0.0d0          ! lake: outflow coefficient (1/s)
    real(8) :: imean = 0.0d0         ! running mean inflow (m3/s)
    real(8) :: iprev = 0.0d0         ! inflow over the last step (m3/s)
    real(8) :: kfac = 1.0d0          ! Hanasaki release coefficient
    logical :: restored = .false.    ! state read from the restart file
    real(8) :: release = 0.0d0       ! release for the current step (m3/s)
    ! accumulated over one input step, on the rank owning the dam cell
    real(8) :: vin = 0.0d0, vout = 0.0d0, vloss = 0.0d0, store = 0.0d0
    real :: dmlast = 0.0
  end type reservoir

  type(reservoir), allocatable, public :: res(:)
  integer, allocatable, public :: resid(:,:)
  integer, public :: nres = 0      ! dams and lakes
  integer, public :: nlak = 0      ! of which lakes
  real(8), public :: qres = 0.0d0

  real(8), parameter :: alpha = 0.85d0
  real(8), parameter :: yrsec = 365.25d0*86400.0d0
  real(8), parameter :: dist_w = 0.02d0   ! cell choice: area-mismatch units/km
  ! Monthly share of the annual open-water evaporation (mid-latitudes)
  real(8), parameter, dimension(12) :: evw = &
    [ 0.02d0, 0.02d0, 0.04d0, 0.07d0, 0.11d0, 0.14d0, &
      0.16d0, 0.15d0, 0.12d0, 0.08d0, 0.05d0, 0.04d0 ]

  public :: res_init, res_fill, res_active, res_outflow, res_update
  public :: res_daily, res_report, res_start
  public :: res_rst_def, res_rst_put, res_rst_read, res_unbuilt
  ! restart variables of the reservoir state (-1: none)
  integer, public :: res_rst_vid(6) = -1
  ! year of the restart read by res_rst_read (-huge: none or unknown)
  integer :: rst_year = -huge(1)

  contains

  ! Read the tables and locate the dam and lake cells.
  subroutine res_init(fname, lname, year)
    implicit none
    character(len=*), intent(in) :: fname, lname
    integer, intent(in) :: year
    integer :: n, i, j, k, ndam
    real(8) :: d, best, score, up

    if (.not. allocated(resid)) allocate(resid(chym_nlon,chym_nlat))
    resid = 0
    nres = 0
    nlak = 0
    ndam = table_lines(fname)
    nlak = table_lines(lname)
    n = ndam + nlak
    if ( n == 0 ) return
    allocate(res(n))
    call read_table(fname, 1, .false.)
    call read_table(lname, ndam+1, .true.)
    nres = n

    do k = 1, nres
      best = huge(1.0d0)
      do j = 2, chym_nlat-1
        do i = 2, chym_nlon-1
          if ( luse(i,j) == ocean .or. fmap(i,j) < 1 .or. &
               fmap(i,j) > 8 ) cycle
          d = gcdist(res(k)%lat,res(k)%lon, &
                     real(chym_lat(i,j),8),real(chym_lon(i,j),8))
          if ( d > 25.0d0 ) cycle
          up = real(chym_drai(i,j),8) + real(chym_area(i,j),8)
          if ( res(k)%upa > 0.0d0 ) then
            ! area match, nearer cells preferred on near-ties
            score = abs(log(up/res(k)%upa)) + dist_w*d
          else
            score = -up
          end if
          if ( score < best ) then
            best = score
            res(k)%ic = i
            res(k)%jc = j
          end if
        end do
      end do
      if ( res(k)%ic < 0 ) then
        write(output_unit,*) 'Reservoir ', trim(res(k)%name), &
          ': no river cell within 25 km, ignored'
        cycle
      end if
      if ( resid(res(k)%ic,res(k)%jc) /= 0 ) then
        write(output_unit,*) 'Reservoir ', trim(res(k)%name), &
          ': cell already used by another reservoir or lake, ignored'
        res(k)%ic = -1
        cycle
      end if
      res(k)%imean = res(k)%qmean0
      if ( res(k)%imean <= 0.0d0 ) then
        if ( .not. has_omdis ) then
          write(output_unit,*) 'Reservoir ', trim(res(k)%name), &
            ': no qmean in the table and no dis in the static file, ignored'
          res(k)%ic = -1
          cycle
        end if
        res(k)%imean = max(real(omdis(res(k)%ic,res(k)%jc),8),1.0d0)
      end if
      resid(res(k)%ic,res(k)%jc) = k
      res(k)%iprev = res(k)%imean
      res(k)%active = ( year >= res(k)%year0 )
      if ( res(k)%lake ) then
        write(output_unit,'(1x,a,a40,a,2f8.3,a,f10.0,a,f9.0,a,f7.2,a,f8.1)') &
          'CHYM - Lake      ', res(k)%name, ' cell ', &
          chym_lon(res(k)%ic,res(k)%jc), chym_lat(res(k)%ic,res(k)%jc), &
          ' upa ', real(chym_drai(res(k)%ic,res(k)%jc)) + &
                   real(chym_area(res(k)%ic,res(k)%jc)), &
          ' (table ', res(k)%upa, ') Smax km3 ', res(k)%smax*1.0d-9, &
          ' qmean ', res(k)%imean
      else
        write(output_unit,'(1x,a,a40,a,2f8.3,a,f10.0,a,f9.0,a,f7.2,a,f8.1,a,l2)') &
          'CHYM - Reservoir ', res(k)%name, ' cell ', &
          chym_lon(res(k)%ic,res(k)%jc), chym_lat(res(k)%ic,res(k)%jc), &
          ' upa ', real(chym_drai(res(k)%ic,res(k)%jc)) + &
                   real(chym_area(res(k)%ic,res(k)%jc)), &
          ' (table ', res(k)%upa, ') cap km3 ', res(k)%cap*1.0d-9, &
          ' qmean ', res(k)%imean, ' active', res(k)%active
      end if
    end do

    contains

    integer function table_lines(fn) result(nl)
      character(len=*), intent(in) :: fn
      character(len=512) :: line
      integer :: lun, ios
      nl = 0
      if ( len_trim(fn) == 0 ) return
      open(newunit=lun, file=trim(fn), status='old', action='read', &
           iostat=ios)
      if ( ios /= 0 ) then
        write(output_unit,*) 'Cannot open reservoir or lake table ', trim(fn)
        error stop 'CHYM - reservoir table error'
      end if
      do
        read(lun,'(a)',iostat=ios) line
        if ( ios /= 0 ) exit
        if ( len_trim(line) == 0 .or. adjustl(line(1:1)) == '#' ) cycle
        nl = nl + 1
      end do
      close(lun)
    end function table_lines

    subroutine read_table(fn, k0, lakes)
      character(len=*), intent(in) :: fn
      integer, intent(in) :: k0
      logical, intent(in) :: lakes
      character(len=512) :: line
      integer :: lun, ios, kk
      real(8) :: area, depth, kday
      type(reservoir) :: r
      if ( len_trim(fn) == 0 ) return
      open(newunit=lun, file=trim(fn), status='old', action='read')
      kk = k0 - 1
      do
        read(lun,'(a)',iostat=ios) line
        if ( ios /= 0 ) exit
        if ( len_trim(line) == 0 .or. adjustl(line(1:1)) == '#' ) cycle
        kk = kk + 1
        r = reservoir('', 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
                      0.0d0, 0, 1)
        if ( lakes ) then
          read(line,*,iostat=ios) r%name, r%lon, r%lat, r%upa, area, depth, &
                       kday, r%evap, r%qmean0
          r%lake = .true.
          r%surf = area * 1.0d6          ! km2 -> m2
          r%smax = r%surf * depth
          r%cap = r%smax
          r%klak = kday / 86400.0d0
          r%year0 = -huge(1)
          if ( r%smax <= 0.0d0 .or. r%klak <= 0.0d0 ) ios = 1
        else
          read(line,*,iostat=ios) r%name, r%lon, r%lat, r%upa, r%cap, &
                       r%surf, r%evap, r%use, r%year0, r%opmon, r%qmean0
          r%cap = r%cap * 1.0d9          ! km3 -> m3
          r%surf = r%surf * 1.0d6        ! km2 -> m2
        end if
        if ( ios /= 0 ) then
          write(output_unit,*) 'Bad line in ', trim(fn), ': ', trim(line)
          error stop 'CHYM - reservoir table error'
        end if
        r%evap = r%evap * 1.0d-3         ! mm/yr -> m/yr
        res(kk) = r
      end do
      close(lun)
    end subroutine read_table

  end subroutine res_init

  ! Storage of a lake in equilibrium with its mean inflow
  real(8) function lake_eq(k)
    implicit none
    integer, intent(in) :: k
    lake_eq = res(k)%smax * (res(k)%imean/(res(k)%klak*res(k)%smax))**0.4d0
  end function lake_eq

  ! Make sure active reservoirs hold at least frac*C, and lakes their
  ! equilibrium storage (cold start, or a restart written before the
  ! reservoirs or lakes existed). Works on any array
  ! indexed with global (lon, lat) indices; returns the volume added.
  real(8) function res_fill(h, frac) result(added)
    implicit none
    real, intent(inout) :: h(:,:)
    real, intent(in) :: frac
    integer :: k
    added = 0.0d0
    do k = 1, nres
      if ( res(k)%ic < 0 .or. .not. res(k)%active ) cycle
      if ( res(k)%lake ) then
        ! empty lake: storage of equilibrium with the mean inflow
        if ( h(res(k)%ic,res(k)%jc) < 0.01*lake_eq(k) ) then
          added = added + lake_eq(k) - h(res(k)%ic,res(k)%jc)
          h(res(k)%ic,res(k)%jc) = real(lake_eq(k))
        end if
      else if ( h(res(k)%ic,res(k)%jc) < 0.01*res(k)%cap ) then
        added = added + frac*res(k)%cap - h(res(k)%ic,res(k)%jc)
        h(res(k)%ic,res(k)%jc) = real(frac*res(k)%cap)
      end if
    end do
  end function res_fill

  ! After the storages are final (cold start fill or restart): set k and
  ! the first release from the actual storage, identically on every rank.
  subroutine res_start(h)
    implicit none
    real, intent(in) :: h(:,:)
    integer :: k
    real(8) :: c, w
    do k = 1, nres
      if ( res(k)%ic < 0 ) cycle
      res(k)%store = real(h(res(k)%ic,res(k)%jc),8)
      if ( res(k)%lake ) cycle          ! outflow from the storage
      if ( res(k)%restored ) cycle      ! k and release from the restart
      res(k)%kfac = res(k)%store / (alpha*res(k)%cap)
      c = res(k)%cap / (res(k)%imean*yrsec)
      w = min((c/0.5d0)**2, 1.0d0)
      res(k)%release = w*res(k)%kfac*res(k)%imean + (1.0d0-w)*res(k)%iprev
    end do
  end subroutine res_start

  logical function res_active(k)
    implicit none
    integer, intent(in) :: k
    res_active = .false.
    if ( k > 0 ) res_active = res(k)%active
  end function res_active

  ! Outflow volume over deltat from a dam or lake cell with storage h (m3)
  real function res_outflow(k, h, deltat) result(dm)
    implicit none
    integer, intent(in) :: k
    real, intent(in) :: h, deltat
    real(8) :: s
    if ( res(k)%lake ) then
      s = max(real(h,8), 0.0d0)
      dm = real(min(res(k)%klak*s*(s/res(k)%smax)**1.5d0*deltat, s))
      return
    end if
    dm = real(min(res(k)%release*deltat, real(h,8)))
    ! spill whatever exceeds the capacity after the release
    if ( h - dm > res(k)%cap ) dm = real(h - res(k)%cap)
    dm = max(dm, 0.0)
  end function res_outflow

  ! After the storage update of the dam cell: losses and accounting.
  ! inflow = wkm1 + own outflow + local runoff; owned: this rank owns it.
  subroutine res_update(k, h, inflow, dm, imon, deltat, owned)
    implicit none
    integer, intent(in) :: k, imon
    real, intent(inout) :: h
    real, intent(in) :: inflow, dm, deltat
    logical, intent(in) :: owned
    real(8) :: fill, loss
    fill = min(max(real(h,8)/res(k)%cap,0.0d0),1.0d0)
    if ( res(k)%lake ) fill = 1.0d0   ! the lake surface hardly changes
    loss = (res(k)%surf*fill*res(k)%evap*evw(imon)*12.0d0/yrsec + &
            res(k)%use) * deltat
    loss = min(loss, real(h,8))
    h = real(h - loss)
    if ( owned ) then
      res(k)%vin = res(k)%vin + inflow
      res(k)%vout = res(k)%vout + dm
      res(k)%vloss = res(k)%vloss + loss
      qres = qres + loss
    end if
  end subroutine res_update

  ! Once per input step, after the routing sub-steps: collect inflow and
  ! storage from the owning ranks, update the running mean, reset k at the
  ! start of the operational year and set the release for the next step.
  subroutine res_daily(h, dtin, year, month, day)
    implicit none
    integer, intent(in) :: year, month, day
    real, intent(in) :: h(:,:)
    real(8), intent(in) :: dtin
    integer :: k
    real(8) :: c, w, rp

    if ( nres == 0 ) return
    do k = 1, nres
      if ( res(k)%ic < 0 ) cycle
      res(k)%store = real(h(res(k)%ic,res(k)%jc),8)
      if ( .not. res(k)%active ) then
        if ( year >= res(k)%year0 ) then
          res(k)%active = .true.
          res(k)%kfac = res(k)%store / (alpha*res(k)%cap)
        end if
      end if
      if ( res(k)%active ) then
        res(k)%iprev = res(k)%vin / dtin
        res(k)%imean = res(k)%imean + &
                       (res(k)%iprev - res(k)%imean) * dtin / yrsec
        if ( res(k)%lake ) cycle        ! outflow from the storage
        if ( month == res(k)%opmon .and. day == 1 ) then
          res(k)%kfac = res(k)%store / (alpha*res(k)%cap)
        end if
        c = res(k)%cap / (res(k)%imean*yrsec)
        rp = res(k)%kfac * res(k)%imean
        if ( c >= 0.5d0 ) then
          res(k)%release = rp
        else
          w = (c/0.5d0)**2
          res(k)%release = w*rp + (1.0d0-w)*res(k)%iprev
        end if
        res(k)%release = max(res(k)%release, 0.0d0)
      end if
    end do
  end subroutine res_daily

  ! Per-step report (root): one line per active reservoir to a text file,
  ! one summary line to the log. Resets the accumulators.
  subroutine res_report(lun, now, dtin)
    implicit none
    integer, intent(in) :: lun
    character(len=*), intent(in) :: now
    real(8), intent(in) :: dtin
    integer :: k, l
    real(8) :: s(2), qi(2), qo(2)
    if ( nres == 0 ) return
    s = 0.0d0 ; qi = 0.0d0 ; qo = 0.0d0
    do k = 1, nres
      if ( res(k)%ic < 0 .or. .not. res(k)%active ) cycle
      if ( lun /= 0 ) then
        write(lun,'(a,1x,a40,f9.4,4f11.1,f8.3)') trim(now), &
          res(k)%name, res(k)%store*1.0d-9, res(k)%vin/dtin, &
          res(k)%vout/dtin, res(k)%vloss/dtin, res(k)%imean, res(k)%kfac
      end if
      l = merge(2, 1, res(k)%lake)
      s(l) = s(l) + res(k)%store
      qi(l) = qi(l) + res(k)%vin/dtin
      qo(l) = qo(l) + res(k)%vout/dtin
      res(k)%vin = 0.0d0
      res(k)%vout = 0.0d0
      res(k)%vloss = 0.0d0
    end do
    if ( nres > nlak ) write(output_unit,'(1x,a,f10.3,a,f10.1,a,f10.1)') &
      'CHYM - Reservoirs: storage km3', s(1)*1.0d-9, '  inflow m3/s', qi(1), &
      '  outflow m3/s', qo(1)
    if ( nlak > 0 ) write(output_unit,'(1x,a,f10.3,a,f10.1,a,f10.1)') &
      'CHYM - Lakes     : storage km3', s(2)*1.0d-9, '  inflow m3/s', qi(2), &
      '  outflow m3/s', qo(2)
  end subroutine res_report

  real(8) function gcdist(la1, lo1, la2, lo2)
    implicit none
    real(8), intent(in) :: la1, lo1, la2, lo2
    real(8), parameter :: d2r = 0.017453292519943295d0
    real(8) :: a
    a = sin((la2-la1)*d2r/2)**2 + &
        cos(la1*d2r)*cos(la2*d2r)*sin((lo2-lo1)*d2r/2)**2
    gcdist = 2.0d0*6371.0d0*asin(sqrt(min(a,1.0d0)))
  end function gcdist

  ! Release rule state in the restart file (one record per restart record):
  ! running mean inflow, last inflow, release coefficient and release of
  ! every placed dam, with its cell. The file is open (chym_rst_init).
  subroutine res_rst_def(ncid, tdim, vid)
    use netcdf
    implicit none
    integer, intent(in) :: ncid, tdim
    integer, intent(out) :: vid(6)
    integer :: did, n, k
    integer, allocatable :: cell(:,:)
    n = count(res(:)%ic >= 0)
    vid = -1
    if ( n == 0 ) return
    allocate(cell(n,2))
    n = 0
    do k = 1, nres
      if ( res(k)%ic < 0 ) cycle
      n = n + 1
      cell(n,:) = [ res(k)%ic, res(k)%jc ]
    end do
    call rck(nf90_redef(ncid))
    call rck(nf90_def_dim(ncid, 'reservoir', n, did))
    call rck(nf90_def_var(ncid, 'res_i', nf90_int, did, vid(1)))
    call rck(nf90_def_var(ncid, 'res_j', nf90_int, did, vid(2)))
    call rck(nf90_def_var(ncid, 'res_imean', nf90_double, [did,tdim], vid(3)))
    call rck(nf90_put_att(ncid, vid(3), 'long_name', 'running mean inflow'))
    call rck(nf90_put_att(ncid, vid(3), 'units', 'm3 s-1'))
    call rck(nf90_def_var(ncid, 'res_iprev', nf90_double, [did,tdim], vid(4)))
    call rck(nf90_put_att(ncid, vid(4), 'long_name', 'inflow of the last day'))
    call rck(nf90_put_att(ncid, vid(4), 'units', 'm3 s-1'))
    call rck(nf90_def_var(ncid, 'res_kfac', nf90_double, [did,tdim], vid(5)))
    call rck(nf90_put_att(ncid, vid(5), 'long_name', &
             'release coefficient of Hanasaki et al. (2006)'))
    call rck(nf90_def_var(ncid, 'res_release', nf90_double, [did,tdim], vid(6)))
    call rck(nf90_put_att(ncid, vid(6), 'long_name', 'release of the next day'))
    call rck(nf90_put_att(ncid, vid(6), 'units', 'm3 s-1'))
    call rck(nf90_enddef(ncid))
    call rck(nf90_put_var(ncid, vid(1), cell(:,1)))
    call rck(nf90_put_var(ncid, vid(2), cell(:,2)))
  end subroutine res_rst_def

  subroutine res_rst_put(ncid, vid, irec)
    use netcdf
    implicit none
    integer, intent(in) :: ncid, vid(6), irec
    real(8), allocatable :: st(:,:)
    integer :: k, n
    if ( vid(1) < 0 ) return
    allocate(st(count(res(:)%ic >= 0),4))
    n = 0
    do k = 1, nres
      if ( res(k)%ic < 0 ) cycle
      n = n + 1
      st(n,:) = [ res(k)%imean, res(k)%iprev, res(k)%kfac, res(k)%release ]
    end do
    do k = 1, 4
      call rck(nf90_put_var(ncid, vid(2+k), st(:,k), [1,irec], [n,1]))
    end do
  end subroutine res_rst_put

  ! Restore the release rule state from the last record of the restart
  ! file, matching the dams by their cell; call after res_init. Dams not
  ! found keep the values of the table, and res_start sets their k and
  ! release from the storage.
  subroutine res_rst_read(fname)
    use netcdf
    implicit none
    character(len=*), intent(in) :: fname
    integer :: ncid, did, vid, n, nt, k, m, ifound, ngot, rdate
    integer, allocatable :: ci(:), cj(:)
    real(8), allocatable :: st(:,:)
    character(len=11), parameter :: names(4) = &
      [ 'res_imean  ', 'res_iprev  ', 'res_kfac   ', 'res_release' ]
    if ( nres == 0 ) return
    ngot = 0
    call rck(nf90_open(fname, nf90_nowrite, ncid))
    if ( nf90_get_att(ncid, nf90_global, 'restart_date', &
                      rdate) == nf90_noerr ) rst_year = rdate / 1000000
    if ( nf90_inq_dimid(ncid, 'reservoir', did) == nf90_noerr ) then
      call rck(nf90_inquire_dimension(ncid, did, len=n))
      call rck(nf90_inq_dimid(ncid, 'time', did))
      call rck(nf90_inquire_dimension(ncid, did, len=nt))
      allocate(ci(n), cj(n), st(n,4))
      call rck(nf90_inq_varid(ncid, 'res_i', vid))
      call rck(nf90_get_var(ncid, vid, ci))
      call rck(nf90_inq_varid(ncid, 'res_j', vid))
      call rck(nf90_get_var(ncid, vid, cj))
      do m = 1, 4
        call rck(nf90_inq_varid(ncid, trim(names(m)), vid))
        call rck(nf90_get_var(ncid, vid, st(:,m), [1,nt], [n,1]))
      end do
      do k = 1, nres
        if ( res(k)%ic < 0 ) cycle
        ifound = 0
        do m = 1, n
          if ( ci(m) == res(k)%ic .and. cj(m) == res(k)%jc ) ifound = m
        end do
        if ( ifound > 0 ) then
          res(k)%imean = st(ifound,1)
          res(k)%iprev = st(ifound,2)
          res(k)%kfac = st(ifound,3)
          res(k)%release = st(ifound,4)
          res(k)%restored = .true.
          ngot = ngot + 1
        end if
      end do
    end if
    call rck(nf90_close(ncid))
    write(output_unit,'(1x,a,i4,a,i4,a)') &
      'CHYM - Reservoir state restored for', ngot, ' of', &
      count(res(:)%ic >= 0), ' dams'
  end subroutine res_rst_read

  ! A run started from the state of a later date (restart_date in a year
  ! after the first year of a dam that is not yet active now): the dam
  ! cell holds the water of a reservoir that does not exist yet, which
  ! would drain as a flood down the river. Give the cell the storage and
  ! discharge of the first cell downstream that holds no dam or lake (a
  ! plain river cell). Call after res_rst_read. Restarts of the same run
  ! (restart year before year0) are not changed. Returns the volume
  ! removed (m3, not counted in the budget).
  real(8) function res_unbuilt(h, q) result(removed)
    implicit none
    real, intent(inout) :: h(:,:), q(:,:)
    integer :: k, i, j, ii, jj, idir, n
    logical :: found
    removed = 0.0d0
    do k = 1, nres
      if ( res(k)%ic < 0 .or. res(k)%lake .or. res(k)%active ) cycle
      if ( rst_year < res(k)%year0 ) cycle
      i = res(k)%ic
      j = res(k)%jc
      found = .false.
      do n = 1, size(h,1)*size(h,2)
        idir = fmap(i,j)
        if ( idir < 1 .or. idir > 8 ) exit
        ii = i + ir(idir)
        jj = j + jr(idir)
        if ( ii < 1 .or. ii > size(h,1) .or. jj < 1 .or. jj > size(h,2) ) exit
        if ( luse(ii,jj) == ocean ) exit
        i = ii
        j = jj
        if ( resid(i,j) == 0 ) then
          found = .true.
          exit
        end if
      end do
      if ( .not. found ) then
        write(output_unit,'(1x,a,a,a)') 'CHYM - Reservoir ', &
          trim(res(k)%name), ': not yet built, no plain river cell '// &
          'downstream: storage of the restart kept'
        cycle
      end if
      if ( h(res(k)%ic,res(k)%jc) > h(i,j) ) then
        removed = removed + h(res(k)%ic,res(k)%jc) - h(i,j)
        write(output_unit,'(1x,a,a,a,i5,a,f8.3,a,f8.3,a)') 'CHYM - Reservoir ', &
          trim(res(k)%name), ' not built before ', res(k)%year0, &
          ': storage of the restart ', h(res(k)%ic,res(k)%jc)*1.0e-9, &
          ' km3 set to the river value ', h(i,j)*1.0e-9, ' km3'
        h(res(k)%ic,res(k)%jc) = h(i,j)
        q(res(k)%ic,res(k)%jc) = q(i,j)
      end if
    end do
  end function res_unbuilt

  subroutine rck(status)
    use netcdf
    implicit none
    integer, intent(in) :: status
    if ( status /= nf90_noerr ) then
      write(output_unit,*) 'CHYM - reservoir restart: ', &
        trim(nf90_strerror(status))
      error stop 'CHYM - reservoir restart error'
    end if
  end subroutine rck

end module mod_chym_reservoir

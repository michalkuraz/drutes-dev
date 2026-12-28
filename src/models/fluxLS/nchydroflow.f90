! Compatible hydraulic reconstruction for conservative ADEnc.
! One oriented volume flux per FE edge, RT0 inside each triangle, P0 storage.
! This is a projection of supplied hydrology, NOT a hydrodynamic flow model.

module nchydroflow

  use typy
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: LShydro, read_adenc_hydro, hydro_filter, hydro_initialize, hydro_begin, hydro_end
  public :: hydro_value, hydro_normal_flux, hydro_project, hydro_rt0, hydro_velocity
  public :: hydro_project_outflow
  public :: hydro_sources, hydro_clip_step
  logical :: LShydro = .false., ready = .false., trial = .false.
  logical :: drop_unported_components = .false.
  logical :: use_outlet_profile = .false.
  logical :: routed_lateral = .false.
  real(kind=rkind), dimension(2, 2) :: outlet_profile
  ! The hydraulic projection uses the shared PCG, independently of solver.conf.
  real(kind=rkind), parameter :: hydraulic_rtol = 1.e-10_rkind
  integer, parameter :: hydraulic_max_iterations = 20000
  real(kind=rkind) :: correction_limit = 1.0_rkind
  integer, dimension(:, :), allocatable :: ports
  integer, dimension(:, :), allocatable :: owners
  integer, dimension(:, :), allocatable :: edge_nodes
  integer, dimension(:, :), allocatable :: edge_of
  integer, dimension(:, :), allocatable :: orientation
  integer, dimension(:), allocatable :: port_edge
  integer, dimension(:), allocatable :: port_kind
  integer, dimension(:), allocatable :: port_id
  real(kind=rkind), dimension(:), allocatable :: port_flow
  real(kind=rkind), dimension(:), allocatable :: area
  real(kind=rkind), dimension(:, :), allocatable :: center
  real(kind=rkind), dimension(:), allocatable :: edge_length
  real(kind=rkind), dimension(:, :), allocatable :: normal
  real(kind=rkind), dimension(:), allocatable :: depth_state
  real(kind=rkind), dimension(:), allocatable :: depth_trial
  real(kind=rkind), dimension(:), allocatable :: flux_state
  real(kind=rkind), dimension(:), allocatable :: flux_trial
  real(kind=rkind), dimension(:, :), allocatable :: raw_depth
  real(kind=rkind), dimension(:, :, :), allocatable :: raw_q
  real(kind=rkind), dimension(:), allocatable :: cached_target
  real(kind=rkind), dimension(:), allocatable :: cached_flux
  integer :: raw_hour = -huge(1)
  real(kind=rkind) :: raw_time = -huge(1.0_rkind), projected_time = -huge(1.0_rkind)
  logical :: projection_cached = .false.
  ! Explicit unresolved tributary/lateral input; never inferred from Q differences.
  type :: lateral_group
    integer, dimension(:), allocatable :: elements
    real(kind=rkind), dimension(:), allocatable :: time
    real(kind=rkind), dimension(:), allocatable :: water
    real(kind=rkind), dimension(:), allocatable :: solute
    real(kind=rkind) :: volume_area = 0

  end type

  type(lateral_group), dimension(:), allocatable :: lateral
  real(kind=rkind), dimension(:), allocatable :: water_state
  real(kind=rkind), dimension(:), allocatable :: water_trial
  real(kind=rkind), dimension(:), allocatable :: solute_state
  real(kind=rkind), dimension(:), allocatable :: solute_trial
  integer, dimension(2, 3), parameter :: ends = reshape([1, 2, 2, 3, 3, 1], [2, 3])
  integer, dimension(3), parameter :: opposite = [3, 1, 2]

contains

  !> The discharge and the storage always change linearly between the daily values of the NetCDF file.
  !! The configuration record is kept, so the existing input files remain valid.
  subroutine check_forcing_mode(mode)

    !> forcing mode from the configuration file, only 1 (linear) is supported
    integer, intent(in) :: mode


    if (mode /= 1) then

      error stop 'Hydroflow forcing mode must be 1 (linear interpolation), daily steps are not supported'

    end if


  end subroutine check_forcing_mode

  subroutine read_adenc_hydro(config_unit)

    use core_tools, only: write_log

    use readtools, only: fileread
    use ncconfig, only: open_transport_config
    integer(kind=ikind), optional, intent(in) :: config_unit
    integer(kind=ikind) :: unit
    integer :: i, n, policy, forcing_mode, status, a, b, kind, extra, legacy_iteration_limit
    logical :: exists, banks, conservative, audit
    character(len=1024) :: line
    real(kind=rkind) :: flow, legacy_tolerance

    LShydro = .false.
    ready = .false.
    trial = .false.
    drop_unported_components = .false.
    use_outlet_profile = .false.
    routed_lateral = .false.

    if (allocated(lateral)) then

      deallocate (lateral)

    end if

    if (allocated(ports)) then

      deallocate (ports, port_kind, port_flow)

    end if

    if (present(config_unit)) then

      call read_hydro_profile(config_unit)
      return

    end if

    call open_transport_config(unit, exists, banks, conservative, audit, LShydro)

    if (.not. LShydro) then

      if (exists) close (unit)
      call write_log('WARNING: ADEnc hydraulic reconstruction disabled: no hydraulic settings in netcdf/transport.conf.'// &
                     ' Using unreconstructed flux.')
      return

    end if



    call fileread(policy, int(unit))

    if (policy < 0 .or. policy > 2) then

      error stop 'Hydroflow lateral source policy must be 0, 1 or 2'

    end if

    routed_lateral = policy == 2

    call fileread(forcing_mode, int(unit))

    call check_forcing_mode(forcing_mode)

    ! Consume the old fixture fields without overriding the fixed PCG controls.
    call fileread(legacy_tolerance, int(unit))
    call fileread(legacy_iteration_limit, int(unit))
    call fileread(correction_limit, int(unit))

    if (.not. ieee_is_finite(legacy_tolerance) .or. .not. ieee_is_finite(correction_limit)) then

      error stop 'Nonfinite hydroflow tolerance/correction limit'

    end if

    if (legacy_tolerance <= 0 .or. legacy_tolerance > 1.e-6_rkind .or. legacy_iteration_limit < 1 .or. correction_limit <= 0) then

      error stop 'Invalid hydroflow tolerance/iterations/correction limit'

    end if

    call record(unit, line, status)

    if (is_iostat_end(status)) then

      n = 0

    else

      if (status /= 0) error stop 'Cannot read hydroflow port count'
      line = adjustl(line)
      if (verify(trim(line), '0123456789') /= 0) error stop 'Invalid hydroflow port count'
      read (line, *, iostat=status) n
      if (status /= 0) error stop 'Invalid hydroflow port count'

      if (n == 0) then

        call record(unit, line, status)
        if (.not. is_iostat_end(status)) error stop 'Unexpected hydraulic data after zero port count'

      end if

    end if

    if (n == 0) then

      if (policy /= 0) error stop 'Cannot disable reconstruction with configured lateral sources'
      LShydro = .false.
      close (unit)
      call write_log('WARNING: ADEnc hydraulic reconstruction disabled: no inlet/outlet ports in netcdf/transport.conf.'// &
                     ' Using unreconstructed flux.')
      return

    end if

    if (n < 2) then

      error stop 'Hydroflow needs explicit inlet and outlet edges'

    end if

    call check_hydro_mode()

    allocate (ports(2, n), port_kind(n), port_flow(n))

    do i = 1, n

      call record(unit, line, status)

      if (status /= 0) then

        error stop 'Missing hydroflow port record'

      end if

      if (scan(line, ',/*') > 0) then

        error stop 'Invalid hydroflow port list syntax'

      end if

      read (line, *, iostat=status) a, b, kind, flow

      if (status /= 0) then

        error stop 'Hydroflow ports require node1 node2 kind discharge'

      end if

      read (line, *, iostat=status) a, b, kind, flow, extra

      if (status >= 0) then

        error stop 'Extra or invalid hydroflow port field'

      end if

      if (.not. ieee_is_finite(flow)) then

        error stop 'Nonfinite hydroflow port discharge'

      end if

      if (a < 1 .or. b < 1 .or. a == b .or. (kind /= -1 .and. kind /= 1)) then

        error stop 'Invalid hydroflow port'

      end if

      if (flow < 0 .or. (kind == 1 .and. flow /= 0)) then

        error stop 'Inlet uses positive m3/s or zero for Qrouted; outlet uses zero (free balanced discharge)'

      end if

      ports(:, i) = [min(a, b), max(a, b)]
      port_kind(i) = kind
      port_flow(i) = flow

    end do

    call record(unit, line, status)

    if (status == 0) then

      ! Backward compatible: absent record keeps the strict component guard.

      select case (trim(adjustl(line)))

      case ('y')

        drop_unported_components = .true.

      case ('n')

        drop_unported_components = .false.

      case default

        error stop 'Hydroflow component filter must be one y/n record'

      end select

      call record(unit, line, status)

      if (status == 0) then

        error stop 'Unexpected trailing hydroflow record'

      end if


    end if

    close (unit)

    if (policy == 1) then

      call read_lateral()

    end if


  end subroutine

  subroutine check_hydro_mode()

    use globals, only: drutes_config
    use ncglobvars, only: LSconservative, LSbank_noflow

    if (.not. LSconservative .or. .not. LSbank_noflow .or. drutes_config%dimen /= 2 .or. &
        (drutes_config%it_method == 1 .or. drutes_config%it_method == 2)) then

      error stop 'Hydro reconstruction requires conservative 2D Picard/no-flow banks'

    end if

  end subroutine check_hydro_mode

  subroutine read_hydro_profile(unit)

    use ncconfig, only: config_flag
    integer(kind=ikind), intent(in) :: unit
    integer :: i, status, policy, forcing_mode
    character(len=1024) :: line
    character(len=1) :: extra

    call check_hydro_mode()

    do i = 1, 2

      call record(unit, line, status)
      if (status /= 0) error stop 'Outlet profile requires two x y points in mesh coordinates'
      if (scan(line, ',/*') > 0) error stop 'Outlet profile requires two x y points in mesh coordinates'
      read (line, *, iostat=status) outlet_profile(:, i)
      if (status /= 0) error stop 'Outlet profile requires two x y points in mesh coordinates'
      read (line, *, iostat=status) outlet_profile(:, i), extra
      if (status >= 0) error stop 'Outlet profile requires exactly two coordinates per point'

    end do

    if (.not. all(ieee_is_finite(outlet_profile))) error stop 'Nonfinite outlet profile coordinates'
    if (norm2(outlet_profile(:, 2) - outlet_profile(:, 1)) <= epsilon(1.0_rkind)) &
      error stop 'Outlet profile points must be distinct'

    policy = 0
    forcing_mode = 1
    correction_limit = 1.0_rkind
    call record(unit, line, status)

    if (status == 0 .and. adjustl(line) == 'hydraulic settings') then

      call read_profile_setting(unit, 'lateral source policy', int_value=policy)
      call read_profile_setting(unit, 'forcing mode', int_value=forcing_mode)
      call read_profile_setting(unit, 'flux-correction limit', real_value=correction_limit)
      call config_flag(unit, drop_unported_components)
      call record(unit, line, status)

    end if

    if (status /= 0 .or. adjustl(line) /= 'end transport') error stop 'Expected end transport after ADEnc outlet profile'
    if (policy < 0 .or. policy > 2) error stop 'Hydroflow lateral source policy must be 0, 1 or 2'
    call check_forcing_mode(forcing_mode)
    if (correction_limit <= 0) error stop 'Hydroflow correction limit must be positive'

    routed_lateral = policy == 2

    if (policy == 1) then

      call read_lateral()

    end if

    use_outlet_profile = .true.
    LShydro = .true.

  end subroutine read_hydro_profile

  subroutine read_profile_setting(unit, label, int_value, real_value)

    integer(kind=ikind), intent(in) :: unit
    character(len=*), intent(in) :: label
    integer, intent(out), optional :: int_value
    real(kind=rkind), intent(out), optional :: real_value
    character(len=1024) :: line
    integer :: status

    call record(unit, line, status)
    line = trim(adjustl(line))

    if (status /= 0 .or. scan(trim(line), ' ,/*'//achar(9)) > 0) then

      status = 1

    else if (present(int_value)) then

      read (line, *, iostat=status) int_value

    else

      read (line, *, iostat=status) real_value
      if (status == 0) then

        if (.not. ieee_is_finite(real_value)) status = 1

      end if

    end if

    if (status /= 0) then

      print '(a)', 'netcdf.conf: invalid or missing '//label
      error stop 'Invalid ADEnc hydraulic setting'

    end if

  end subroutine read_profile_setting

  ! Each group has an independently supplied TOTAL discharge and concentration.
  ! Distribution over listed FE triangles is uniform per area, not Q per triangle.

  subroutine read_lateral()

    use globals, only: end_time
    integer(kind=ikind) :: unit
    integer :: status, n, g, ne, nt, i, j, extra
    real(kind=rkind) :: t, q, c, unused
    character(len=1024) :: line

    open (newunit=unit, file='drutes.conf/netcdf/lateral.conf', status='old', action='read', iostat=status)

    if (status /= 0) then

      error stop 'Hydroflow policy 1 requires lateral.conf'

    end if

    if (.not. ieee_is_finite(end_time) .or. end_time <= 0) then

      error stop 'Invalid lateral-source simulation period'

    end if

    call record(unit, line, status)

    if (status /= 0) then

      error stop 'Missing lateral group count'

    end if

    read (line, *, iostat=status) n

    if (status /= 0) then

      error stop 'Invalid lateral group count'

    end if

    read (line, *, iostat=status) n, extra

    if (status >= 0 .or. n < 1 .or. scan(line, ',/*') > 0) then

      error stop 'Invalid lateral group count'

    end if

    allocate (lateral(n))

    do g = 1, n

      call record(unit, line, status)

      if (status /= 0) then

        error stop 'Missing lateral group sizes'

      end if

      read (line, *, iostat=status) ne, nt

      if (status /= 0) then

        error stop 'Invalid lateral group sizes'

      end if

      read (line, *, iostat=status) ne, nt, extra

      if (status >= 0 .or. ne < 1 .or. nt < 2 .or. scan(line, ',/*') > 0) then

        error stop 'Invalid lateral group sizes'

      end if

      allocate (lateral(g)%elements(ne), lateral(g)%time(nt), lateral(g)%water(nt), lateral(g)%solute(nt))

      do i = 1, ne

        call record(unit, line, status)

        if (status /= 0) then

          error stop 'Missing lateral element'

        end if

        read (line, *, iostat=status) j

        if (status /= 0) then

          error stop 'Invalid lateral element'

        end if

        read (line, *, iostat=status) j, extra

        if (status >= 0 .or. j < 1 .or. scan(line, ',/*') > 0) then

          error stop 'Invalid lateral element'

        end if

        if (any(lateral(g)%elements(:i - 1) == j)) then

          error stop 'Duplicate lateral element in one group'

        end if

        lateral(g)%elements(i) = j

      end do

      do i = 1, nt

        call record(unit, line, status)

        if (status /= 0) then

          error stop 'Missing lateral time Q C record'

        end if

        read (line, *, iostat=status) t, q, c

        if (status /= 0) then

          error stop 'Invalid lateral time Q C record'

        end if

        read (line, *, iostat=status) t, q, c, unused

        if (status >= 0 .or. scan(line, ',/*') > 0) then

          error stop 'Extra or invalid lateral time Q C field'

        end if

        if (.not. all(ieee_is_finite([t, q, c]))) then

          error stop 'Nonfinite lateral time Q C'

        end if

        if (t < 0 .or. q < 0 .or. c < 0) then

          error stop 'Lateral inputs require nonnegative time Q C (no withdrawals)'

        end if


        if (i == 1) then

          if (t /= 0) then

            error stop 'Lateral series must start at simulation time zero'

          end if


        else

          if (t <= lateral(g)%time(i - 1)) then

            error stop 'Lateral times must strictly increase'

          end if


        end if

        lateral(g)%time(i) = t
        lateral(g)%water(i) = q
        lateral(g)%solute(i) = q*c

        if (.not. ieee_is_finite(q*c)) then

          error stop 'Nonfinite lateral solute load'

        end if


      end do

      if (lateral(g)%time(nt) < end_time) then

        error stop 'Lateral series does not cover configured simulation period'

      end if


    end do

    call record(unit, line, status)

    if (status == 0) then

      error stop 'Unexpected trailing lateral record'

    end if

    close (unit)

  end subroutine

  !> Lateral source policy 2: the discharge of the river branches omitted from the transport mesh
  !! enters the receiving hydrological cells as clean water, i.e. it dilutes the solute.
  !! The discharge is spread uniformly over the active area of the receiving cell.
  subroutine prepare_routed_lateral()

    use globals, only: end_time
    use ncglobvars, only: el2ncgrid, ncfluxdata, ora_di_ini
    use ncrouting, only: routing_lateral_links
    use netcdfflux, only: ncflux_get_cell_id
    use core_tools, only: write_log

    logical, dimension(:), allocatable :: active
    logical, dimension(:), allocatable :: inlet
    integer(kind=ikind), dimension(:), allocatable :: donor
    integer(kind=ikind), dimension(:), allocatable :: receiver
    integer(kind=ikind) :: el
    integer(kind=ikind) :: i
    integer(kind=ikind) :: day
    integer(kind=ikind) :: hour
    integer(kind=ikind) :: ncells
    integer(kind=ikind) :: ntimes
    real(kind=rkind) :: discharge
    real(kind=rkind) :: total
    logical :: ok
    character(len=1024) :: message


    ncells = size(ncfluxdata%lat)*size(ncfluxdata%lon)

    allocate (active(ncells))
    allocate (inlet(ncells))

    active = .false.
    inlet = .false.

    do el = 1, size(area)

      if (area(el) <= 0) then

        cycle

      end if

      if (el2ncgrid(el) < 1 .or. el2ncgrid(el) > ncells) then

        error stop 'Active element outside the hydrological grid'

      end if

      active(el2ncgrid(el)) = .true.

    end do

    do i = 1, size(port_kind)

      if (port_kind(i) == -1) then

        el = owners(port_edge(i), 1)
        inlet(el2ncgrid(el)) = .true.

      end if

    end do

    call routing_lateral_links(active, inlet, donor, receiver)

    if (allocated(lateral)) then

      deallocate (lateral)

    end if

    ntimes = 1 + ceiling(end_time/86400.0_rkind, kind=ikind)

    if (ntimes < 2) then

      error stop 'Invalid routed lateral time window'

    end if

    allocate (lateral(size(donor)))

    do i = 1, size(donor)

      allocate (lateral(i)%time(ntimes))
      allocate (lateral(i)%water(ntimes))
      allocate (lateral(i)%solute(ntimes))

      lateral(i)%elements = pack([(int(el), el=1, size(area))], area > 0 .and. el2ncgrid == receiver(i))
      lateral(i)%solute = 0

    end do

    ! the outer loop runs over days, so each NetCDF time slice is read only once

    do day = 1, ntimes

      hour = ora_di_ini + 24*(day - 1)

      do i = 1, size(donor)

        call ncflux_get_cell_id(donor(i), hour, discharge, ok, message)

        if (.not. ok) then

          print *, 'Discharge of an omitted tributary: ', trim(message)
          error stop 'Invalid lateral Qrouted'

        end if

        if (.not. ieee_is_finite(discharge) .or. discharge < 0) then

          error stop 'Invalid lateral Qrouted'

        end if

        lateral(i)%time(day) = (day - 1)*86400.0_rkind
        lateral(i)%water(day) = discharge

      end do

    end do

    total = 0

    do i = 1, size(donor)

      total = total + lateral(i)%water(1)

      write (message, *) 'Lateral donor, receiver, initial Q [m3/s]: ', donor(i), receiver(i), lateral(i)%water(1)
      call write_log(trim(message))

    end do

    write (message, *) 'Clean mRM tributaries, initial total Q [m3/s]: ', size(donor), total
    call write_log(trim(message))


  end subroutine prepare_routed_lateral

  ! Knots are explicit events; no step crosses a change of interpolation segment.

  subroutine hydro_clip_step(t, dt)

    real(kind=rkind), intent(in) :: t
    real(kind=rkind), intent(in out) :: dt
    integer :: g, i

    if (.not. allocated(lateral)) then

      return

    end if


    do g = 1, size(lateral)

      if (t >= lateral(g)%time(size(lateral(g)%time))) then

        error stop 'Lateral series does not cover trial interval'

      end if


      do i = 2, size(lateral(g)%time)

        if (lateral(g)%time(i) > t) then

          dt = min(dt, lateral(g)%time(i) - t)
          exit

        end if

      end do

    end do

  end subroutine

  subroutine lateral_sample(t, water, solute)

    real(kind=rkind), intent(in) :: t
    real(kind=rkind), dimension(:), intent(out) :: water
    real(kind=rkind), dimension(:), intent(out) :: solute
    integer :: g, i, nt
    real(kind=rkind) :: fraction, q, load

    water = 0
    solute = 0

    if (.not. allocated(lateral)) then

      return

    end if


    do g = 1, size(lateral)

      nt = size(lateral(g)%time)

      if (.not. ieee_is_finite(t)) then

        error stop 'Invalid lateral forcing time'

      end if

      if (t < 0 .or. t > lateral(g)%time(nt)) then

        error stop 'Lateral series does not cover trial interval'

      end if

      i = 1

      do while (i < nt - 1)

        if (lateral(g)%time(i + 1) >= t) then

          exit

        end if

        i = i + 1

      end do

      fraction = (t - lateral(g)%time(i))/(lateral(g)%time(i + 1) - lateral(g)%time(i))

      q = (1 - fraction)*lateral(g)%water(i) + fraction*lateral(g)%water(i + 1)
      load = (1 - fraction)*lateral(g)%solute(i) + fraction*lateral(g)%solute(i + 1)
      water(lateral(g)%elements) = water(lateral(g)%elements) + q/lateral(g)%volume_area
      solute(lateral(g)%elements) = solute(lateral(g)%elements) + load/lateral(g)%volume_area

    end do

    if (.not. all(ieee_is_finite(water)) .or. .not. all(ieee_is_finite(solute))) then

      error stop 'Nonfinite distributed lateral source'

    end if


  end subroutine

  ! Depth-rate water source [m/s], solute source [concentration*m/s].
  ! Trial values are interval averages, shared by hydraulic balance and transport.

  subroutine hydro_sources(el, water, solute)

    integer, intent(in) :: el
    real(kind=rkind), intent(out) :: water, solute

    water = 0
    solute = 0

    if (.not. LShydro) then

      return

    end if

    if (.not. ready) then

      error stop 'Lateral source before hydraulic initialization'

    end if


    if (trial) then

      water = water_trial(el)
      solute = solute_trial(el)

    else

      water = water_state(el)
      solute = solute_state(el)

    end if

  end subroutine

  subroutine record(unit, line, status)

    integer(kind=ikind), intent(in) :: unit
    character(len=*), intent(out) :: line
    integer, intent(out) :: status
    integer :: comment

    do

      read (unit, '(A)', iostat=status) line

      if (status /= 0) then

        return

      end if

      comment = index(line, '#')

      if (comment > 0) then

        line = line(:comment - 1)

      end if

      if (len_trim(line) > 0) then

        return

      end if


    end do

  end subroutine

  ! Preserve the existing empirical velocity law, including its width cancellation.

  function hydro_velocity(Q, W) result(v)

    use ncglobvars, only: vref, Qref
    real(kind=rkind), intent(in) :: Q, W
    real(kind=rkind) :: v, k, m

    m = 3.0_rkind/5.0_rkind

    if (Q <= 0 .or. W <= 0 .or. Qref <= 0 .or. vref <= 0) then

      error stop 'Invalid hydraulic velocity inputs'

    end if

    k = vref*W**(1 - m)/Qref**(1 - m)
    v = k*Q**(1 - m)/W**(1 - m)

  end function

  ! Opt-in P0 homogenization: ONE centroid hydro cell defines geometry, Q and H.
  ! Not exact cut-cell geometry. The approximation and removed elements are logged.

  subroutine hydro_filter()

    use globals, only: elements, nodes
    use ncglobvars, only: ncfluxdata, Qmin, ora_di_ini
    use ncfluxarea, only: ncflux_active_width
    use netcdfflux, only: ncflux_get_xy_cell
    use core_tools, only: write_log
    integer :: e, removed
    real(kind=rkind), dimension(2) :: xy
    real(kind=rkind) :: Q
    logical :: ok
    character(len=1024) :: message

    raw_hour = -huge(1)
    projection_cached = .false.

    if (allocated(raw_depth)) then

      deallocate (raw_depth, raw_q, cached_target, cached_flux)

    end if

    removed = 0

    do e = 1, elements%kolik

      if (.not. ncfluxdata%activeel(e)) then

        cycle

      end if

      xy = sum(nodes%data(elements%data(e, :), 1:2), dim=1)/3
      call ncflux_get_xy_cell(xy(1), xy(2), ora_di_ini, Q, ok, message)

      if (.not. ok .or. Q < Qmin .or. Q <= 0 .or. ncflux_active_width(int(e, ikind)) <= 0) then

        ncfluxdata%activeel(e) = .false.
        removed = removed + 1

      end if

    end do

    write (message, *) 'ADEnc hydroflow P0 centroid domain; removed invalid/zero-width elements=', removed
    call write_log(trim(message))

  end subroutine

  recursive subroutine hydro_initialize(original_edge)

    use globals, only: elements, nodes, facets
    use geom_tools, only: init_facets
    use ncglobvars, only: ncfluxdata, bank_edges, open_edges, addedbc
    use pde_objs, only: pde
    use core_tools, only: write_log
    integer(kind=ikind), dimension(:), intent(in) :: original_edge
    integer(kind=ikind), dimension(:), allocatable :: facet_edge
    integer(kind=ikind), dimension(:), allocatable :: edge_facet
    integer(kind=ikind) :: f
    integer, dimension(:), allocatable :: root
    logical, dimension(:), allocatable :: inlet_node
    logical, dimension(:), allocatable :: has_in
    logical, dimension(:), allocatable :: has_out
    logical, dimension(:), allocatable :: remove
    logical, dimension(:), allocatable :: removed_root
    logical, dimension(:), allocatable :: mesh_exterior
    integer :: e, k, a, b, item, nedge, p, n, r, e2, removed
    character(len=256) :: message
    real(kind=rkind), dimension(2) :: aa
    real(kind=rkind), dimension(2) :: bb
    real(kind=rkind), dimension(2) :: cc
    real(kind=rkind), dimension(2) :: side
    real(kind=rkind), dimension(elements%kolik, 2) :: qraw
    real(kind=rkind), dimension(elements%kolik) :: rate

    if (.not. LShydro) then

      return

    end if

    raw_hour = -huge(1)
    projection_cached = .false.

    if (allocated(raw_depth)) then

      deallocate (raw_depth, raw_q, cached_target, cached_flux)

    end if


    if (allocated(owners)) then

      deallocate (owners, edge_nodes, edge_of, orientation, port_edge, area, center, edge_length, normal, port_id)

    end if

    if (allocated(depth_state)) then

      deallocate (depth_state, depth_trial, flux_state, flux_trial)
      deallocate (water_state, water_trial, solute_state, solute_trial)

    end if

    n = elements%kolik
    ! active-domain edges numbered in the order of first appearance; topology and geometry from the
    ! global facet table (ADEnc edge k joins local nodes (k, k+1) = facet opposite local vertex opposite(k))
    call init_facets()
    allocate (facet_edge(facets%kolik), edge_facet(3*n), owners(3*n, 2), edge_nodes(3*n, 2))
    allocate (edge_of(3, n), orientation(3, n), area(n), center(n, 2), edge_length(3*n), normal(3*n, 2))
    facet_edge = 0
    owners = 0
    edge_of = 0
    orientation = 0
    area = 0
    nedge = 0

    do e = 1, n

      if (.not. ncfluxdata%activeel(e)) then

        cycle

      end if

      aa = nodes%data(elements%data(e, 1), 1:2)
      bb = nodes%data(elements%data(e, 2), 1:2)
      cc = nodes%data(elements%data(e, 3), 1:2)
      side = bb - aa
      area(e) = abs(side(1)*(cc(2) - aa(2)) - side(2)*(cc(1) - aa(1)))/2

      if (area(e) <= 0) then

        error stop 'Degenerate hydroflow triangle'

      end if

      center(e, :) = (aa + bb + cc)/3

      do k = 1, 3

        f = elements%facet(e, opposite(k))
        item = facet_edge(f)

        if (item == 0) then

          nedge = nedge + 1
          item = nedge
          facet_edge(f) = item
          edge_facet(item) = f
          owners(item, 1) = e
          edge_nodes(item, :) = facets%data(f, 1:2)
          orientation(k, e) = 1
          edge_length(item) = facets%measure(f)

          ! unit normal pointing out of the first active owner
          if (facets%el(f, 1) == e) then
            normal(item, :) = facets%normal(f, 1:2)
          else if (facets%el(f, 2) == e) then
            normal(item, :) = -facets%normal(f, 1:2)
          else
            error stop 'Nonmanifold hydroflow edge'
          end if

        else

          if (owners(item, 2) /= 0) then

            error stop 'Nonmanifold hydroflow edge'

          end if

          owners(item, 2) = e
          orientation(k, e) = -1

        end if

        edge_of(k, e) = item

      end do

    end do

    if (nedge == 0) then

      error stop 'Empty hydroflow domain'

    end if

    owners = owners(:nedge, :)
    edge_nodes = edge_nodes(:nedge, :)
    edge_length = edge_length(:nedge)
    normal = normal(:nedge, :)

    if (use_outlet_profile .and. .not. allocated(ports)) then

      ! Inlets require a true mesh boundary. An inactive neighbour makes an
      ! edge an active-domain boundary, but not a full-mesh boundary.
      allocate (mesh_exterior(nedge))
      mesh_exterior = facets%el(edge_facet(1:nedge), 2) == 0

      call build_profile_ports(original_edge, mesh_exterior)

    end if

    allocate (port_edge(size(port_kind)), port_id(size(port_kind)), &
              inlet_node(nodes%kolik), root(n), has_in(n), has_out(n))
    inlet_node = .false.
    has_in = .false.
    has_out = .false.
    port_edge = 0
    port_id = 0

    do e = 1, n

      root(e) = e

    end do

    do item = 1, nedge

      e2 = owners(item, 2)

      if (e2 == 0) then

        cycle

      end if

      a = find_root(root, owners(item, 1))
      b = find_root(root, e2)
      root(b) = a

    end do

    do p = 1, size(port_kind)

      do item = 1, nedge

        if (all(edge_nodes(item, :) == ports(:, p))) then

          exit

        end if


      end do

      if (item > nedge) then

        error stop 'Hydroflow port is not an active FE edge'

      end if

      if (owners(item, 2) /= 0) then

        error stop 'Hydroflow port must be on active-domain boundary'

      end if

      if (any(port_edge == item)) then

        error stop 'Duplicate hydroflow port'

      end if

      port_edge(p) = item
      r = find_root(root, owners(item, 1))

      if (port_kind(p) == -1) then

        a = ports(1, p)
        b = ports(2, p)

        if (original_edge(a) <= 100 .or. original_edge(a) /= original_edge(b) .or. original_edge(a) == addedbc) then

          error stop 'Hydroflow inlet must have a real concentration boundary ID'

        end if

        inlet_node([a, b]) = .true.
        has_in(r) = .true.
        port_id(p) = original_edge(a)

      else

        has_out(r) = .true.

      end if

    end do

    do p = 1, size(port_kind)

      if (port_kind(p) /= -1) then

        cycle

      end if


      do k = 1, size(port_kind)

        if (port_kind(k) /= -1 .or. port_id(p) /= port_id(k)) then

          cycle

        end if

        if ((port_flow(p) == 0) .neqv. (port_flow(k) == 0)) then

          error stop 'Do not mix fixed and Qrouted inlet edges under one boundary ID'

        end if


      end do

    end do

    if (drop_unported_components) then

      allocate (remove(n), removed_root(n))
      remove = .false.
      removed_root = .false.

      do e = 1, n

        if (area(e) <= 0) then

          cycle

        end if

        r = find_root(root, e)
        ! Never hide an incomplete explicit inlet/outlet, or prune connected arms.

        if (has_in(r) .or. has_out(r)) then

          cycle

        end if

        remove(e) = .true.
        removed_root(r) = .true.

      end do

      removed = count(remove)

      if (removed > 0) then

        if (allocated(lateral)) then

          do p = 1, size(lateral)

            if (any(lateral(p)%elements > n)) then

              error stop 'Lateral element outside FE mesh'

            end if

            if (any(remove(lateral(p)%elements))) then

              error stop 'Cannot filter a component with explicit lateral sources'

            end if


          end do

        end if

        write (message, *) 'ADEnc hydroflow initial component filter: removed components=', count(removed_root), &
          ' elements=', removed, ' area[m2]=', sum(area, mask=remove)
        call write_log(trim(message))
        ncfluxdata%activeel = ncfluxdata%activeel .and. .not. remove
        pde(1)%assembly_mask = ncfluxdata%activeel
        inlet_node = .false.

        do e = 1, n

          if (ncfluxdata%activeel(e)) then

            inlet_node(elements%data(e, :)) = .true.

          end if


        end do

        where (.not. inlet_node) nodes%edge = addedbc
        ! Rebuild banks and edge topology from the restricted active domain.
        ! A single retry suffices: every retained component has an explicit port.
        call hydro_initialize(original_edge)
        return

      end if

    end if

    do e = 1, n

      if (area(e) <= 0) then

        cycle

      end if

      r = find_root(root, e)

      if (.not. has_in(r) .or. .not. has_out(r)) then

        error stop 'Every hydroflow component needs an explicit inlet and outlet'

      end if


    end do

    ! Every unlabelled exposed edge is a WATER bank, even on the exterior mesh.
    ! Only listed inlet nodes retain Dirichlet DOFs; outlet and bank nodes are free.
    bank_edges = .false.
    open_edges = .false.

    do e = 1, n

      if (area(e) <= 0) then

        cycle

      end if


      do k = 1, 3

        item = edge_of(k, e)
        bank_edges(k, e) = owners(item, 2) == 0
        open_edges(k, e) = .false.

        do p = 1, size(port_kind)

          if (port_edge(p) /= item) then

            cycle

          end if

          bank_edges(k, e) = .false.
          open_edges(k, e) = port_kind(p) == 1

        end do

      end do

      do k = 1, 3

        a = elements%data(e, k)
        nodes%edge(a) = 0

        if (inlet_node(a)) then

          nodes%edge(a) = original_edge(a)

        end if


      end do

    end do

    do p = 1, size(port_kind)

      if (port_kind(p) == 1 .and. any(inlet_node(ports(:, p)))) then

        error stop 'Hydroflow inlet and outlet cannot share a node'

      end if


    end do

    allocate (depth_state(n), depth_trial(n), flux_state(nedge), flux_trial(nedge))
    allocate (raw_depth(n, 2), raw_q(n, 2, 2), cached_target(n), cached_flux(nedge))
    allocate (water_state(n), water_trial(n), solute_state(n), solute_trial(n))

    if (routed_lateral) then

      call prepare_routed_lateral()

    end if

    if (allocated(lateral)) then

      do p = 1, size(lateral)

        if (any(lateral(p)%elements > n)) then

          error stop 'Lateral element outside FE mesh'

        end if

        if (any(area(lateral(p)%elements) <= 0)) then

          error stop 'Lateral source element is inactive'

        end if

        lateral(p)%volume_area = sum(area(lateral(p)%elements))

      end do

    end if

    call lateral_sample(0.0_rkind, water_state, solute_state)
    call raw_field(0.0_rkind, depth_state, qraw, rate)
    depth_trial = depth_state
    call project_field(qraw, area*(water_state - rate), flux_state)
    water_trial = water_state
    solute_trial = solute_state
    flux_trial = flux_state
    trial = .false.
    ready = .true.

  end subroutine

  ! Build ports on the active edge graph. The segment runs along the opening;
  ! a narrow band on both sides accommodates the jagged triangle boundary.
  subroutine build_profile_ports(original_edge, mesh_exterior)

    use globals, only: nodes
    use ncglobvars, only: ncfluxdata, addedbc
    use core_tools, only: write_log
    integer(kind=ikind), dimension(:), intent(in) :: original_edge
    logical, dimension(:), intent(in) :: mesh_exterior
    integer, dimension(:), allocatable :: kind_of_edge, candidates
    integer :: i, j, a, b, e, ni, no, p
    real(kind=rkind), dimension(2) :: tangent, profile_normal, delta
    real(kind=rkind), dimension(:, :), allocatable :: along_end, across_end
    real(kind=rkind) :: span, along, across, eps, half_band, interval, fraction, other_distance
    character(len=256) :: message

    tangent = outlet_profile(:, 2) - outlet_profile(:, 1)
    span = norm2(tangent)
    tangent = tangent/span
    profile_normal = [-tangent(2), tangent(1)]
    half_band = 0.025_rkind*span
    eps = 32*epsilon(span)*maxval(abs(outlet_profile))
    allocate (kind_of_edge(size(edge_nodes, 1)))
    kind_of_edge = 0

    do i = 1, size(edge_nodes, 1)

      if (owners(i, 2) /= 0) cycle
      a = edge_nodes(i, 1)
      b = edge_nodes(i, 2)
      e = owners(i, 1)

      if (original_edge(a) > 100 .and. original_edge(a) /= addedbc .and. original_edge(a) == original_edge(b)) then

        if (mesh_exterior(i)) kind_of_edge(i) = -1
        cycle

      end if

      ! Never reclassify a physical concentration boundary as an outlet.
      if (original_edge(a) > 100 .or. original_edge(b) > 100) cycle
      delta = (nodes%data(a, 1:2) + nodes%data(b, 1:2))/2 - outlet_profile(:, 1)
      along = dot_product(delta, tangent)
      across = dot_product(delta, profile_normal)
      if (along < -eps .or. along > span + eps .or. abs(across) > half_band + eps) cycle
      if (dot_product(normal(i, :), ncfluxdata%fluxvct(e, :)) <= 0.25_rkind) cycle
      ! Compare flow and the outward edge normal across the profile.
      ! Reversing the endpoints flips both projections, not their product.
      if (dot_product(profile_normal, normal(i, :))* &
          dot_product(profile_normal, ncfluxdata%fluxvct(e, :)) <= 0.0_rkind) cycle
      kind_of_edge(i) = 1

    end do

    ! If two nearby boundaries occupy the same part of the profile, use
    ! the nearest one at each candidate midpoint, not one triangle globally.
    candidates = pack([(i, i=1,size(kind_of_edge))], kind_of_edge == 1)
    allocate (along_end(2, size(candidates)), across_end(2, size(candidates)))

    do i = 1, size(candidates)

      do j = 1, 2

        a = edge_nodes(candidates(i), j)
        delta = nodes%data(a, 1:2) - outlet_profile(:, 1)
        along_end(j, i) = dot_product(delta, tangent)
        across_end(j, i) = dot_product(delta, profile_normal)

      end do

    end do

    do i = 1, size(candidates)

      along = sum(along_end(:, i))/2
      across = abs(sum(across_end(:, i))/2)

      do j = 1, size(candidates)

        if (i == j) cycle
        interval = along_end(2, j) - along_end(1, j)
        if (abs(interval) <= eps) cycle
        fraction = (along - along_end(1, j))/interval
        if (fraction <= 0.0_rkind .or. fraction >= 1.0_rkind) cycle
        other_distance = abs(across_end(1, j) + fraction*(across_end(2, j) - across_end(1, j)))

        if (other_distance + eps < across) then

          kind_of_edge(candidates(i)) = 0
          exit

        end if

      end do

    end do

    ni = count(kind_of_edge == -1)
    no = count(kind_of_edge == 1)
    write (message, '(a,i0,a,i0)') 'ADEnc outlet profile: inlet edges=', ni, ', outlet edges=', no
    call write_log(trim(message))
    if (ni == 0) error stop 'ADEnc outlet profile: no active inlet edges with a physical boundary tag'
    if (no == 0) error stop 'ADEnc outlet profile: no outward-flowing active edges; check profile position and alignment'

    allocate (ports(2, ni + no), port_kind(ni + no), port_flow(ni + no))
    p = 0

    do i = 1, size(kind_of_edge)

      if (kind_of_edge(i) == 0) cycle
      p = p + 1
      ports(:, p) = edge_nodes(i, :)
      port_kind(p) = kind_of_edge(i)

    end do

    port_flow = 0

  end subroutine build_profile_ports

  integer function find_root(root, i) result(r)
    integer, dimension(:), intent(in out) :: root
    integer, intent(in) :: i
    integer :: a, b

    r = i

    do while (root(r) /= r)

      r = root(r)

    end do

    a = i

    do while (root(a) /= a)

      b = root(a)
      root(a) = r
      a = b

    end do

  end function

  !> Discharge vectors and depths of the elements at time t, both interpolated linearly between the daily values.
  !! Daily steps are not possible: a jump of the depth (storage) would have to be balanced within a single time step,
  !! and the balancing fluxes grow as 1/dt.
  subroutine raw_field(t, depth, qraw, rate)

    use ncglobvars, only: ora_di_ini
    real(kind=rkind), intent(in) :: t
    real(kind=rkind), dimension(:), intent(out) :: depth
    real(kind=rkind), dimension(:, :), intent(out) :: qraw
    real(kind=rkind), dimension(:), intent(out), optional :: rate
    integer :: hour, day
    real(kind=rkind) :: fraction

    if (.not. ieee_is_finite(t) .or. t < 0) then

      error stop 'Invalid hydroflow forcing time'

    end if

    day = floor(t/86400.0_rkind)
    hour = int(ora_di_ini) + day*24

    if (raw_hour /= hour) then

      call raw_sample(hour, raw_depth(:, 1), raw_q(:, :, 1))
      call raw_sample(hour + 24, raw_depth(:, 2), raw_q(:, :, 2))

      raw_hour = hour

    end if

    fraction = (t - day*86400.0_rkind)/86400.0_rkind

    depth = (1 - fraction)*raw_depth(:, 1) + fraction*raw_depth(:, 2)
    qraw = (1 - fraction)*raw_q(:, :, 1) + fraction*raw_q(:, :, 2)

    if (present(rate)) then

      rate = (raw_depth(:, 2) - raw_depth(:, 1))/86400.0_rkind

    end if

    raw_time = t

  end subroutine

  subroutine raw_sample(hour, depth, qraw)

    use ncglobvars, only: ncfluxdata
    use netcdfflux, only: ncflux_get_xy_cell
    use ncfluxarea, only: ncflux_active_width
    integer, intent(in) :: hour
    real(kind=rkind), dimension(:), intent(out) :: depth
    real(kind=rkind), dimension(:, :), intent(out) :: qraw
    integer :: e
    real(kind=rkind) :: Q, W
    logical :: ok
    character(len=1024) :: message

    depth = 1
    qraw = 0

    do e = 1, size(depth)

      if (area(e) <= 0) then

        cycle

      end if

      call ncflux_get_xy_cell(center(e, 1), center(e, 2), int(hour, ikind), Q, ok, message)

      if (.not. ok .or. .not. ieee_is_finite(Q) .or. Q <= 0) then

        error stop 'Hydroflow fixed domain became dry/missing: wetting/drying is not implemented'

      end if

      W = ncflux_active_width(int(e, ikind))

      if (W <= 0) then

        error stop 'Hydroflow width vanished'

      end if

      if (abs(norm2(ncfluxdata%fluxvct(e, :)) - 1) > 1.e-10_rkind) then

        error stop 'Hydroflow requires unit channel directions'

      end if

      qraw(e, :) = Q/W*ncfluxdata%fluxvct(e, :)
      depth(e) = Q/(W*hydro_velocity(Q, W))

      if (.not. ieee_is_finite(depth(e)) .or. depth(e) <= 0) then

        error stop 'Invalid hydroflow storage'

      end if


    end do

  end subroutine

  subroutine hydro_begin(t, dt, start_time)

    real(kind=rkind), intent(in) :: t, dt
    real(kind=rkind), intent(in), optional :: start_time
    real(kind=rkind), dimension(:, :), allocatable :: qraw
    real(kind=rkind), dimension(:), allocatable :: target
    real(kind=rkind), dimension(:), allocatable :: water_old
    real(kind=rkind), dimension(:), allocatable :: solute_old
    real(kind=rkind) :: start, span

    if (.not. LShydro) then

      return

    end if

    if (.not. ready .or. dt <= 0) then

      error stop 'Hydroflow step before initialization/invalid dt'

    end if

    allocate (qraw(size(area), 2), target(size(area)), water_old(size(area)), solute_old(size(area)))
    start = max(0.0_rkind, t - dt)
    ! The forcing endpoint is a left-limit timestamp; subtracting dt can put
    ! a knot-aligned start just BEFORE its knot. Use the actual solver start.

    if (present(start_time)) then

      start = start_time

    end if

    ! Caller clips at knots. Exact interval mean of linear Q and Q*C.
    span = dt
    call hydro_clip_step(start, span)

    if (dt - span > 32*epsilon(dt)*max(1.0_rkind, abs(t), dt)) then

      error stop 'Hydraulic trial crosses a lateral forcing knot'

    end if

    call lateral_sample(start, water_old, solute_old)
    call lateral_sample(t, water_trial, solute_trial)

    water_trial = (water_old + water_trial)/2
    solute_trial = (solute_old + solute_trial)/2
    call raw_field(t, depth_trial, qraw)
    target = area*(water_trial - (depth_trial - depth_state)/dt)
    call project_field(qraw, target, flux_trial)
    trial = .true.

  end subroutine

  subroutine hydro_end(accepted)

    logical, intent(in) :: accepted

    if (.not. LShydro) then

      return

    end if


    if (accepted) then

      depth_state = depth_trial
      flux_state = flux_trial
      water_state = water_trial
      solute_state = solute_trial

    end if

    trial = .false.

  end subroutine

  subroutine project_field(qraw, target, flux)

    use core_tools, only: write_log
    real(kind=rkind), dimension(:, :), intent(in) :: qraw
    real(kind=rkind), dimension(:), intent(in) :: target
    real(kind=rkind), dimension(:), intent(out) :: flux
    real(kind=rkind), dimension(size(flux)) :: preferred
    real(kind=rkind), dimension(size(flux)) :: fixed_value
    real(kind=rkind), dimension(size(flux)) :: weight
    real(kind=rkind), dimension(2) :: q
    real(kind=rkind) :: error
    real(kind=rkind) :: change
    real(kind=rkind) :: total_length
    logical, dimension(size(flux)) :: fixed
    logical, dimension(size(flux)) :: outflow
    logical :: ok
    integer :: i, e, j, p, k, iterations, bounded, passes
    character(len=256) :: message

    if (projection_cached .and. projected_time == raw_time) then

      if (all(target == cached_target)) then

        flux = cached_flux
        return

      end if

    end if

    outflow = .false.

    do i = 1, size(flux)

      e = owners(i, 1)
      j = owners(i, 2)
      q = qraw(e, :)

      if (j > 0) then

        q = (q + qraw(j, :))/2

      end if

      preferred(i) = edge_length(i)*dot_product(q, normal(i, :))
      weight(i) = edge_length(i)**2/area(e)

      if (j > 0) then

        weight(i) = edge_length(i)**2/(area(e) + area(j))

      end if

      fixed(i) = j == 0
      fixed_value(i) = 0

    end do

    do p = 1, size(port_kind)

      i = port_edge(p)

      if (port_kind(p) == -1) then

        fixed_value(i) = -port_flow(p)

        if (port_flow(p) == 0) then

          ! A real inlet ID represents one port. Split its Qrouted discharge
          ! across all listed edges, rather than injecting the full Q per edge.
          total_length = 0

          do k = 1, size(port_kind)

            if (port_kind(k) == -1 .and. port_id(k) == port_id(p)) then

              total_length = total_length + edge_length(port_edge(k))

            end if


          end do

          e = owners(i, 1)
          fixed_value(i) = -norm2(qraw(e, :))*hydro_width(e)*edge_length(i)/total_length

        end if

      else

        fixed(i) = .false.
        outflow(i) = .true.

      end if

    end do

    call hydro_project_outflow(owners, preferred, weight, fixed, fixed_value, outflow, target, &
                               hydraulic_rtol, hydraulic_max_iterations, flux, ok, iterations, error, bounded, passes)

    if (.not. ok) then

      error stop 'Hydroflow outflow-constrained solve failed: check water balance/ports/solver'

    end if

    change = norm2(flux - preferred)/max(norm2(preferred), tiny(1.0_rkind))
    write (message, *) 'ADEnc hydroflow: iterations=', iterations, ' water residual=', error, ' flux correction=', change
    call write_log(trim(message))
    write (message, *) 'ADEnc hydroflow: zero-bound outlets=', bounded, ' projection passes=', passes
    call write_log(trim(message))

    if (change > correction_limit) then

      error stop 'Hydroflow correction exceeds configured limit; check ports/domain/hydrology'

    end if


    do p = 1, size(port_kind)

      if (port_kind(p) == 1 .and. flux(port_edge(p)) < -hydraulic_rtol) then

        error stop 'Hydroflow outlet reversed: an inflow concentration is required'

      end if


    end do

    cached_target = target
    cached_flux = flux
    projected_time = raw_time
    projection_cached = .true.

  end subroutine

  function hydro_width(e) result(w)

    use ncfluxarea, only: ncflux_active_width
    integer, intent(in) :: e
    real(kind=rkind) :: w

    w = ncflux_active_width(int(e, ikind))

  end function

  ! Hydraulic outlets may discharge or close, but cannot supply unconfigured
  ! incoming water/solute. Solve the weighted projection with F_out >= 0.
  ! NOT post-solve clipping: binding an outlet re-solves ALL water balances.
  ! This monotone active set is specific to exterior, one-owner edge bounds:
  ! B W B^T is an M-matrix. Removing a negative outlet decreases the remaining
  ! potentials, so bound multipliers remain nonnegative (no release needed).
  ! Interior one-way bounds are NOT supported by this algorithm.

  subroutine hydro_project_outflow(owner, preferred, weight, fixed, fixed_value, outflow, target, rtol, maxiter, &
                                   flux, ok, iterations, error, bounded, passes)

    integer, dimension(:, :), intent(in) :: owner
    integer, intent(in) :: maxiter
    real(kind=rkind), dimension(:), intent(in) :: preferred
    real(kind=rkind), dimension(:), intent(in) :: weight
    real(kind=rkind), dimension(:), intent(in) :: fixed_value
    real(kind=rkind), dimension(:), intent(in) :: target
    real(kind=rkind), intent(in) :: rtol
    logical, dimension(:), intent(in) :: fixed
    logical, dimension(:), intent(in) :: outflow
    real(kind=rkind), dimension(:), intent(out) :: flux
    real(kind=rkind), intent(out) :: error
    logical, intent(out) :: ok
    integer, intent(out) :: iterations, bounded, passes
    logical, dimension(size(preferred)) :: active
    logical, dimension(size(preferred)) :: negative
    logical :: solved
    real(kind=rkind), dimension(size(preferred)) :: values
    integer :: niter, i

    ok = .false.
    iterations = 0
    bounded = 0
    passes = 0
    error = huge(1.0_rkind)

    if (size(flux) /= size(preferred)) then

      return

    end if

    flux = preferred

    if (size(outflow) /= size(flux) .or. size(fixed) /= size(flux) .or. size(fixed_value) /= size(flux)) then

      return

    end if

    if (size(owner, 1) /= size(flux) .or. size(owner, 2) /= 2) then

      return

    end if


    do i = 1, size(flux)

      if (.not. outflow(i)) then

        cycle

      end if

      if (fixed(i) .or. owner(i, 2) /= 0) then

        return

      end if


    end do

    active = fixed
    values = fixed_value

    do passes = 1, count(outflow) + 1

      call hydro_project(owner, preferred, weight, active, values, target, rtol, maxiter, flux, solved, niter, error)
      iterations = iterations + niter

      if (.not. solved) then

        return

      end if

      negative = outflow .and. .not. active .and. flux < 0

      if (.not. any(negative)) then

        ok = .true.
        return

      end if

      where (negative)
        active = .true.
        values = 0

      end where

      bounded = bounded + count(negative)

    end do

  end subroutine

  ! min sum((F-F0)**2 / weight), subject to B F=target and prescribed edges.
  ! Assemble B W B^T using the shared sparse matrix and PCG solver.
  ! Closed compatible components use one potential gauge; inconsistent ones fail.

  subroutine hydro_project(owner, preferred, weight, fixed, fixed_value, target, rtol, maxiter, &
                           flux, ok, iterations, error)

    use sparsematrix, only: smtx
    use sparse_operators, only: csr_matrix, diagonal_matrix
    use solvers, only: PCG

    integer, dimension(:, :), intent(in) :: owner
    integer, intent(in) :: maxiter
    real(kind=rkind), dimension(:), intent(in) :: preferred
    real(kind=rkind), dimension(:), intent(in) :: weight
    real(kind=rkind), dimension(:), intent(in) :: fixed_value
    real(kind=rkind), dimension(:), intent(in) :: target
    real(kind=rkind), intent(in) :: rtol
    logical, dimension(:), intent(in) :: fixed
    real(kind=rkind), dimension(:), intent(out) :: flux
    real(kind=rkind), intent(out) :: error
    logical, intent(out) :: ok
    integer, intent(out) :: iterations
    real(kind=rkind), dimension(size(target)) :: diagonal
    real(kind=rkind), dimension(size(target)) :: rhs
    real(kind=rkind), dimension(size(target)) :: lambda
    real(kind=rkind), dimension(size(target)) :: ap
    real(kind=rkind), dimension(size(target)) :: sumr
    real(kind=rkind) :: scale, tol, delta
    type(smtx) :: assembled
    type(csr_matrix) :: matrix
    type(diagonal_matrix) :: preconditioner
    integer(kind=ikind), dimension(size(target)) :: compact_index
    integer(kind=ikind), dimension(:), allocatable :: free_ids
    real(kind=rkind), dimension(:), allocatable :: reduced_rhs, solution
    integer(kind=ikind) :: n, row, col, count_iterations
    integer :: solver_error
    integer, dimension(size(target)) :: root
    integer :: i
    integer :: a
    integer :: b
    integer :: j
    integer, dimension(size(target)) :: gauges
    logical, dimension(size(target)) :: anchored
    logical, dimension(size(target)) :: pinned

    ok = .false.
    error = huge(1.0_rkind)
    iterations = 0
    flux = preferred

    if (size(target) == 0 .or. size(flux) == 0 .or. size(owner, 1) /= size(flux) .or. size(owner, 2) /= 2) then

      return

    end if

    if (size(weight) /= size(flux) .or. size(fixed) /= size(flux) .or. size(fixed_value) /= size(flux)) then

      return

    end if

    if (.not. ieee_is_finite(rtol)) then

      return

    end if

    if (rtol <= 0 .or. maxiter < 1) then

      return

    end if

    if (any(.not. ieee_is_finite(preferred)) .or. any(.not. ieee_is_finite(weight)) .or. &
        any(.not. ieee_is_finite(fixed_value)) .or. any(.not. ieee_is_finite(target))) then

      return

    end if

    if (any(weight <= 0)) then

      return

    end if

    diagonal = 0
    anchored = .false.
    pinned = .false.

    do i = 1, size(target)

      root(i) = i

    end do

    do i = 1, size(flux)

      a = owner(i, 1)
      b = owner(i, 2)

      if (a < 1 .or. a > size(target) .or. b < 0 .or. b > size(target) .or. a == b) then

        return

      end if


      if (fixed(i)) then

        flux(i) = fixed_value(i)
        cycle

      end if

      diagonal(a) = diagonal(a) + weight(i)

      if (b > 0) then

        diagonal(b) = diagonal(b) + weight(i)
        j = find_root(root, a)
        gauges(1) = find_root(root, b)
        root(gauges(1)) = j

      end if

    end do

    do i = 1, size(flux)

      if (.not. fixed(i) .and. owner(i, 2) == 0) then

        anchored(find_root(root, owner(i, 1))) = .true.

      end if


    end do

    call incidence(flux, ap)
    rhs = target - ap
    scale = max(1.0_rkind, maxval(abs(target)), maxval(abs(flux)))
    tol = rtol*scale
    sumr = 0
    gauges = 0

    do i = 1, size(target)

      a = find_root(root, i)
      sumr(a) = sumr(a) + rhs(i)
      gauges(a) = i

    end do

    do i = 1, size(target)

      if (gauges(i) == 0 .or. anchored(i)) then

        cycle

      end if

      if (abs(sumr(i)) > tol) then

        return

      end if

      pinned(gauges(i)) = .true.

    end do

    where (diagonal == 0) pinned = .true.
    lambda = 0
    compact_index = 0
    n = count(.not. pinned, kind=ikind)
    free_ids = pack([(row, row = 1, size(target, kind=ikind))], .not. pinned)
    allocate (solution(n))
    solution = 0
    reduced_rhs = rhs(free_ids)

    ! Known zero potentials (inactive elements and gauges) are eliminated.
    ! Preserve global FE numbering everywhere outside the algebraic solve.
    call assembled%init(n, n)

    do row = 1, n

      compact_index(free_ids(row)) = row
      call assembled%set(diagonal(free_ids(row)), row, row)

    end do

    call preconditioner%set_values(1.0_rkind/diagonal(free_ids))

    do i = 1, size(flux)

      if (fixed(i)) then

        cycle

      end if

      row = owner(i, 1)
      col = owner(i, 2)

      if (col > 0) then

        if (.not. pinned(row) .and. .not. pinned(col)) then

          call assembled%add(-weight(i), compact_index(row), compact_index(col))
          call assembled%add(-weight(i), compact_index(col), compact_index(row))

        end if

      end if

    end do

    if (n > 0) then

      call matrix%from_matrix(assembled)
      call PCG(A=matrix, Minv=preconditioner, b=reduced_rhs, x=solution, &
               itmax1=int(maxiter, ikind), abstol1=tol, ilev1=0, &
               itfin1=count_iterations, errcode1=solver_error)
      iterations = int(count_iterations)

      if (solver_error /= 0) then

        return

      end if

      lambda(free_ids) = solution

    end if

    do i = 1, size(flux)

      if (fixed(i)) then

        cycle

      end if

      delta = lambda(owner(i, 1))

      if (owner(i, 2) > 0) then

        delta = delta - lambda(owner(i, 2))

      end if

      flux(i) = flux(i) + weight(i)*delta

    end do

    call incidence(flux, ap)
    error = maxval(abs(ap - target))/scale
    ok = all(ieee_is_finite(flux)) .and. error <= 10*rtol

  contains

    subroutine incidence(f, v)

      real(kind=rkind), dimension(:), intent(in) :: f
      real(kind=rkind), dimension(:), intent(out) :: v
      integer :: k

      v = 0

      do k = 1, size(f)

        v(owner(k, 1)) = v(owner(k, 1)) + f(k)

        if (owner(k, 2) > 0) then

          v(owner(k, 2)) = v(owner(k, 2)) - f(k)

        end if


      end do

    end subroutine


  end subroutine

  pure subroutine hydro_rt0(vertices, volume, edge_flux, xy, q, divq)

    real(kind=rkind), dimension(3, 2), intent(in) :: vertices
    real(kind=rkind), intent(in) :: volume
    real(kind=rkind), dimension(3), intent(in) :: edge_flux
    real(kind=rkind), dimension(2), intent(in) :: xy
    real(kind=rkind), dimension(2), intent(out) :: q
    real(kind=rkind), intent(out) :: divq
    integer :: k

    q = 0

    do k = 1, 3

      q = q + edge_flux(k)*(xy - vertices(opposite(k), :))/(2*volume)

    end do

    divq = sum(edge_flux)/volume

  end subroutine

  subroutine hydro_value(el, xy, q, h, divq)

    use globals, only: elements, nodes
    integer, intent(in) :: el
    real(kind=rkind), dimension(2), intent(in) :: xy
    real(kind=rkind), dimension(2), intent(out) :: q
    real(kind=rkind), intent(out) :: h
    real(kind=rkind), intent(out) :: divq
    real(kind=rkind), dimension(3) :: f

    if (.not. ready) then

      error stop 'Hydroflow coefficients before initialization'

    end if

    q = 0
    h = 1
    divq = 0

    if (area(el) <= 0) then

      return

    end if


    if (trial) then

      f = orientation(:, el)*flux_trial(edge_of(:, el))
      h = depth_trial(el)

    else

      f = orientation(:, el)*flux_state(edge_of(:, el))
      h = depth_state(el)

    end if

    call hydro_rt0(nodes%data(elements%data(el, :), 1:2), area(el), f, xy, q, divq)

  end subroutine

  function hydro_normal_flux(el, k) result(qn)

    integer, intent(in) :: el, k
    real(kind=rkind) :: qn
    integer :: edge

    if (.not. ready) then

      error stop 'Hydroflow boundary before initialization'

    end if

    edge = edge_of(k, el)

    if (trial) then

      qn = orientation(k, el)*flux_trial(edge)/edge_length(edge)

    else

      qn = orientation(k, el)*flux_state(edge)/edge_length(edge)

    end if

  end function

end module nchydroflow

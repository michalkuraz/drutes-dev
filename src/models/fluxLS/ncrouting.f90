! Static mRM L11 routing graph. Use explicit links, not Q ordering or DEM slopes.
! Restart dimension names/orientation can be misleading: map by lat/lon centres.

module ncrouting

  use typy
  use netcdf
  use ncglobvars, only: ncfluxdata, el2ncgrid
  use nctools, only: latlong2utm
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: read_adenc_routing, routing_read, routing_cell, routing_element
  public :: routing_flow_direction
  public :: routing_lateral_links
  public :: routing_apply_directions, routing_close, routing_enabled, routing_path
  character(len=*), parameter :: routing_path = 'drutes.conf/netcdf/mRM_restart_001.nc'
  logical, protected :: routing_enabled = .false.
  logical :: ready = .false.
  integer, dimension(:), allocatable :: cell_node
  integer, dimension(:), allocatable :: node_cell
  integer, dimension(:), allocatable :: downstream
  integer, dimension(:), allocatable :: codes
  integer, dimension(:), allocatable :: upstream_count
  real(kind=rkind), dimension(:, :), allocatable :: centres

contains

  ! Required for every ADEnc initialization. Single-domain fixed filename.

  subroutine read_adenc_routing()

    use core_tools, only: write_log
    logical :: exists, ok
    character(len=1024) :: message

    call routing_close()
    inquire (file=routing_path, exist=exists)

    if (.not. exists) then

      error stop 'ADEnc requires drutes.conf/netcdf/mRM_restart_001.nc (mHM routing restart)'

    end if

    call routing_read(routing_path, ok, message)

    if (.not. ok) then

      print *, trim(message)
      error stop 'Invalid ADEnc routing network'

    end if

    write (message, '(A,I0,A,I0,A,I0)') 'ADEnc mRM routing: nodes=', size(downstream), &
      ', outlets=', count(downstream == 0), ', confluences=', count(upstream_count > 1)
    call write_log(trim(message))

  end subroutine

  ! Read original restart or its routing-only extract. No dynamic restart state
  ! is restored. Errors invalidate the entire cache (no partial graph exposure).

  subroutine routing_read(path, ok, message)

    character(len=*), intent(in) :: path
    logical, intent(out) :: ok
    character(len=*), intent(out) :: message
    integer :: nc
    integer :: status
    integer :: close_status
    integer :: vid
    integer :: nd
    integer, dimension(2) :: dims
    integer :: nx
    integer :: ny
    integer :: fill
    integer :: i, j, k, id, n, ilat, ilon, c, target, source, head, tail, seen
    integer, dimension(:, :), allocatable :: ids
    integer, dimension(:, :), allocatable :: mask
    integer, dimension(:, :), allocatable :: fdir
    integer, dimension(:), allocatable :: from
    integer, dimension(:), allocatable :: to
    integer, dimension(:), allocatable :: degree
    integer, dimension(:), allocatable :: queue
    real(kind=rkind), dimension(:, :), allocatable :: lat
    real(kind=rkind), dimension(:, :), allocatable :: lon
    logical, dimension(:), allocatable :: linked
    real(kind=rkind) :: x, y, dx, dy
    real(kind=rkind), parameter :: coordinate_tolerance = 1.e-7_rkind

    call routing_close()
    ok = .false.
    message = 'routing_read: invalid network'
    nc = -1

    if (.not. allocated(ncfluxdata%lat) .or. .not. allocated(ncfluxdata%lon)) then

      message = 'routing_read: initialize Qrouted axes first'
      return

    end if

    if (size(ncfluxdata%lat) < 1 .or. size(ncfluxdata%lon) < 1) then

      return

    end if


    if (any(.not. ieee_is_finite(ncfluxdata%lat)) .or. any(.not. ieee_is_finite(ncfluxdata%lon))) then

      message = 'routing_read: nonfinite Qrouted axes'
      return

    end if

    status = nf90_open(path, nf90_nowrite, nc)

    if (status /= nf90_noerr) then

      message = 'routing_read: cannot open '//trim(path)//': '//trim(nf90_strerror(status))
      return

    end if

    status = nf90_inq_varid(nc, 'L11_Id', vid)

    if (status /= nf90_noerr) then

      goto 900

    end if

    status = nf90_inquire_variable(nc, vid, ndims=nd)

    if (status /= nf90_noerr) then

      goto 900

    end if


    if (nd /= 2) then

      message = 'routing_read: L11_Id must be a 2D grid'
      goto 900

    end if

    status = nf90_inquire_variable(nc, vid, dimids=dims)

    if (status /= nf90_noerr) then

      goto 900

    end if

    status = nf90_inquire_dimension(nc, dims(1), len=nx)

    if (status /= nf90_noerr) then

      goto 900

    end if

    status = nf90_inquire_dimension(nc, dims(2), len=ny)

    if (status /= nf90_noerr) then

      goto 900

    end if

    allocate (ids(nx, ny), mask(nx, ny), fdir(nx, ny), lat(nx, ny), lon(nx, ny))
    status = nf90_get_var(nc, vid, ids)

    if (status /= nf90_noerr) then

      goto 900

    end if

    fill = -9999
    close_status = nf90_get_att(nc, vid, '_FillValue', fill)

    if (close_status /= nf90_noerr .and. close_status /= nf90_enotatt) then

      status = close_status
      goto 900

    end if

    call int_grid('L11_domain_mask', mask)

    if (status /= nf90_noerr) then

      goto 900

    end if

    call int_grid('L11_fDir', fdir)

    if (status /= nf90_noerr) then

      goto 900

    end if

    call real_grid('L11_domain_lat', lat)

    if (status /= nf90_noerr) then

      goto 900

    end if

    call real_grid('L11_domain_lon', lon)

    if (status /= nf90_noerr) then

      goto 900

    end if

    n = count(mask == 1)

    if (n < 1 .or. any(mask /= 0 .and. mask /= 1)) then

      message = 'routing_read: empty or invalid L11_domain_mask'
      goto 900

    end if

    allocate (cell_node(size(ncfluxdata%lat)*size(ncfluxdata%lon)), node_cell(n), downstream(n), &
              codes(n), centres(n, 2), upstream_count(n), linked(n))
    cell_node = 0
    node_cell = 0
    downstream = 0
    codes = 0
    upstream_count = 0
    linked = .false.

    do j = 1, ny

      do i = 1, nx

        if (mask(i, j) /= 1) then

          cycle

        end if

        id = ids(i, j)

        if (id < 1 .or. id > n) then

          message = 'routing_read: L11 IDs must cover 1..number of active nodes'
          goto 900

        end if

        if (node_cell(id) /= 0) then

          message = 'routing_read: duplicate L11 ID'
          goto 900

        end if

        if (.not. ieee_is_finite(lat(i, j)) .or. .not. ieee_is_finite(lon(i, j))) then

          message = 'routing_read: nonfinite L11 coordinates'
          goto 900

        end if

        ilat = minloc(abs(ncfluxdata%lat - lat(i, j)), dim=1)
        ilon = minloc(abs(ncfluxdata%lon - lon(i, j)), dim=1)

        if (abs(ncfluxdata%lat(ilat) - lat(i, j)) > coordinate_tolerance .or. &
            abs(ncfluxdata%lon(ilon) - lon(i, j)) > coordinate_tolerance) then

          message = 'routing_read: routing centres do not match Qrouted grid'
          goto 900

        end if

        c = (ilat - 1)*size(ncfluxdata%lon) + ilon

        if (cell_node(c) /= 0) then

          message = 'routing_read: multiple routing nodes map to one Qrouted cell'
          goto 900

        end if

        cell_node(c) = id
        node_cell(id) = c
        codes(id) = fdir(i, j)

        select case (codes(id))

        case (0, 1, 2, 4, 8, 16, 32, 64, 128)

        case default

          message = 'routing_read: invalid L11_fDir code'
          goto 900

        end select

        call latlong2utm(lat(i, j), lon(i, j), x, y)
        centres(id, :) = [x, y]

      end do

    end do

    call int_vector('L11_fromN', from)

    if (status /= nf90_noerr) then

      goto 900

    end if

    call int_vector('L11_toN', to)

    if (status /= nf90_noerr) then

      goto 900

    end if


    if (size(from) /= size(to)) then

      message = 'routing_read: unequal from/to lengths'
      goto 900

    end if

    do k = 1, size(from)

      source = from(k)
      target = to(k)
      ! mRM has a trailing fill record; the sink is represented by fDir=0.

      if (source == fill .and. target == fill) then

        cycle

      end if


      if (source < 1 .or. source > n .or. target < 1 .or. target > n) then

        message = 'routing_read: link references a missing node'
        goto 900

      end if

      if (linked(source)) then

        message = 'routing_read: duplicate downstream link'
        goto 900

      end if

      if (source == target) then

        message = 'routing_read: self-loop'
        goto 900

      end if

      if (codes(source) == 0) then

        message = 'routing_read: outlet has a downstream link'
        goto 900

      end if

      c = node_cell(source)
      id = node_cell(target)
      ilat = (c - 1)/size(ncfluxdata%lon)
      ilon = mod(c - 1, size(ncfluxdata%lon))

      if (abs(ilat - (id - 1)/size(ncfluxdata%lon)) > 1 .or. &
          abs(ilon - mod(id - 1, size(ncfluxdata%lon))) > 1) then

        message = 'routing_read: downstream cell is not a neighbouring hydrological cell'
        goto 900

      end if

      downstream(source) = target
      linked(source) = .true.
      upstream_count(target) = upstream_count(target) + 1
      dx = centres(target, 1) - centres(source, 1)
      dy = centres(target, 2) - centres(source, 2)

      if (.not. ieee_is_finite(dx) .or. .not. ieee_is_finite(dy) .or. norm2([dx, dy]) <= 0) then

        message = 'routing_read: invalid projected link'
        goto 900

      end if

    end do

    if (any((downstream == 0) .neqv. (codes == 0))) then

      message = 'routing_read: non-outlet node has no downstream link'
      goto 900

    end if

    ! Kahn traversal validates the complete directed graph, including tributaries.
    allocate (degree(n), queue(n))
    degree = upstream_count
    head = 1
    tail = 0
    seen = 0

    do id = 1, n

      if (degree(id) /= 0) then

        cycle

      end if

      tail = tail + 1
      queue(tail) = id

    end do

    do while (head <= tail)

      source = queue(head)
      head = head + 1
      seen = seen + 1
      target = downstream(source)

      if (target == 0) then

        cycle

      end if

      degree(target) = degree(target) - 1

      if (degree(target) /= 0) then

        cycle

      end if

      tail = tail + 1
      queue(tail) = target

    end do

    if (seen /= n) then

      message = 'routing_read: cycle in routing graph'
      goto 900

    end if

    close_status = nf90_close(nc)
    nc = -1

    if (close_status /= nf90_noerr) then

      status = close_status
      goto 900

    end if

    ready = .true.
    routing_enabled = .true.
    ok = .true.
    message = 'routing_read: everything ok'
    return
900 continue

    if (status /= nf90_noerr) then

      message = 'routing_read: NetCDF error: '//trim(nf90_strerror(status))

    end if

    if (nc /= -1) then

      close_status = nf90_close(nc)

    end if

    call routing_close()

  contains

    subroutine check_grid(name, v)

      character(len=*), intent(in) :: name
      integer, intent(out) :: v
      integer, dimension(2) :: d
      integer :: rank

      status = nf90_inq_varid(nc, name, v)

      if (status /= nf90_noerr) then

        return

      end if

      status = nf90_inquire_variable(nc, v, ndims=rank)

      if (status /= nf90_noerr) then

        return

      end if


      if (rank /= 2) then

        status = nf90_einval
        return

      end if

      status = nf90_inquire_variable(nc, v, dimids=d)

      if (status /= nf90_noerr) then

        return

      end if

      if (any(d /= dims)) then

        status = nf90_einval

      end if


    end subroutine

    subroutine int_grid(name, a)

      character(len=*), intent(in) :: name
      integer, dimension(:, :), intent(out) :: a
      integer :: v

      call check_grid(name, v)

      if (status == nf90_noerr) then

        status = nf90_get_var(nc, v, a)

      end if


    end subroutine

    subroutine real_grid(name, a)

      character(len=*), intent(in) :: name
      real(kind=rkind), dimension(:, :), intent(out) :: a
      integer :: v

      call check_grid(name, v)

      if (status == nf90_noerr) then

        status = nf90_get_var(nc, v, a)

      end if


    end subroutine

    subroutine int_vector(name, a)

      character(len=*), intent(in) :: name
      integer, dimension(:), allocatable, intent(out) :: a
      integer :: v
      integer :: rank
      integer, dimension(1) :: d
      integer :: length

      status = nf90_inq_varid(nc, name, v)

      if (status /= nf90_noerr) then

        return

      end if

      status = nf90_inquire_variable(nc, v, ndims=rank)

      if (status /= nf90_noerr) then

        return

      end if


      if (rank /= 1) then

        status = nf90_einval
        return

      end if

      status = nf90_inquire_variable(nc, v, dimids=d)

      if (status /= nf90_noerr) then

        return

      end if

      status = nf90_inquire_dimension(nc, d(1), len=length)

      if (status /= nf90_noerr) then

        return

      end if

      allocate (a(length))
      status = nf90_get_var(nc, v, a)

    end subroutine

  end subroutine routing_read

  ! Returns DRUtES hydrological cell indices (NOT mRM IDs or FE indices).
  ! Outlet: downstream_cell=0, direction=0, ok=true. No hidden outlet direction.
  ! fdir is the raw mRM code, intentionally not decoded as an assumed GIS D8.

  !> Finds the river branches omitted from the transport mesh that enter it directly.
  !! Only the last omitted cell above the mesh is returned, its discharge already contains everything upstream.
  !! A gap between two active reaches of one river is not a tributary, it stops the computation.
  subroutine routing_lateral_links(active, inlet, donor, receiver)

    !> .true. for the hydrological cells covered by the transport mesh
    logical, dimension(:), intent(in) :: active
    !> .true. for the cells with a prescribed inlet, their discharge already contains the tributaries
    logical, dimension(:), intent(in) :: inlet
    !> omitted cells supplying the water
    integer(kind=ikind), dimension(:), allocatable, intent(out) :: donor
    !> active cells receiving the water, the same order as donor
    integer(kind=ikind), dimension(:), allocatable, intent(out) :: receiver

    logical, dimension(:), allocatable :: gap
    integer(kind=ikind), dimension(:), allocatable :: donor_tmp
    integer(kind=ikind), dimension(:), allocatable :: receiver_tmp
    integer(kind=ikind) :: i
    integer(kind=ikind) :: next
    integer(kind=ikind) :: counter


    if (.not. ready) then

      error stop 'Missing routing graph for lateral inflows'

    end if

    if (size(active) /= size(cell_node) .or. size(inlet) /= size(active)) then

      error stop 'Invalid routing mask'

    end if

    if (any(active .and. cell_node == 0)) then

      error stop 'Active transport cell outside mRM graph'

    end if

    allocate (gap(size(node_cell)))
    allocate (donor_tmp(size(node_cell)))
    allocate (receiver_tmp(size(node_cell)))

    ! omitted cells located downstream of an active cell

    gap = .false.

    do i = 1, size(node_cell)

      if (.not. active(node_cell(i))) then

        cycle

      end if

      next = downstream(i)

      do while (next > 0)

        if (active(node_cell(next)) .or. gap(next)) then

          exit

        end if

        gap(next) = .true.
        next = downstream(next)

      end do

    end do

    ! links from an omitted cell to an active cell

    counter = 0

    do i = 1, size(node_cell)

      next = downstream(i)

      if (next <= 0 .or. active(node_cell(i))) then

        cycle

      end if

      if (.not. active(node_cell(next)) .or. inlet(node_cell(next))) then

        cycle

      end if

      if (gap(i)) then

        error stop 'Active mRM branch re-enters transport domain across an unresolved gap'

      end if

      counter = counter + 1
      donor_tmp(counter) = node_cell(i)
      receiver_tmp(counter) = node_cell(next)

    end do

    donor = donor_tmp(1:counter)
    receiver = receiver_tmp(1:counter)


  end subroutine routing_lateral_links

  subroutine routing_cell(cell, downstream_cell, upstream_cells, direction, fdir, ok)

    integer(kind=ikind), intent(in) :: cell
    integer(kind=ikind), intent(out) :: downstream_cell, fdir
    integer(kind=ikind), dimension(:), allocatable, intent(out) :: upstream_cells
    real(kind=rkind), dimension(2), intent(out) :: direction
    logical, intent(out) :: ok
    integer :: id, target, i, k

    downstream_cell = 0
    fdir = 0
    direction = 0
    ok = .false.
    allocate (upstream_cells(0))

    if (.not. ready) then

      return

    end if

    if (cell < 1 .or. cell > size(cell_node)) then

      return

    end if

    id = cell_node(cell)

    if (id == 0) then

      return

    end if

    fdir = int(codes(id), ikind)
    target = downstream(id)

    if (target > 0) then

      downstream_cell = int(node_cell(target), ikind)
      direction = centres(target, :) - centres(id, :)
      direction = direction/norm2(direction)

    end if

    deallocate (upstream_cells)
    allocate (upstream_cells(upstream_count(id)))
    k = 0

    do i = 1, size(downstream)

      if (downstream(i) /= id) then

        cycle

      end if

      k = k + 1
      upstream_cells(k) = int(node_cell(i), ikind)

    end do

    ok = .true.

  end subroutine

  ! FE array index -> containing hydrological cell -> routing graph.

  subroutine routing_element(element, downstream_cell, upstream_cells, direction, fdir, ok)

    integer(kind=ikind), intent(in) :: element
    integer(kind=ikind), intent(out) :: downstream_cell, fdir
    integer(kind=ikind), dimension(:), allocatable, intent(out) :: upstream_cells
    real(kind=rkind), dimension(2), intent(out) :: direction
    logical, intent(out) :: ok

    downstream_cell = 0
    fdir = 0
    direction = 0
    ok = .false.
    allocate (upstream_cells(0))

    if (.not. allocated(el2ncgrid)) then

      return

    end if

    if (element < 1 .or. element > size(el2ncgrid)) then

      return

    end if

    call routing_cell(el2ncgrid(element), downstream_cell, upstream_cells, direction, fdir, ok)

  end subroutine

  ! Convenience function for an FE array index. Always inspect ok: an outlet
  ! legitimately has no graph exit vector, whereas an invalid lookup has ok=false.

  function routing_flow_direction(element, ok) result(direction)

    integer(kind=ikind), intent(in) :: element
    logical, intent(out) :: ok
    real(kind=rkind), dimension(2) :: direction
    integer(kind=ikind) :: target, code
    integer(kind=ikind), dimension(:), allocatable :: upstream

    call routing_element(element, target, upstream, direction, code, ok)

  end function

  ! Apply BEFORE width/hydraulic preparation. At actual mRM sinks retain the
  ! explicitly configured channel direction: a graph ending gives no exit vector.

  subroutine routing_apply_directions(ok, message)

    use core_tools, only: write_log
    integer :: e, nchanged, nsink
    integer(kind=ikind) :: cell, target, code
    integer(kind=ikind), dimension(:), allocatable :: upstream
    real(kind=rkind), dimension(2) :: direction
    logical, intent(out) :: ok
    character(len=*), intent(out) :: message
    logical :: found

    ok = .false.
    message = 'routing_apply_directions: missing FE mapping/directions'

    if (.not. ready .or. .not. allocated(el2ncgrid)) then

      return

    end if

    if (.not. allocated(ncfluxdata%activeel) .or. .not. allocated(ncfluxdata%fluxvct)) then

      return

    end if

    if (size(ncfluxdata%activeel) /= size(el2ncgrid) .or. size(ncfluxdata%fluxvct, 1) /= size(el2ncgrid)) then

      return

    end if

    if (size(ncfluxdata%fluxvct, 2) /= 2) then

      return

    end if

    nchanged = 0
    nsink = 0

    do e = 1, size(el2ncgrid)

      if (.not. ncfluxdata%activeel(e)) then

        cycle

      end if

      cell = el2ncgrid(e)
      ! Unmapped/masked fringe triangles retain their existing zero-width handling.
      call routing_cell(cell, target, upstream, direction, code, found)

      if (.not. found) then

        cycle

      end if


      if (target == 0) then

        nsink = nsink + 1
        cycle

      end if

      ncfluxdata%fluxvct(e, :) = direction
      nchanged = nchanged + 1

    end do

    write (message, '(A,I0,A,I0)') 'ADEnc routing directions applied to FE=', nchanged, &
      '; mRM outlet FE retaining channel direction=', nsink
    call write_log(trim(message))
    ok = .true.

  end subroutine

  subroutine routing_close()

    ready = .false.
    routing_enabled = .false.

    if (allocated(cell_node)) then

      deallocate (cell_node, node_cell, downstream, codes, centres, upstream_count)

    end if


  end subroutine

end module ncrouting

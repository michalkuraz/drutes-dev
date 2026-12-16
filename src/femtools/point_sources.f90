! Copyright 2008 Michal Kuraz, Petr Mayer, Copyright 2016  Michal Kuraz, Petr Mayer, Johanna Bloecher

! This file is part of DRUtES.
! DRUtES is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
! DRUtES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
! You should have received a copy of the GNU General Public License
! along with DRUtES. If not, see <http://www.gnu.org/licenses/>.

!> \file point_sources.f90
!! \brief Point sources (e.g. outlets of waste water treatment plants), available for any model.
!! A model switches them on by setting pde%psrc_file in its linker. Each source has a constant
!! load L = Q*C [units of the solution * L^3/T], it is assigned to the element containing the
!! source point; if that element is not active (pde%assembly_mask), or the point lies outside
!! the mesh, the source is moved to the nearest active element provided its distance does not
!! exceed the tolerance given in the file, otherwise DRUtES stops and lists all such sources.
!! The load is the constant source density s = L/|el| on the element, integrated with the P1 basis
!! functions in the usual FEM way: node i receives int_el s phi_i dx = L/(D+1) on the right-hand side
!! (stiffmat::build_bvect), so each time step adds exactly dt*L to the solute mass; if some nodes of
!! the element carry a Dirichlet condition, their share goes to the free nodes (otherwise it would be
!! discarded with the replaced equation). The stabilizations use the same density L/|el|
!! (femtools/stabilization.f90).
!!
!! File format (comment lines start with #):
!!   tolerance [m]
!!   number of sources
!!   "name"  x  (y  (z))  Q  C          one line per source, D coordinates
!<
module point_sources

  use typy
  implicit none
  private
  public :: init_point_sources

contains

  !> reads and locates the point sources of all PDEs with pde%psrc_file set, fills pde%psrc_load
  subroutine init_point_sources()
    use pde_objs, only: pde
    integer(kind=ikind) :: proc

    do proc=1, ubound(pde,1)
      if (len_trim(pde(proc)%psrc_file) > 0) call read_locate(proc)
    end do

  end subroutine init_point_sources


  !> next record of the file: skips empty lines and comments (# to the end of line)
  subroutine next_record(unit, line, eof)
    integer, intent(in) :: unit
    character(len=*), intent(out) :: line
    logical, intent(out) :: eof
    integer :: ierr, k

    eof = .false.
    do
      read(unit, '(a)', iostat=ierr) line
      if (ierr /= 0) then
        eof = .true.
        RETURN
      end if
      k = index(line, '#')
      if (k > 0) line = line(:k-1)
      if (len_trim(line) > 0) RETURN
    end do

  end subroutine next_record


  !> distance from point p to the 2D triangle tri(3,2) (0 inside)
  function dist_triangle(tri, p) result(d)
    use geom_tools, only: inside
    real(kind=rkind), dimension(:,:), intent(in) :: tri
    real(kind=rkind), dimension(:), intent(in) :: p
    real(kind=rkind) :: d
    real(kind=rkind), dimension(2) :: a, b, ab
    real(kind=rkind) :: t
    integer :: k

    if (inside(tri, p, dimen_input=2_ikind)) then
      d = 0
      RETURN
    end if
    d = huge(d)
    do k=1, 3
      a = tri(k, 1:2)
      b = tri(modulo(k, 3) + 1, 1:2)
      ab = b - a
      t = max(0.0_rkind, min(1.0_rkind, dot_product(p(1:2) - a, ab)/dot_product(ab, ab)))
      d = min(d, norm2(p(1:2) - a - t*ab))
    end do

  end function dist_triangle


  subroutine read_locate(proc)
    use globals
    use global_objs
    use pde_objs, only: pde
    use geom_tools, only: inside
    use core_tools, only: write_log
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    integer(kind=ikind), intent(in) :: proc
    integer :: unit, ierr
    integer(kind=ikind) :: D, n, i, el, best, nfail, nmoved
    character(len=1024) :: line, msg
    character(len=256) :: fname
    character(len=128), dimension(:), allocatable :: names
    real(kind=rkind), dimension(:,:), allocatable :: xyz
    real(kind=rkind), dimension(:), allocatable :: q, c, dist
    integer(kind=ikind), dimension(:), allocatable :: elem
    real(kind=rkind) :: tol, dcur, dbest
    real(kind=rkind), dimension(4,3) :: domain
    logical :: eof, masked, found
    logical, dimension(4) :: dirichlet
    integer(kind=ikind) :: nfree, k, nd, code

    D = drutes_config%dimen
    fname = pde(proc)%psrc_file
    masked = allocated(pde(proc)%assembly_mask)

    open(newunit=unit, file=trim(fname), status="old", action="read", iostat=ierr)
    if (ierr /= 0) then
      print *, "unable to open the point source file: ", trim(fname)
      ERROR STOP
    end if

    call next_record(unit, line, eof)
    read(line, *, iostat=ierr) tol
    if (eof .or. ierr /= 0) then
      print *, trim(fname), ": the first record must be the tolerance [m] for moving a source to the nearest active element"
      ERROR STOP
    end if
    if (.not. ieee_is_finite(tol) .or. tol < 0) then
      print *, trim(fname), ": the tolerance must be finite and nonnegative"
      ERROR STOP
    end if

    call next_record(unit, line, eof)
    read(line, *, iostat=ierr) n
    if (eof .or. ierr /= 0 .or. n < 0) then
      print *, trim(fname), ": the second record must be the number of point sources"
      ERROR STOP
    end if

    allocate(names(n), xyz(n, D), q(n), c(n), dist(n), elem(n))

    do i=1, n
      call next_record(unit, line, eof)
      if (eof) then
        print *, trim(fname), ": expected", n, "point sources, found", i-1
        ERROR STOP
      end if
      read(line, *, iostat=ierr) names(i), xyz(i, 1:D), q(i), c(i)
      if (ierr /= 0) then
        print *, trim(fname), ": incorrect point source record (expected: ""name""  coordinates(1:D)  Q  C):"
        print *, trim(line)
        ERROR STOP
      end if
      if (.not. all(ieee_is_finite(xyz(i,1:D))) .or. .not. ieee_is_finite(q(i)) .or. .not. ieee_is_finite(c(i)) &
          .or. q(i) < 0 .or. c(i) < 0) then
        print *, trim(fname), ": point source ", trim(names(i)), " needs finite coordinates and nonnegative Q and C"
        ERROR STOP
      end if
    end do

    call next_record(unit, line, eof)
    if (.not. eof) then
      print *, trim(fname), ": unexpected record after the last point source:"
      print *, trim(line)
      ERROR STOP
    end if
    close(unit)

    ! ---- locate the sources
    elem = 0
    dist = huge(1.0_rkind)
    do i=1, n
      ! the element containing the point (an active one, if the PDE has an active domain)
      found = .false.
      do el=1, elements%kolik
        if (masked) then
          if (.not. pde(proc)%assembly_mask(el)) cycle
        end if
        domain(1:D+1, 1:D) = nodes%data(elements%data(el, 1:D+1), 1:D)
        if (inside(domain(1:D+1, 1:D), xyz(i, 1:D), dimen_input=D)) then
          elem(i) = el
          dist(i) = 0
          found = .true.
          EXIT
        end if
      end do
      if (found) cycle
      ! otherwise the nearest active element (2D)
      if (D /= 2) cycle
      best = 0
      dbest = huge(1.0_rkind)
      do el=1, elements%kolik
        if (masked) then
          if (.not. pde(proc)%assembly_mask(el)) cycle
        end if
        dcur = dist_triangle(nodes%data(elements%data(el, 1:3), 1:2), xyz(i, 1:2))
        if (dcur < dbest) then
          dbest = dcur
          best = el
        end if
      end do
      elem(i) = best
      dist(i) = dbest
    end do

    ! ---- report
    call write_log("point sources from file "//trim(fname)//", tolerance [m]:", real1=tol, text2="number:", int2=n)
    nfail = 0
    nmoved = 0
    do i=1, n
      if (elem(i) == 0 .or. dist(i) > tol) then
        nfail = nfail + 1
      else if (dist(i) > 0) then
        nmoved = nmoved + 1
      end if
      if (elem(i) > 0) then
        write(msg, '(a,a,a,i0,a,f10.1,a,es14.6)') "  point source """, trim(names(i)), """ element ", elem(i), &
             "  moved by [m] ", dist(i), "  load Q*C ", q(i)*c(i)
      else
        write(msg, '(a,a,a)') "  point source """, trim(names(i)), """ outside the mesh"
      end if
      call write_log(trim(msg))
    end do

    if (nfail > 0) then
      print *, " "
      print *, "ERROR in ", trim(fname), ": these point sources lie farther than the tolerance", tol, &
               " from the nearest active element:"
      do i=1, n
        if (elem(i) == 0) then
          print *, "   ", trim(names(i)), ": outside the mesh"
        else if (dist(i) > tol) then
          write(msg, '(a,a,a,f12.1,a,i0)') "   ", trim(names(i)), ": distance [m]", dist(i), "  nearest active element ", elem(i)
          print *, trim(msg)
        end if
      end do
      print *, "correct their coordinates or increase the tolerance"
      ERROR STOP
    end if

    if (nmoved > 0) call write_log("point sources moved to the nearest active element:", int1=nmoved)

    if (allocated(pde(proc)%psrc_load)) deallocate(pde(proc)%psrc_load)
    if (allocated(pde(proc)%psrc_node)) deallocate(pde(proc)%psrc_node)
    allocate(pde(proc)%psrc_load(elements%kolik), pde(proc)%psrc_node(elements%kolik, D+1))
    pde(proc)%psrc_load = 0
    pde(proc)%psrc_node = 0
    do i=1, n
      pde(proc)%psrc_load(elem(i)) = pde(proc)%psrc_load(elem(i)) + q(i)*c(i)
    end do

    ! nodal loads: the constant density s = L/|el| integrated with the P1 basis functions,
    ! int_el s phi_i dx = L/(D+1); a Dirichlet node would discard its share (its equation is
    ! replaced by the condition), so the load goes to the free nodes of the element instead
    do el=1, elements%kolik
      if (pde(proc)%psrc_load(el) == 0) cycle
      nfree = 0
      do k=1, D+1
        dirichlet(k) = .false.
        nd = elements%data(el, k)
        if (nodes%edge(nd) > 100) then
          call pde(proc)%bc(nodes%edge(nd))%value_fnc(pde(proc), el, k, code=code)
          dirichlet(k) = (code == 1 .or. code == 4)
        end if
        if (.not. dirichlet(k)) nfree = nfree + 1
      end do
      if (nfree == 0) then
        write(msg, '(a,i0,a)') "point source element ", el, " has Dirichlet conditions at all its nodes, move the source"
        print *, trim(msg)
        ERROR STOP
      end if
      if (nfree < D+1) then
        write(msg, '(a,i0,a)') "WARNING: point source element ", el, &
                               " touches a Dirichlet boundary, its load goes to the free nodes only"
        call write_log(trim(msg))
      end if
      do k=1, D+1
        if (.not. dirichlet(k)) pde(proc)%psrc_node(el, k) = pde(proc)%psrc_load(el)/nfree
      end do
    end do

    call write_log("total point-source load Q*C:", real1=sum(q*c))

  end subroutine read_locate

end module point_sources

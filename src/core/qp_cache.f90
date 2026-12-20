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

!> \file qp_cache.f90
!! \brief Cache of values evaluated in the Gauss quadrature points.
!!
!! The constitutive functions of the coupled models (e.g. REevap) evaluate the same quantities (the solution
!! values interpolated to the Gauss point, the retention curve, the relative humidity, ...) many times for each
!! Gauss point and each assembly. A cache keeps nq quantities for each Gauss point, element and time level
!! (quadpnt%column 1 or 2). The values of a Gauss point are valid while the solution vector (xvect_stamp) and the
!! simulation time (the Dirichlet boundary values depend on time) are unchanged.
!!
!! Usage, for the quantity iq of a cache with nq quantities:
!!   if (qp_cache_get(cache, nq, iq, quadpnt, val, cached)) RETURN
!!   val = ... evaluation ...
!!   if (cached) call qp_cache_put(cache, iq, quadpnt, val)
!! A vector quantity val(1:n) occupies the indices iq, ..., iq+n-1.
!<

module qp_cache
  use typy

  implicit none

  !> values of nq quantities in the Gauss points of all elements, both time levels; the Gauss point gp of the
  !! element el at the time level col has the slot gp + ngp*(el - 1) + ngp*nel*(col - 1)
  type, public :: qp_cache_str
    !> number of quantities
    integer(kind=ikind) :: nq = 0
    !> number of Gauss points per element
    integer(kind=ikind) :: ngp = 0
    !> number of elements
    integer(kind=ikind) :: nel = 0
    !> xvect_stamp of the stored values, index slot
    integer(kind=ikind), dimension(:), allocatable :: stamp
    !> simulation time of the stored values, index slot
    real(kind=rkind), dimension(:), allocatable :: time
    !> .true. if the quantity is stored, indices (quantity, slot)
    logical, dimension(:,:), allocatable :: have
    !> stored values, indices (quantity, slot)
    real(kind=rkind), dimension(:,:), allocatable :: val
  end type qp_cache_str

  !> looks up a cached value (scalar) or the cached values iq, iq+1, ... (vector)
  interface qp_cache_get
    module procedure qp_cache_get_s
    module procedure qp_cache_get_v
  end interface qp_cache_get

  !> stores a value (scalar) or the values iq, iq+1, ... (vector)
  interface qp_cache_put
    module procedure qp_cache_put_s
    module procedure qp_cache_put_v
  end interface qp_cache_put

  public :: qp_cache_on, qp_cache_get, qp_cache_put
  private :: qp_cache_get_s, qp_cache_get_v, qp_cache_put_s, qp_cache_put_v
  private :: qp_cache_alloc, qp_cache_slot

  contains


    !> .true. if the values in quadpnt can be cached (see qp_cache_slot)
    function qp_cache_on(cache, nq, quadpnt) result(on)
      use typy
      use global_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of quantities of the cache
      integer(kind=ikind), intent(in) :: nq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      logical :: on


      on = (qp_cache_slot(cache, nq, quadpnt) > 0)

    end function qp_cache_on


    !> slot of quadpnt in the cache, 0 if the values in quadpnt cannot be cached: only a Gauss point of an element,
    !! time level 1 or 2 at the global time, no domain decomposition (the subdomain solutions of the methods 1 and 2
    !! do not update xvect_stamp); the values of the slot are emptied if they were stored for another solution
    !! vector or time; allocates the cache on first use
    function qp_cache_slot(cache, nq, quadpnt) result(slot)
      use typy
      use global_objs
      use globals
      use pde_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of quantities of the cache
      integer(kind=ikind), intent(in) :: nq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      integer(kind=ikind) :: slot


      slot = 0

      if (quadpnt%type_pnt /= gqnd) RETURN

      if (quadpnt%column < 1 .or. quadpnt%column > 2) RETURN

      if (quadpnt%ddlocal) RETURN

      if (.not. quadpnt%globtime) RETURN

      if (drutes_config%it_method == 1 .or. drutes_config%it_method == 2) RETURN

      if (cache%nq == 0) then

        call qp_cache_alloc(cache, nq)

      end if

      if (quadpnt%order < 1 .or. quadpnt%order > cache%ngp) RETURN

      if (quadpnt%element < 1 .or. quadpnt%element > cache%nel) RETURN

      slot = quadpnt%order + cache%ngp*(quadpnt%element - 1) + cache%ngp*cache%nel*(quadpnt%column - 1)

      if (cache%stamp(slot) /= xvect_stamp .or. cache%time(slot) /= time) then

        cache%stamp(slot) = xvect_stamp

        cache%time(slot) = time

        cache%have(:, slot) = .false.

      end if

    end function qp_cache_slot


    !> allocates the cache for all elements and Gauss points, both time levels, marked as empty
    subroutine qp_cache_alloc(cache, nq)
      use typy
      use globals

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of quantities
      integer(kind=ikind), intent(in) :: nq


      cache%nq = nq

      cache%ngp = ubound(gauss_points%weight,1)

      cache%nel = elements%kolik

      allocate(cache%stamp(2*cache%ngp*cache%nel))

      allocate(cache%time(2*cache%ngp*cache%nel))

      allocate(cache%have(nq, 2*cache%ngp*cache%nel))

      allocate(cache%val(nq, 2*cache%ngp*cache%nel))

      cache%stamp = -1

      cache%have = .false.

    end subroutine qp_cache_alloc


    !> looks up the quantity iq in quadpnt, .true. if it is stored for the current solution vector and time
    function qp_cache_get_s(cache, nq, iq, quadpnt, val, cached) result(found)
      use typy
      use global_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of quantities of the cache (allocation on first use)
      integer(kind=ikind), intent(in) :: nq
      !> quantity index, 1 ... nq
      integer(kind=ikind), intent(in) :: iq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> cached value, set if found
      real(kind=rkind), intent(out) :: val
      !> .true. if quadpnt can be cached: the evaluated value is then stored by qp_cache_put
      logical, intent(out) :: cached
      !> return value
      logical :: found

      integer(kind=ikind) :: slot


      found = .false.

      slot = qp_cache_slot(cache, nq, quadpnt)

      cached = (slot > 0)

      if (.not. cached) RETURN

      found = cache%have(iq, slot)

      if (found) then

        val = cache%val(iq, slot)

      end if

    end function qp_cache_get_s


    !> looks up the vector quantity stored in iq, ..., iq+size(val)-1 in quadpnt, .true. if it is stored for the
    !! current solution vector and time
    function qp_cache_get_v(cache, nq, iq, quadpnt, val, cached) result(found)
      use typy
      use global_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of quantities of the cache (allocation on first use)
      integer(kind=ikind), intent(in) :: nq
      !> index of the first component, 1 ... nq
      integer(kind=ikind), intent(in) :: iq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> cached values, set if found
      real(kind=rkind), dimension(:), intent(out) :: val
      !> .true. if quadpnt can be cached: the evaluated values are then stored by qp_cache_put
      logical, intent(out) :: cached
      !> return value
      logical :: found

      integer(kind=ikind) :: slot, last


      found = .false.

      slot = qp_cache_slot(cache, nq, quadpnt)

      cached = (slot > 0)

      if (.not. cached) RETURN

      last = iq + ubound(val,1) - 1

      found = all(cache%have(iq:last, slot))

      if (found) then

        val = cache%val(iq:last, slot)

      end if

    end function qp_cache_get_v


    !> stores the quantity iq in quadpnt (a point that qp_cache_get reported as cached)
    subroutine qp_cache_put_s(cache, iq, quadpnt, val)
      use typy
      use global_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> quantity index, 1 ... cache%nq
      integer(kind=ikind), intent(in) :: iq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> value
      real(kind=rkind), intent(in) :: val

      integer(kind=ikind) :: slot


      slot = qp_cache_slot(cache, cache%nq, quadpnt)

      if (slot == 0) RETURN

      cache%val(iq, slot) = val

      cache%have(iq, slot) = .true.

    end subroutine qp_cache_put_s


    !> stores the vector quantity in iq, ..., iq+size(val)-1 in quadpnt (a point that qp_cache_get reported as
    !! cached)
    subroutine qp_cache_put_v(cache, iq, quadpnt, val)
      use typy
      use global_objs

      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> index of the first component, 1 ... cache%nq
      integer(kind=ikind), intent(in) :: iq
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> values
      real(kind=rkind), dimension(:), intent(in) :: val

      integer(kind=ikind) :: slot, last


      slot = qp_cache_slot(cache, cache%nq, quadpnt)

      if (slot == 0) RETURN

      last = iq + ubound(val,1) - 1

      cache%val(iq:last, slot) = val

      cache%have(iq:last, slot) = .true.

    end subroutine qp_cache_put_v


end module qp_cache

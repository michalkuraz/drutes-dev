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

!> \file stabilization.f90
!! \brief Residual-based stabilizations of convection-dominated scalar equations:
!! streamline upwind Petrov-Galerkin (SUPG) and residual-based shock capturing.
!! P1 simplicial elements in any dimension D. Models do not implement stabilizations,
!! they only switch them on through pde%stab and, if needed, adjust the pointwise
!! coefficients through the hook pde%stab_point. The element procedure supg_shock_element
!! matches the pde%stabilize_element interface and is called after the Galerkin element assembly.
!! It stabilizes the diagonal block of the process pde_loc%order, so it works for a single equation
!! as well as for one equation of a coupled (monolithic) system. A model with convection enables it
!! for its process by a single call of stab_config with its own configuration file.
!<
module stabilization

  use typy
  implicit none
  private
  public :: supg_shock_element, supg_tau, supg_terms, shock_diffusivity, shock_terms, stab_config

contains

  !> stabilization parameter tau from the time, streamline, diffusion and reaction scales,
  !! the element size is measured along the velocity, gradients are the P1 basis gradients (D+1 x D)
  pure function supg_tau(velocity, diffusion, gradients, dt, transient, rate) result(tau)

    real(kind=rkind), dimension(:), intent(in) :: velocity
    real(kind=rkind), dimension(:, :), intent(in) :: diffusion
    real(kind=rkind), dimension(:, :), intent(in) :: gradients
    real(kind=rkind), intent(in) :: dt
    real(kind=rkind), intent(in) :: rate
    logical, intent(in) :: transient
    real(kind=rkind) :: tau
    real(kind=rkind) :: speed
    real(kind=rkind) :: h
    real(kind=rkind), dimension(size(velocity)) :: d
    real(kind=rkind) :: parallel_diffusion
    real(kind=rkind), dimension(4) :: scales
    real(kind=rkind) :: maximum

    tau = 0
    speed = norm2(velocity)

    if (speed <= 0) then
      return
    end if

    d = velocity/speed
    maximum = sum(abs(matmul(gradients, d)))

    if (maximum <= 0) then
      return
    end if

    h = 2/maximum
    parallel_diffusion = max(0.0_rkind, dot_product(d, matmul(diffusion, d)))
    scales = [0.0_rkind, 2*speed/h, 4*parallel_diffusion/h**2, abs(rate)]

    if (transient) then
      if (dt <= 0) then
        return
      end if
      scales(1) = 2/dt
    end if

    maximum = maxval(scales)

    if (maximum > 0) then
      tau = (1/maximum)/norm2(scales/maximum)
    end if

  end function supg_tau


  !> SUPG element contributions at one integration point, returned with the NEGATIVE sign
  !! convention of the DRUtES element matrices.
  !! Strong residual: capacity*u_t + q.grad(u) - reaction*u - source; the optional divq and
  !! divtensor add div(q)*u - div(D).grad(u) (conservative form with a reconstructed velocity).
  !! The P1 Hessian is zero.
  pure subroutine supg_terms(q, capacity, tensor, gradients, basis, dt, transient, &
                             reaction, source, factor, mass, stiffness, rhs, divq, divtensor, steady_tau)

    real(kind=rkind), dimension(:), intent(in) :: q
    real(kind=rkind), intent(in) :: capacity
    real(kind=rkind), dimension(:, :), intent(in) :: tensor
    real(kind=rkind), dimension(:, :), intent(in) :: gradients
    real(kind=rkind), dimension(:), intent(in) :: basis
    real(kind=rkind), intent(in) :: dt, reaction, source, factor
    logical, intent(in) :: transient
    real(kind=rkind), dimension(:, :), intent(out) :: mass
    real(kind=rkind), dimension(:, :), intent(out) :: stiffness
    real(kind=rkind), dimension(:), intent(out) :: rhs
    real(kind=rkind), intent(in), optional :: divq
    real(kind=rkind), dimension(:), intent(in), optional :: divtensor
    !> tau from the spatial scales only (no time scale 2/dt), the temporal SUPG term stays
    logical, intent(in), optional :: steady_tau
    real(kind=rkind) :: tau
    logical :: tau_transient
    real(kind=rkind), dimension(size(basis)) :: test
    real(kind=rkind), dimension(size(basis)) :: convective_derivative
    real(kind=rkind) :: rate
    real(kind=rkind), dimension(size(q)) :: drift
    integer(kind=ikind) :: i, j

    mass = 0
    stiffness = 0
    rhs = 0

    if (capacity <= 0 .or. factor <= 0) then
      return
    end if

    rate = reaction
    drift = q

    if (present(divq)) then
      rate = rate - divq
    end if

    if (present(divtensor)) then
      drift = drift - divtensor
    end if

    tau_transient = transient

    if (present(steady_tau)) then

      if (steady_tau) then
        tau_transient = .false.
      end if

    end if

    tau = factor*supg_tau(q/capacity, tensor/capacity, gradients, dt, tau_transient, rate/capacity)
    test = tau*matmul(gradients, q/capacity)
    convective_derivative = matmul(gradients, drift)

    do i = 1, size(basis)
      do j = 1, size(basis)
        if (transient) then
          mass(i, j) = -test(i)*capacity*basis(j)
        end if
        stiffness(i, j) = -dt*test(i)*(convective_derivative(j) - rate*basis(j))
      end do
      rhs(i) = -dt*test(i)*source
    end do

  end subroutine supg_terms


  !> residual viscosity [length**2/time], capped by the first-order upwind diffusion;
  !! the element size is measured along grad(u); zero gradient or zero flow gives zero viscosity
  pure function shock_diffusivity(velocity, gradients, gradient, residual, factor) result(nu)

    real(kind=rkind), dimension(:), intent(in) :: velocity
    real(kind=rkind), dimension(:, :), intent(in) :: gradients
    real(kind=rkind), dimension(:), intent(in) :: gradient
    real(kind=rkind), intent(in) :: residual
    real(kind=rkind), intent(in) :: factor
    real(kind=rkind) :: nu, magnitude, speed, inverse_h, h

    nu = 0
    magnitude = norm2(gradient)
    speed = norm2(velocity)

    if (magnitude <= tiny(1.0_rkind) .or. speed <= 0 .or. factor <= 0) then
      return
    end if

    inverse_h = sum(abs(matmul(gradients, gradient/magnitude)))

    if (inverse_h <= 0) then
      return
    end if

    h = 2/inverse_h
    nu = 0.5_rkind*h*min(speed, factor*(abs(residual)/magnitude))

  end function shock_diffusivity


  !> shock-capturing stiffness at one integration point (NEGATIVE sign convention);
  !! the viscosity is lagged at the current Picard iterate, the new unknown is diffused;
  !! broken P1 residual with the same optional divergence terms as SUPG;
  !! no interelement jump residuals, no positivity limiter
  pure subroutine shock_terms(q, capacity, gradients, basis, current, previous, dt, transient, &
                              reaction, source, factor, stiffness, cap_old, divq, divtensor)

    real(kind=rkind), dimension(:), intent(in) :: q
    real(kind=rkind), intent(in) :: capacity
    real(kind=rkind), dimension(:, :), intent(in) :: gradients
    real(kind=rkind), dimension(:), intent(in) :: basis
    real(kind=rkind), dimension(:), intent(in) :: current
    real(kind=rkind), dimension(:), intent(in) :: previous
    real(kind=rkind), intent(in) :: dt, reaction, source, factor
    logical, intent(in) :: transient
    real(kind=rkind), dimension(:, :), intent(out) :: stiffness
    real(kind=rkind), intent(in), optional :: cap_old
    real(kind=rkind), intent(in), optional :: divq
    real(kind=rkind), dimension(:), intent(in), optional :: divtensor
    real(kind=rkind), dimension(size(q)) :: gradient
    real(kind=rkind) :: residual
    real(kind=rkind) :: nu
    real(kind=rkind) :: rate
    real(kind=rkind), dimension(size(q)) :: drift

    stiffness = 0

    if (capacity <= 0 .or. factor <= 0 .or. dt <= 0) then
      return
    end if

    gradient = matmul(transpose(gradients), current - current(1))
    rate = reaction
    drift = q

    if (present(divq)) then
      rate = rate - divq
    end if

    if (present(divtensor)) then
      drift = drift - divtensor
    end if

    residual = (dot_product(drift, gradient) - rate*dot_product(basis, current) - source)/capacity

    if (transient) then
      residual = residual + dot_product(basis, current - previous)/dt
    end if

    if (transient .and. present(cap_old)) then
      residual = residual + (1 - cap_old/capacity)*dot_product(basis, previous)/dt
    end if

    nu = shock_diffusivity(q/capacity, gradients, gradient, residual, factor)
    stiffness = -dt*capacity*nu*matmul(gradients, transpose(gradients))

  end subroutine shock_terms


  !> SUPG and shock capturing for a single scalar P1 equation, adds the contributions of element
  !! el_id to cap_mat, stiff_mat and bside; settings from pde_loc%stab, pointwise coefficients
  !! from the pde_fnc pointers, optionally adjusted by the model hook pde_loc%stab_point
  subroutine supg_shock_element(pde_loc, el_id, dt, quadpnt_in)

    use global_objs
    use globals
    use pde_objs

    class(pde_str), intent(in) :: pde_loc
    integer(kind=ikind), intent(in) :: el_id
    real(kind=rkind), intent(in) :: dt
    type(integpnt_str), intent(in), optional :: quadpnt_in
    type(integpnt_str) :: point, nodepoint
    integer(kind=ikind) :: l, j, D, n
    integer(kind=ikind) :: proc
    integer(kind=ikind) :: offset
    integer(kind=ikind) :: layer
    real(kind=rkind), dimension(3) :: q, divtensor
    real(kind=rkind), dimension(3) :: qcons
    real(kind=rkind), dimension(4) :: previous
    real(kind=rkind), dimension(3, 3) :: tensor
    real(kind=rkind) :: capacity, cap_old
    real(kind=rkind) :: reaction
    real(kind=rkind) :: source
    real(kind=rkind) :: weight
    real(kind=rkind) :: divq
    real(kind=rkind), dimension(4, 4) :: temporal
    real(kind=rkind), dimension(4, 4) :: spatial
    real(kind=rkind), dimension(4, 4) :: shock
    real(kind=rkind), dimension(4) :: forcing
    real(kind=rkind), dimension(4) :: current
    real(kind=rkind) :: supg_factor
    logical :: transient, has_old, use_shock

    use_shock = pde_loc%stab%shock .and. pde_loc%stab%shock_factor > 0

    if (.not. ((pde_loc%stab%supg .and. pde_loc%stab%supg_factor > 0) .or. use_shock)) then
      return
    end if

    D = drutes_config%dimen

    n = D + 1

    ! the diagonal block of this process in the local matrix of the (possibly coupled) system
    proc = pde_loc%order

    offset = (proc - 1)*n

    if (size(stiff_mat, 1) /= n*ubound(pde,1)) then
      error stop 'SUPG/shock capturing (femtools/stabilization.f90) requires P1 elements'
    end if

    previous(1:n) = elnode_prev(offset + 1:offset + n)

    if (.not. pde_loc%diffusion) then
      error stop 'SUPG/shock capturing requires the Galerkin diffusion assembly'
    end if

    if (pde_common%timeint_method < 0 .or. pde_common%timeint_method > 2) then
      error stop 'SUPG/shock capturing supports steady state or implicit Euler only'
    end if

    transient = pde_common%timeint_method /= 0

    if (dt <= 0) then
      error stop 'SUPG/shock capturing requires a positive time step'
    end if

    if (present(quadpnt_in)) then
      point = quadpnt_in
    end if

    point%element = el_id
    point%type_pnt = gqnd
    point%column = 2
    supg_factor = 0

    if (pde_loc%stab%supg) then
      supg_factor = pde_loc%stab%supg_factor
    end if

    if (use_shock) then
      nodepoint = point
      nodepoint%type_pnt = ndpt
      do j = 1, n
        nodepoint%order = elements%data(el_id, j)
        current(j) = pde_loc%getval(nodepoint)
      end do
    end if

    layer = elements%material(el_id)

    do l = 1, size(gauss_points%weight)

      point%order = l

      ! the velocity is the sum of the convective and the conservative (div(q u)) convection terms,
      ! the model uses one of them, the other one is dummy
      call pde_loc%pde_fnc(proc)%convection(pde_loc, layer, point, vector_out=q(1:D))

      call pde_loc%pde_fnc(proc)%cons_convect(pde_loc, layer, point, vector_out=qcons(1:D))

      q(1:D) = q(1:D) + qcons(1:D)

      if (norm2(q(1:D)) <= 0) then
        cycle
      end if

      capacity = pde_loc%pde_fnc(proc)%elasticity(pde_loc, layer, point)
      call pde_loc%pde_fnc(proc)%dispersion(pde_loc, layer, point, tensor=tensor(1:D, 1:D))
      reaction = pde_loc%pde_fnc(proc)%reaction(pde_loc, layer, point)
      source = pde_loc%pde_fnc(proc)%zerord(pde_loc, layer, point)
      ! point sources: uniform density over the element (femtools/point_sources.f90)
      if (allocated(pde_loc%psrc_load)) source = source + pde_loc%psrc_load(el_id)/elements%areas(el_id)
      divq = 0
      divtensor = 0
      has_old = .false.
      cap_old = capacity

      if (associated(pde_loc%stab_point)) then
        call pde_loc%stab_point(el_id, l, point, q(1:D), capacity, source, divq, divtensor(1:D), cap_old, has_old)
      end if

      call supg_terms(q(1:D), capacity, tensor(1:D, 1:D), elements%ders(el_id, :, 1:D), base_fnc(:, l), &
                      dt, transient, reaction, source, supg_factor, temporal(1:n, 1:n), spatial(1:n, 1:n), &
                      forcing(1:n), divq, divtensor(1:D), pde_loc%stab%steady_tau)

      if (use_shock) then
        if (has_old) then
          call shock_terms(q(1:D), capacity, elements%ders(el_id, :, 1:D), base_fnc(:, l), current(1:n), &
                           previous(1:n), dt, transient, reaction, source, pde_loc%stab%shock_factor, &
                           shock(1:n, 1:n), cap_old, divq, divtensor(1:D))
        else
          call shock_terms(q(1:D), capacity, elements%ders(el_id, :, 1:D), base_fnc(:, l), current(1:n), &
                           previous(1:n), dt, transient, reaction, source, pde_loc%stab%shock_factor, &
                           shock(1:n, 1:n))
        end if
        spatial(1:n, 1:n) = spatial(1:n, 1:n) + shock(1:n, 1:n)
      end if

      weight = gauss_points%weight(l)*elements%areas(el_id)/gauss_points%area
      cap_mat(offset + 1:offset + n, offset + 1:offset + n) = cap_mat(offset + 1:offset + n, offset + 1:offset + n) &
                                                              + weight*temporal(1:n, 1:n)

      stiff_mat(offset + 1:offset + n, offset + 1:offset + n) = stiff_mat(offset + 1:offset + n, offset + 1:offset + n) &
                                                                + weight*spatial(1:n, 1:n)

      bside(offset + 1:offset + n) = bside(offset + 1:offset + n) + weight*forcing(1:n)

      if (transient) then

        if (has_old) then

          bside(offset + 1:offset + n) = bside(offset + 1:offset + n) &
                                         + weight*matmul(temporal(1:n, 1:n), previous(1:n))*cap_old/capacity

        else

          bside(offset + 1:offset + n) = bside(offset + 1:offset + n) + weight*matmul(temporal(1:n, 1:n), previous(1:n))

        end if

      end if

    end do

  end subroutine supg_shock_element


  !> reads the stabilization settings of one process from an optional configuration file and,
  !! if any stabilization is switched on, hooks supg_shock_element into the element assembly;
  !! a model with convection calls it once, e.g. call stab_config(pde(adepos), "drutes.conf/ADE/stabilization.conf"),
  !! a missing file keeps the plain Galerkin method; file format (comments start with #):
  !! SUPG [y/n], SUPG factor, shock capturing [y/n], shock capturing factor,
  !! optionally SUPG tau from the spatial scales only [y/n] (default n: tau includes the time scale 2/dt)
  subroutine stab_config(pde_loc, filename)

    use pde_objs
    use readtools
    use core_tools

    !> pde object of the process to be stabilized
    class(pde_str), intent(in out) :: pde_loc
    !> configuration file of the stabilization
    character(len=*), intent(in) :: filename

    integer :: unit
    integer :: ierr
    logical :: exists

    inquire(file=filename, exist=exists)

    if (.not. exists) then
      return
    end if

    open(newunit=unit, file=filename, action="read", status="old", iostat=ierr)

    if (ierr /= 0) then
      print *, "ERROR: unable to open ", trim(filename)
      ERROR STOP
    end if

    call fileread(pde_loc%stab%supg, unit, errmsg="SUPG: y or n")

    call fileread(pde_loc%stab%supg_factor, unit, ranges=(/0.0_rkind, huge(0.0_rkind)/), &
                  errmsg="SUPG factor: a nonnegative real number")

    call fileread(pde_loc%stab%shock, unit, errmsg="shock capturing: y or n")

    call fileread(pde_loc%stab%shock_factor, unit, ranges=(/0.0_rkind, huge(0.0_rkind)/), &
                  errmsg="shock capturing factor: a nonnegative real number")

    call fileread(pde_loc%stab%steady_tau, unit, defaultval=.false.)

    close(unit)

    if (pde_loc%stab%supg .or. pde_loc%stab%shock) then

      pde_loc%stabilize_element => supg_shock_element

      call write_log("stabilization of the process", int1=int(pde_loc%order, ikind))

    end if

  end subroutine stab_config

end module stabilization

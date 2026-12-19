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

!> \file ADE_coupling.f90
!! \brief Coupling of the solute transport with the water flow: density dependent flow (Boussinesq approximation).
!!
!! The density of the solution is \f$ \rho = \rho_0 (1 + \eta c) \f$. With the equivalent freshwater total head H
!! (the variable of the Richards equation) the Darcy flux is \f[ \vec{q} = - \mathbf{K} (\nabla H + \eta c \vec{e}_z) \f],
!! the buoyancy term \f$ - \eta c \mathbf{K} \vec{e}_z \f$ enters the Richards equation in the divergence (conservative)
!! form, see evap_RE_constitutive::REbuoyancy, and the solute is transported with the total flux.
!<

module ADE_coupling
  use typy

  public :: ADE_RE_densflux, re_saline_bc, ADE_cons_cap_ch, ADE_cons_zerord

  contains


    !> Darcy flux of the Richards equation (REstdH) with the buoyancy of the saline water,
    !! \f[ \vec{q} = - \mathbf{K} \nabla H - \eta c \mathbf{K} \vec{e}_z \f], replaces the flux of process 1 for the
    !! density dependent flow
    subroutine ADE_RE_densflux(pde_loc, layer, quadpnt, x, grad, flux, flux_length)
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_total
      use ADE_solprops
      use evap_RE_constitutive

      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> value of the solution (not used)
      real(kind=rkind), intent(in), dimension(:), optional :: x
      !> gradient (not used)
      real(kind=rkind), dimension(:), intent(in), optional :: grad
      !> flux [L.T^-1]
      real(kind=rkind), dimension(:), intent(out), optional :: flux
      !> length of the flux
      real(kind=rkind), intent(out), optional :: flux_length

      real(kind=rkind), dimension(3) :: q, w
      integer(kind=ikind) :: D


      D = drutes_config%dimen

      if (.not. present(quadpnt)) then

        print *, "runtime error ADE_coupling::ADE_RE_densflux, the integration point is required"

        ERROR STOP

      end if

      call darcy4totH(pde(1), layer, quadpnt, flux=q(1:D))

      call REbuoyancy(pde(1), layer, quadpnt, vector_out=w(1:D))

      q(1:D) = q(1:D) + sp_conc(quadpnt)*w(1:D)

      if (present(flux)) then

        flux(1:D) = q(1:D)

      end if

      if (present(flux_length)) then

        flux_length = norm2(q(1:D))

      end if

    end subroutine ADE_RE_densflux


    !> Dirichlet boundary condition of the Richards equation: hydrostatic saline water with the free surface at
    !! z_sea (value of the boundary condition), \f[ H = z_{sea} + \eta c_{sea} (z_{sea} - z) \f],
    !! the pressure \f$ \rho_0 (1 + \eta c_{sea}) g (z_{sea} - z) \f$ in the equivalent freshwater head
    subroutine re_saline_bc(pde_loc, el_id, node_order, value, code, array, bcpts)
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_total
      use ADE_solprops

      class(pde_str), intent(in) :: pde_loc
      !> element id
      integer(kind=ikind), intent(in)  :: el_id
      !> local node order
      integer(kind=ikind), intent(in)  :: node_order
      !> equivalent freshwater total head [L]
      real(kind=rkind), intent(out), optional   :: value
      !> boundary type returned: 1 (Dirichlet)
      integer(kind=ikind), intent(out), optional :: code
      !> not used
      real(kind=rkind), dimension(:), intent(out), optional :: array
      !> not used
      type(bcpts_str), intent(in), optional :: bcpts

      integer(kind=ikind) :: edge_id, j
      real(kind=rkind) :: zsea, z


      if (present(value)) then

        edge_id = nodes%edge(elements%data(el_id, node_order))

        if (pde_loc%bc(edge_id)%file) then

          j = bc_series_record(pde_loc%bc(edge_id), time)

          zsea = pde_loc%bc(edge_id)%series(j,2)

        else

          zsea = pde_loc%bc(edge_id)%value

        end if

        z = retot_elevation(el_id, node_order)

        value = zsea + dens_eta*dens_csea*(zsea - z)

      end if

      if (present(code)) then

        code = 1

      end if

    end subroutine re_saline_bc



    !> conservative form of the transport equation coupled with REevap, solute row, water column: the change of
    !! the water content in the solute mass, \f[ c \frac{\partial \theta}{\partial t} \approx c^k C(h^k) \frac{\partial h}{\partial t} \f],
    !! implicit in h; the difference to the exact change of the water content is ADE_cons_zerord (as the mixed form
    !! of the Richards equation, Celia et al. 1990), so that the converged time term is (theta c - theta^n c^n)/dt
    function ADE_cons_cap_ch(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use re_constitutive
      use ADE_solprops

      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> c^k C(h^k)
      real(kind=rkind) :: val

      type(integpnt_str) :: quadpnt_loc


      quadpnt_loc = quadpnt

      quadpnt_loc%column = 2

      val = pde(solute_ord)%getval(quadpnt_loc)*vangen_elast(pde(1), layer, quadpnt_loc)

    end function ADE_cons_cap_ch


    !> zero order term of the conservative form (see ADE_cons_cap_ch) added to ADE_zerorder,
    !! \f[ - c^k \frac{(\theta^k - \theta^n) - C(h^k) (h^k - h^n)}{\Delta t} \f]
    function ADE_cons_zerord(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_constitutive
      use ADE_fnc
      use ADE_solprops

      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> zero order source
      real(kind=rkind) :: val

      type(integpnt_str) :: qnew, qold
      real(kind=rkind) :: thnew, thold, hnew, hold, cnew


      val = ADE_zerorder(pde_loc, layer, quadpnt)

      qnew = quadpnt

      qnew%column = 2

      qold = quadpnt

      qold%column = 1

      thnew = vangen(pde(1), layer, qnew)

      thold = vangen(pde(1), layer, qold)

      hnew = pde(1)%getval(qnew)

      hold = pde(1)%getval(qold)

      cnew = pde(solute_ord)%getval(qnew)

      val = val - cnew*((thnew - thold) - vangen_elast(pde(1), layer, qnew)*(hnew - hold))/time_step

    end function ADE_cons_zerord


end module ADE_coupling

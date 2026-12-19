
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

!> \file Re_dual_coupling.f90
!! \brief This module contains variants of coupling terms of the dual permeability model.
!<



!> Matrix-fracture exchange of the dual permeability model (Gerke and van Genuchten, 1993):
!! Gamma_w = alpha_w (h_f - h_m) = alpha_w (H_f - H_m), alpha_w = beta/a^2 gamma_w K_a.
!! The matrix equation gets +Gamma_w (reaction -alpha_w for H_m, +alpha_w for H_f), the fracture equation -Gamma_w;
!! alpha_w is the same function of (h_m, h_f) in both equations, so the exchange is mass conservative.
!! K_a (conductivities without the domain weights):
!! Case(1) arithmetic mean \f$K_a=K_{as}\frac{K_{ra}(h_m)+K_{ra}(h_f)}{2}\f$ (interface parameters alpha, n, Kas). <br>
!! Case(2) geometric mean \f$K_a=K_{as}\sqrt{K_{ra}(h_m) K_{ra}(h_f)}\f$. <br>
!! Case(3) constant \f$K_a=K_{as}\f$.<br>
!! Case(4) \f$K_a=\min(K_m(h_m),K_f(h_f),K_m(h_f),K_f(h_m))\f$. <br>
!! Case(5) \f$K_a=\min(K_m(h_a),K_f(h_a))\f$, \f$h_a = w_m h_m + w_f h_f\f$. <br>
!! K_m, K_f use the first (local) saturated conductivity of the domain, Ks_local(1).
!<
module dual_coup

  use typy
  use global_objs
  use dual_globals
  use dual_por

  public :: dual_coupling, dual_coupling_neg
  public :: dual_exchange_coef

  private :: dual_kr_exchange, dual_heads

  contains


    !> relative conductivity of the matrix-fracture interface (coupling models 1 and 2)
    function dual_kr_exchange(layer, h) result(Kr)
      use typy
      use globals
      use dual_globals

      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: Kr


      if (drutes_config%fnc_method == 1 .and. allocated(couptab)) then

        if (dual_tab_value(couptab, layer, h, Kr)) RETURN

      end if

      Kr = vg_kr(vgexchange(layer)%alpha, vgexchange(layer)%n, vgexchange(layer)%m, h)

    end function dual_kr_exchange


    !> exchange coefficient alpha_w = beta/a^2 gamma_w K_a(h_m, h_f) [T^{-1}]
    function dual_exchange_coef(layer, hm, hf) result(alpha_w)
      use typy
      use dual_globals

      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head of the matrix [L]
      real(kind=rkind), intent(in) :: hm
      !> pressure head of the fracture [L]
      real(kind=rkind), intent(in) :: hf

      real(kind=rkind) :: alpha_w

      real(kind=rkind) :: Ka, Ksm, Ksf, ha


      Ksm = vgmatrix(layer)%Ks_local(1)

      Ksf = vgfracture(layer)%Ks_local(1)

      select case(coup_model)

        case(1)

          Ka = 0.5_rkind*(dual_kr_exchange(layer, hf) + dual_kr_exchange(layer, hm))*vgexchange(layer)%Ks_local(1)

        case(2)

          Ka = sqrt(dual_kr_exchange(layer, hf)*dual_kr_exchange(layer, hm))*vgexchange(layer)%Ks_local(1)

        case(3)

          Ka = vgexchange(layer)%Ks_local(1)

        case(4)

          Ka = min(Ksm*dual_kr_dom("m", layer, hm), Ksf*dual_kr_dom("f", layer, hf), &
                   Ksm*dual_kr_dom("m", layer, hf), Ksf*dual_kr_dom("f", layer, hm))

        case(5)

          ha = exchange(layer)%weightm*hm + exchange(layer)%weightf*hf

          Ka = min(Ksm*dual_kr_dom("m", layer, ha), Ksf*dual_kr_dom("f", layer, ha))

        case default

          print *, "ERROR! You have specified an unsupported coupling term model in dual.conf file"
          print *, "the incorrect value specified is:", coup_model
          ERROR stop

      end select

      alpha_w = exchange(layer)%beta/exchange(layer)%a**2*exchange(layer)%gam_par*Ka

    end function dual_exchange_coef


    !> pressure heads of the matrix and the fracture at the integration point, or x = (h_m, h_f)
    subroutine dual_heads(quadpnt, x, hm, hf)
      use typy
      use pde_objs

      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure heads (h_m, h_f) given directly
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> pressure head of the matrix
      real(kind=rkind), intent(out) :: hm
      !> pressure head of the fracture
      real(kind=rkind), intent(out) :: hf

      type(integpnt_str) :: quadpnt_loc


      if (present(quadpnt)) then

        quadpnt_loc = quadpnt

        quadpnt_loc%preproc = .true.

        hm = pde(1)%getval(quadpnt_loc)

        hf = pde(2)%getval(quadpnt_loc)

      else if (present(x)) then

        if (ubound(x,1) /= 2) then

          print *, "ERROR: exchange term requires two variables h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from RE_dual::dual_heads"
          ERROR STOP

        end if

        hm = x(1)

        hf = x(2)

      else

        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from RE_dual::dual_heads"
        ERROR STOP

      end if

    end subroutine dual_heads


    !> +alpha_w: reaction coefficient of the other domain's head (H_f in the matrix equation, H_m in the fracture equation)
    function dual_coupling(pde_loc, layer, quadpnt, x) result(ex_term)
      use typy
      use global_objs
      use pde_objs
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure heads (h_m, h_f)
      real(kind=rkind), dimension(:), intent(in), optional    :: x

      real(kind=rkind) :: ex_term

      real(kind=rkind) :: hm, hf


      call dual_heads(quadpnt, x, hm, hf)

      ex_term = dual_exchange_coef(layer, hm, hf)

    end function dual_coupling


    !> -alpha_w: reaction coefficient of the equation's own head
    function dual_coupling_neg(pde_loc, layer, quadpnt, x) result(ex_term)
      use typy
      use global_objs
      use pde_objs
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure heads (h_m, h_f)
      real(kind=rkind), dimension(:), intent(in), optional    :: x

      real(kind=rkind) :: ex_term


      ex_term = -dual_coupling(pde_loc, layer, quadpnt, x)

    end function dual_coupling_neg


end module dual_coup

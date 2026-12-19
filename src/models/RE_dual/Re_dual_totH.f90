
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

!> \file Re_dual_totH.f90
!! \brief This module contains governing functions of the dual permeability model and main functions and subroutines.
!<

!> Dual permeability model (Gerke and van Genuchten, 1993) in the total hydraulic head form. Both equations
!! (pde(1) matrix, pde(2) fracture) have the total hydraulic head H = h + z as the primary solution:
!!
!!   w_m C_m(h_m) dH_m/dt = div(w_m K_m(h_m) grad H_m) + alpha_w (H_f - H_m)
!!
!!   w_f C_f(h_f) dH_f/dt = div(w_f K_f(h_f) grad H_f) - alpha_w (H_f - H_m)
!!
!! with the domain weights w_f, w_m = 1 - w_f and the exchange coefficient alpha_w = beta/a^2 gamma_w K_a
!! (module dual_coup), the same in both equations, so the exchange is mass conservative.
!! The constitutive functions of a domain are the van Genuchten - Mualem functions without the weight,
!! evaluated directly (fnc_method = 0) or from tables (fnc_method = 1, module dual_tab); the coefficients
!! of the equations multiply them by the domain weight. The mass output (theta_m, theta_f) is the water
!! content of the domain without the weight, the bulk water content is w_m theta_m + w_f theta_f.
!! In 1D the column is vertical (the angle in dual.conf is not used in 1D).
!<
module dual_por

  use typy
  use global_objs
  use dual_globals


  public :: dual_mualem, dual_ret_cap
  public :: vangen_d
  public :: dual_inicond
  public :: darcy_law_d
  public :: getval_retot_dual
  public :: dual_weight
  public :: vg_kr, vg_theta, vg_cap
  public :: dual_kr_dom, dual_theta_dom, dual_cap_dom
  public :: dual_storage_dom, dual_zerord_mixed
  public :: dual_tab_value

  private :: get_h

  contains

    !> specific function for Richards equation in H-form (total hydraulic head form), replaces pde_objs::getvalp1 in order to distinguish between H and h
    !> pointers point to this with pde_loc%getval
    function getval_retot_dual(pde_loc, quadpnt) result(val)
      use typy
      use pde_objs
      use geom_tools
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> integration point, with preproc = .true. the pressure head h = H - z is returned, else H
      type(integpnt_str), intent(in) :: quadpnt

      real(kind=rkind) :: val

      real(kind=rkind), dimension(3) :: xyz
      integer(kind=ikind) :: D


      if (quadpnt%preproc) then

        D = drutes_config%dimen

        call getcoor(quadpnt, xyz(1:D))

        val = getvalp1(pde_loc, quadpnt) - xyz(D)

      else

        val = getvalp1(pde_loc, quadpnt)

      end if

    end function getval_retot_dual


    !> assigns initial condition (total hydraulic head) to the matrix or the fracture equation
    subroutine dual_inicond(pde_loc)
      use typy
      use globals
      use global_objs
      use pde_objs
      use dual_globals
      use debug_tools
      use geom_tools

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in out) :: pde_loc

      integer(kind=ikind) :: i, j, k, l, m, layer, D
      real(kind=rkind) :: value
      character(len=5) :: icondtype
      real(kind=rkind) :: initcond


      D = drutes_config%dimen

      select case (pde_loc%mfswitch)

        case("m")

          icondtype = vgmatrix(1_ikind)%icondtype

          if (icondtype == "input") then

            call map1d2dJ(pde_loc,"drutes.conf/REdual/hinim.in", correct_h = .true.)

          end if

        case("f")

          icondtype = vgfracture(1_ikind)%icondtype

          if (icondtype == "input") then

            call map1d2dJ(pde_loc,"drutes.conf/REdual/hinif.in", correct_h = .true.)

          end if

        case default

          print *, "ERROR! Something is wrong"
          print *, "the error is in dual_por::dual_inicond"
          ERROR stop

      end select

      do i=1, elements%kolik

        layer = elements%material(i)

        select case (pde_loc%mfswitch)

          case("m")

            icondtype = vgmatrix(layer)%icondtype

            initcond = vgmatrix(layer)%initcond

          case("f")

            icondtype = vgfracture(layer)%icondtype

            initcond = vgfracture(layer)%initcond

        end select

        do j=1, ubound(elements%data,2)

          k = elements%data(i,j)

          l = nodes%edge(k)

          m = pde_loc%permut(k)

          if (m == 0) then

            call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)

            pde_loc%solution(k) =  value

          else

            select case (icondtype)

              case("H_tot")

                ! total hydraulic head in the coordinates of the mesh, as getval_retot_dual and the Dirichlet
                ! boundary conditions use them
                pde_loc%solution(k) = initcond

              case("hpres")

                pde_loc%solution(k) = initcond + nodes%data(k,D)

            end select

          end if

        end do

      end do

    end subroutine dual_inicond


    !> weight of the domain (matrix "m", fracture "f") in the material layer
    function dual_weight(dom, layer) result(w)
      use typy
      use dual_globals

      !> domain: "m" matrix, "f" fracture
      character(len=1), intent(in) :: dom
      !> material ID
      integer(kind=ikind), intent(in) :: layer

      real(kind=rkind) :: w


      select case (dom)

        case("m")

          w = exchange(layer)%weightm

        case("f")

          w = exchange(layer)%weightf

        case default

          print *, "ERROR! unknown domain of the dual permeability model:", dom
          print *, "exited from dual_por::dual_weight"
          ERROR stop

      end select

    end function dual_weight


    !> relative hydraulic conductivity of the van Genuchten - Mualem model
    function vg_kr(alpha, n, m, h) result(Kr)
      use typy

      !> van Genuchten alpha [L^{-1}]
      real(kind=rkind), intent(in) :: alpha
      !> van Genuchten n
      real(kind=rkind), intent(in) :: n
      !> van Genuchten m
      real(kind=rkind), intent(in) :: m
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: Kr

      real(kind=rkind) :: ah


      if (h < 0.0_rkind) then

        ah = alpha*abs(h)

        Kr = (1.0_rkind - ah**(n*m)*(1.0_rkind + ah**n)**(-m))**2/(1.0_rkind + ah**n)**(m/2.0_rkind)

      else

        Kr = 1.0_rkind

      end if

    end function vg_kr


    !> water content of the van Genuchten model
    function vg_theta(alpha, n, m, ths, thr, h) result(theta)
      use typy

      !> van Genuchten alpha [L^{-1}]
      real(kind=rkind), intent(in) :: alpha
      !> van Genuchten n
      real(kind=rkind), intent(in) :: n
      !> van Genuchten m
      real(kind=rkind), intent(in) :: m
      !> saturated water content
      real(kind=rkind), intent(in) :: ths
      !> residual water content
      real(kind=rkind), intent(in) :: thr
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: theta


      if (h < 0.0_rkind) then

        theta = thr + (ths - thr)/(1.0_rkind + (alpha*abs(h))**n)**m

      else

        theta = ths

      end if

    end function vg_theta


    !> capacity dtheta/dh + theta/ths*Ss of the van Genuchten model (as RE: Ss for h >= 0)
    function vg_cap(alpha, n, m, ths, thr, Ss, h) result(E)
      use typy

      !> van Genuchten alpha [L^{-1}]
      real(kind=rkind), intent(in) :: alpha
      !> van Genuchten n
      real(kind=rkind), intent(in) :: n
      !> van Genuchten m
      real(kind=rkind), intent(in) :: m
      !> saturated water content
      real(kind=rkind), intent(in) :: ths
      !> residual water content
      real(kind=rkind), intent(in) :: thr
      !> specific storage [L^{-1}]
      real(kind=rkind), intent(in) :: Ss
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: E

      real(kind=rkind) :: ah


      if (h < 0.0_rkind) then

        ah = alpha*abs(h)

        E = (ths - thr)*alpha*m*n*ah**(n - 1.0_rkind)*(1.0_rkind + ah**n)**(-m - 1.0_rkind)

        E = E + vg_theta(alpha, n, m, ths, thr, h)/ths*Ss

      else

        E = Ss

      end if

    end function vg_cap


    !> linear interpolation in a table of dual_globals (column j holds the value for h = -(j-1)*dual_tab_dx),
    !! returns .false. if h is outside the table (h > 0 or below the last interval)
    function dual_tab_value(tab, layer, h, val) result(inrange)
      use typy
      use dual_globals

      !> table, rows are the material layers
      real(kind=rkind), dimension(:,:), intent(in) :: tab
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h
      !> interpolated value (defined if the result is .true.)
      real(kind=rkind), intent(out) :: val

      logical :: inrange

      integer(kind=ikind) :: pos
      real(kind=rkind) :: dist


      inrange = .false.

      if (h > 0.0_rkind) then

        RETURN

      end if

      if (-h >= (ubound(tab,2) - 1)*dual_tab_dx) then

        RETURN

      end if

      pos = int(-h/dual_tab_dx, ikind) + 1

      if (pos > ubound(tab,2) - 1) then

        RETURN

      end if

      dist = -h - (pos - 1)*dual_tab_dx

      val = tab(layer,pos) + (tab(layer,pos+1) - tab(layer,pos))/dual_tab_dx*dist

      inrange = .true.

    end function dual_tab_value


    !> relative hydraulic conductivity of the domain (matrix "m", fracture "f") without the domain weight
    function dual_kr_dom(dom, layer, h) result(Kr)
      use typy
      use globals
      use dual_globals

      !> domain: "m" matrix, "f" fracture
      character(len=1), intent(in) :: dom
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: Kr


      if (drutes_config%fnc_method == 1) then

        select case (dom)

          case("m")

            if (dual_tab_value(Ktab_dm, layer, h, Kr)) RETURN

          case("f")

            if (dual_tab_value(Ktab_df, layer, h, Kr)) RETURN

        end select

      end if

      select case (dom)

        case("m")

          Kr = vg_kr(vgmatrix(layer)%alpha, vgmatrix(layer)%n, vgmatrix(layer)%m, h)

        case("f")

          Kr = vg_kr(vgfracture(layer)%alpha, vgfracture(layer)%n, vgfracture(layer)%m, h)

        case default

          print *, "ERROR! unknown domain of the dual permeability model:", dom
          print *, "exited from dual_por::dual_kr_dom"
          ERROR stop

      end select

    end function dual_kr_dom


    !> water content of the domain (matrix "m", fracture "f") without the domain weight
    function dual_theta_dom(dom, layer, h) result(theta)
      use typy
      use globals
      use dual_globals

      !> domain: "m" matrix, "f" fracture
      character(len=1), intent(in) :: dom
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: theta


      if (drutes_config%fnc_method == 1) then

        select case (dom)

          case("m")

            if (dual_tab_value(watcontab_dm, layer, h, theta)) RETURN

          case("f")

            if (dual_tab_value(watcontab_df, layer, h, theta)) RETURN

        end select

      end if

      select case (dom)

        case("m")

          theta = vg_theta(vgmatrix(layer)%alpha, vgmatrix(layer)%n, vgmatrix(layer)%m, &
                           vgmatrix(layer)%Ths, vgmatrix(layer)%Thr, h)

        case("f")

          theta = vg_theta(vgfracture(layer)%alpha, vgfracture(layer)%n, vgfracture(layer)%m, &
                           vgfracture(layer)%Ths, vgfracture(layer)%Thr, h)

        case default

          print *, "ERROR! unknown domain of the dual permeability model:", dom
          print *, "exited from dual_por::dual_theta_dom"
          ERROR stop

      end select

    end function dual_theta_dom


    !> capacity of the domain (matrix "m", fracture "f") without the domain weight
    function dual_cap_dom(dom, layer, h) result(E)
      use typy
      use globals
      use dual_globals

      !> domain: "m" matrix, "f" fracture
      character(len=1), intent(in) :: dom
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: E


      if (drutes_config%fnc_method == 1) then

        select case (dom)

          case("m")

            if (dual_tab_value(warecatab_dm, layer, h, E)) RETURN

          case("f")

            if (dual_tab_value(warecatab_df, layer, h, E)) RETURN

        end select

      end if

      select case (dom)

        case("m")

          E = vg_cap(vgmatrix(layer)%alpha, vgmatrix(layer)%n, vgmatrix(layer)%m, &
                     vgmatrix(layer)%Ths, vgmatrix(layer)%Thr, vgmatrix(layer)%Ss, h)

        case("f")

          E = vg_cap(vgfracture(layer)%alpha, vgfracture(layer)%n, vgfracture(layer)%m, &
                     vgfracture(layer)%Ths, vgfracture(layer)%Thr, vgfracture(layer)%Ss, h)

        case default

          print *, "ERROR! unknown domain of the dual permeability model:", dom
          print *, "exited from dual_por::dual_cap_dom"
          ERROR stop

      end select

    end function dual_cap_dom


    !> pressure head of the equation pde_loc at the integration point, or x(1)
    function get_h(pde_loc, quadpnt, x, caller) result(h)
      use typy
      use pde_objs

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure head given directly
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> name of the calling function for the error message
      character(len=*), intent(in) :: caller

      real(kind=rkind) :: h

      type(integpnt_str) :: quadpnt_loc


      if (present(quadpnt) .and. present(x)) then

        print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
        print *, "exited from RE_dual::", caller
        ERROR stop

      else if (.not. present(quadpnt) .and. .not. present(x)) then

        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from RE_dual::", caller
        ERROR stop

      end if

      if (present(quadpnt)) then

        quadpnt_loc = quadpnt

        quadpnt_loc%preproc = .true.

        h = pde_loc%getval(quadpnt_loc)

      else

        if (ubound(x,1) /= 1) then

          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from RE_dual::", caller
          ERROR STOP

        end if

        h = x(1)

      end if

    end function get_h


    !> weighted unsaturated hydraulic conductivity w K_s K_r(h) of the domain (van Genuchten - Mualem)
    subroutine dual_mualem(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use pde_objs
      use globals
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure head
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> return tensor w K_s K_r
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value w K_r
      real(kind=rkind), intent(out), optional                 :: scalar

      real(kind=rkind) :: h, Kr, weight
      integer(kind=ikind) :: D


      h = get_h(pde_loc, quadpnt, x, "dual_mualem")

      Kr = dual_kr_dom(pde_loc%mfswitch, layer, h)

      weight = dual_weight(pde_loc%mfswitch, layer)

      if (present(tensor)) then

        D = drutes_config%dimen

        select case (pde_loc%mfswitch)

          case("m")

            tensor(1:D,1:D) = vgmatrix(layer)%Ks(1:D,1:D)*Kr*weight

          case("f")

            tensor(1:D,1:D) = vgfracture(layer)%Ks(1:D,1:D)*Kr*weight

        end select

      end if

      if (present(scalar)) then

        scalar = Kr*weight

      end if

    end subroutine dual_mualem


    !> weighted capacity w (dtheta/dh + theta/ths Ss) of the domain
    function dual_ret_cap(pde_loc, layer, quadpnt, x) result(E)
      use typy
      use pde_objs
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure head
      real(kind=rkind), intent(in), dimension(:),  optional :: x

      real(kind=rkind) :: E

      real(kind=rkind) :: h


      h = get_h(pde_loc, quadpnt, x, "dual_ret_cap")

      E = dual_cap_dom(pde_loc%mfswitch, layer, h)*dual_weight(pde_loc%mfswitch, layer)

    end function dual_ret_cap


    !> water content of the domain (without the domain weight, see the module description)
    function vangen_d(pde_loc, layer, quadpnt, x) result(theta)
      use typy
      use dual_globals
      use pde_objs

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure head
      real(kind=rkind), intent(in), dimension(:), optional :: x

      !> resulting water content
      real(kind=rkind) :: theta

      real(kind=rkind) :: h


      h = get_h(pde_loc, quadpnt, x, "vangen_d")

      theta = dual_theta_dom(pde_loc%mfswitch, layer, h)

    end function vangen_d


    !> Darcy flux -w K grad H of the domain (the domain's part of the bulk flux)
    subroutine darcy_law_d(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in)                          :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> pressure head (with grad instead of quadpnt)
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> gradient of the total hydraulic head (with x instead of quadpnt)
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      !> flux vector
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      !> magnitude of the flux (in 1D the signed value)
      real(kind=rkind), intent(out), optional                  :: flux_length

      real(kind=rkind), dimension(3,3)  :: K
      integer(kind=ikind)               :: D
      real(kind=rkind), dimension(:), allocatable, save :: gradH
      real(kind=rkind), dimension(3)    :: vct
      real(kind=rkind) :: h
      type(integpnt_str) :: quadpnt_loc


      D = drutes_config%dimen
      
      if (.not. allocated(gradH)) then
      
        allocate(gradH(1:D))
        
      end if

      if (present(quadpnt) .and. (present(grad) .or. present(x))) then

        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        print *, "exited from Re_dual_totH::darcy_law"
        ERROR stop

      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then

        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from Re_dual_totH::darcy_law"
        ERROR stop

      end if

      if (present(quadpnt)) then

        quadpnt_loc = quadpnt

        quadpnt_loc%preproc = .true.

        h = pde_loc%getval(quadpnt_loc)

        call pde_loc%getgrad(quadpnt, gradH)

      else

        if (ubound(x,1) /= 1) then

          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from Re_dual_totH::darcy_law"
          ERROR STOP

        end if

        h = x(1)

        gradH(1:D) = grad(1:D)

      end if

      call pde_loc%pde_fnc(pde_loc%order)%dispersion(pde_loc, layer, x=(/h/), tensor=K(1:D, 1:D))

      vct(1:D) = matmul(-K(1:D,1:D), gradH(1:D))

      if (present(flux_length)) then

        select case(D)

          case(1)

            flux_length = vct(1)

          case(2:3)

            flux_length = norm2(vct(1:D))

        end select

      end if

      if (present(flux)) then

        flux(1:D) = vct(1:D)

      end if

    end subroutine darcy_law_d


    !> water storage of the domain per unit volume of the domain, S(h) = theta(h) + Ss*h*theta(h)/ths,
    !! dS/dh equals the capacity of vg_cap up to a term of the order Ss*h*C/ths (Ss is small)
    function dual_storage_dom(dom, layer, h) result(S)
      use typy
      use dual_globals

      !> domain: "m" matrix, "f" fracture
      character(len=1), intent(in) :: dom
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> pressure head [L]
      real(kind=rkind), intent(in) :: h

      real(kind=rkind) :: S

      real(kind=rkind) :: theta, ths, Ss


      theta = dual_theta_dom(dom, layer, h)

      select case (dom)

        case("m")

          ths = vgmatrix(layer)%Ths

          Ss = vgmatrix(layer)%Ss

        case default

          ths = vgfracture(layer)%Ths

          Ss = vgfracture(layer)%Ss

      end select

      S = theta + Ss*h*theta/ths


    end function dual_storage_dom


    !> source term that turns the capacity form of the time derivative into the mixed form (Celia et al., 1990):
    !! the assembled w C (H^{k+1} - H^n)/dt becomes w (S(h^k) - S(h^n))/dt + w C (H^{k+1} - H^k)/dt, k is the
    !! Picard iteration, n the previous time level, w the domain weight; the storage change of a converged time
    !! step equals the change of the water content (the capacity form loses water of the order of dt)
    function dual_zerord_mixed(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use globals
      use pde_objs
      use dual_globals

      !> pde structure of the matrix or the fracture equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return value: source [T^-1]
      real(kind=rkind) :: val

      type(integpnt_str) :: qpnt_new

      type(integpnt_str) :: qpnt_old

      real(kind=rkind) :: h_new, h_old, weight


      qpnt_new = quadpnt

      qpnt_new%column = 2

      qpnt_new%preproc = .true.

      qpnt_old = qpnt_new

      qpnt_old%column = 1

      h_new = pde_loc%getval(qpnt_new)

      h_old = pde_loc%getval(qpnt_old)

      weight = dual_weight(pde_loc%mfswitch, layer)

      ! H^k - H^n = h^k - h^n (the same point)
      val = dual_cap_dom(pde_loc%mfswitch, layer, h_new)*weight*(h_new - h_old)

      val = val - weight*(dual_storage_dom(pde_loc%mfswitch, layer, h_new) - &
                          dual_storage_dom(pde_loc%mfswitch, layer, h_old))

      val = val/time_step


    end function dual_zerord_mixed


end module dual_por

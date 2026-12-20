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

!> \file ADE_frzsalt.f90
!! \brief Freezing point depression of the soil solution: solute transport (ADE) coupled with the freezing soil
!! (freeze, LTNE), parameters in drutes.conf/ADE/freeze_solute.conf.
!!
!! In the equilibrium of ice with the soil solution the matric and the osmotic head of the liquid equal the
!! potential of ice (generalized Clausius-Clapeyron equation),
!! \f$ h_l + h_o(c) = \frac{L_f}{g} \ln \frac{T}{T_0} \f$, \f$ h_o = \frac{R T_0}{M_w g} \ln a_w(c) \f$,
!! the ice excludes the solute (membrane efficiency 1). The freeze model computes
!! \f$ h_l = h_w + \frac{L_f}{g} \ln \frac{T}{T_f} \f$ below the freezing temperature T_f, so the solute enters
!! through the freezing temperature of the solution
!! \f$ T_f(c) = T_0 \exp\left(\frac{R T_0}{M_w L_f} \ln a_w(c)\right) \f$,
!! for a dilute solution \f$ T_f - T_0 \approx \frac{R T_0^2}{M_w L_f} \ln a_w \f$ (cryoscopic law).
!!
!! Water activity:
!!   - ideal dilute solution (van 't Hoff): \f$ \ln a_w = -\nu \phi M_w m \f$, m is the molality [mol/kg of water],
!!     \f$ \nu \f$ the number of ions of the dissociated solute, \f$ \phi \f$ the osmotic coefficient,
!!   - NaCl solution, Noborio et al. (1996), Table 1: \f$ a_w = 1 - 3.1327 \cdot 10^{-2} m - 1.4553 \cdot 10^{-3} m^2 \f$.
!!
!! The molality is computed from the ADE concentration as in ADE_solprops: mass fraction w = c cfactor / 1000,
!! m = w / (M_s (1 - w)). The freezing temperature is limited by the eutectic temperature, the precipitation of
!! the salt below it is not modelled.
!!
!! The transport equation keeps the conservative form d(theta_l c)/dt with theta_l(h_w, T, c) of the freeze
!! model; the storage is linearized in the Picard iteration (k) in all three unknowns (the freezing concentrates the
!! solute and the concentration lowers the freezing point, a lagged theta_l diverges for saline solutions):
!! \f$ \theta c - \theta^n c^n \approx (\theta^k + c^k \theta_c)(c - c^n) + c^k \theta_h (h - h^n) + c^k \theta_T (T - T^n) + R^k \f$,
!! with the remainder \f$ R^k \f$ evaluated at the iterate (frzade_zerord), exact for a converged time step.
!<

module ADE_frzsalt
  use typy

  implicit none

  !> 0: the solute does not affect the freezing (one way coupling), 1: ideal dilute solution, 2: NaCl (Noborio)
  integer(kind=ikind), public :: frzsalt_mode = 0

  !> process number of the solute in the liquid phase
  integer(kind=ikind), private :: frzsalt_ord = 0

  !> ADE concentration * cfactor = kg of solute per m3 of solution
  real(kind=rkind), private :: fs_cfactor = 1.0_rkind

  !> molar mass of the solute [kg.mol^-1]
  real(kind=rkind), private :: fs_msalt = 0.05844_rkind

  !> number of ions of the dissociated solute (van 't Hoff factor) [-]
  real(kind=rkind), private :: fs_nu = 2.0_rkind

  !> osmotic coefficient [-]
  real(kind=rkind), private :: fs_phi = 1.0_rkind

  !> lowest freezing temperature (eutectic point) [K]
  real(kind=rkind), private :: fs_teut = 273.15_rkind - 21.1_rkind

  !> universal gas constant [J.mol^-1.K^-1]
  real(kind=rkind), parameter, private :: rgas = 8.314_rkind

  !> molar mass of water [kg.mol^-1]
  real(kind=rkind), parameter, private :: mwat = 0.018015_rkind

  !> upper limit of the mass fraction of the solute
  real(kind=rkind), parameter, private :: wmax = 0.5_rkind

  !> lower limit of the water activity
  real(kind=rkind), parameter, private :: awmin = 0.5_rkind

  public :: frzsalt_read, frzsalt_tf, frzsalt_dtf_dc, frzsalt_set
  public :: frzade_cap_cc, frzade_cap_ch, frzade_cap_ct, frzade_zerord
  private :: frzsalt_molality, frzsalt_lnaw, frzade_dtheta

  contains


    !> reads drutes.conf/ADE/freeze_solute.conf, without the file the solute does not affect the freezing
    subroutine frzsalt_read()
      use typy
      use globals
      use global_objs
      use core_tools
      use readtools

      integer :: fileid

      integer :: ierr

      real(kind=rkind), dimension(2) :: nuphi

      real(kind=rkind) :: teut

      character(len=4096) :: msg


      open(newunit=fileid, file="drutes.conf/ADE/freeze_solute.conf", status="old", action="read", iostat=ierr)

      if (ierr /= 0) then

        call write_log("drutes.conf/ADE/freeze_solute.conf not found: the solute does not affect the freezing &
                       &(one way coupling of the solute transport with the freezing soil)")

        frzsalt_mode = 0

        RETURN

      end if

      write(unit=msg, fmt=*) "freeze_solute.conf: effect of the solute on the freezing, 0 - none, ", &
        "1 - ideal dilute solution, 2 - NaCl solution (Noborio et al., 1996)"

      call fileread(frzsalt_mode, fileid, ranges=(/0_ikind, 2_ikind/), errmsg=trim(msg))

      call fileread(fs_cfactor, fileid, ranges=(/epsilon(1.0_rkind), huge(1.0_rkind)/), &
           errmsg="freeze_solute.conf: the factor converting the concentration to kg of solute per m3 of solution")

      call fileread(fs_msalt, fileid, ranges=(/epsilon(1.0_rkind), huge(1.0_rkind)/), &
           errmsg="freeze_solute.conf: the molar mass of the solute [kg/mol]")

      call fileread(nuphi, fileid, checklen=.true., &
           errmsg="freeze_solute.conf: the number of ions of the dissociated solute and the osmotic coefficient")

      if (nuphi(1) <= 0.0_rkind .or. nuphi(2) <= 0.0_rkind) then

        call file_error(fileid, "freeze_solute.conf: the number of ions and the osmotic coefficient must be positive")

      end if

      fs_nu = nuphi(1)

      fs_phi = nuphi(2)

      call fileread(teut, fileid, ranges=(/-273.15_rkind, -epsilon(1.0_rkind)/), &
           errmsg="freeze_solute.conf: the eutectic temperature [deg C], the lowest freezing temperature")

      fs_teut = teut + 273.15_rkind

      close(fileid)

    end subroutine frzsalt_read


    !> sets the process number of the solute
    subroutine frzsalt_set(ord)
      use typy

      !> process number of the solute in the liquid phase
      integer(kind=ikind), intent(in) :: ord

      frzsalt_ord = ord

    end subroutine frzsalt_set


    !> molality m [mol.kg^-1 of water] and its derivative with respect to the concentration
    subroutine frzsalt_molality(c, m, dm)
      use typy

      !> concentration [ADE units]
      real(kind=rkind), intent(in) :: c
      !> molality [mol.kg^-1]
      real(kind=rkind), intent(out) :: m
      !> dm/dc [mol.kg^-1 / concentration unit]
      real(kind=rkind), intent(out) :: dm

      real(kind=rkind) :: w


      w = max(c, 0.0_rkind)*fs_cfactor/1000.0_rkind

      if (w >= wmax) then

        w = wmax

        dm = 0

      else if (c <= 0.0_rkind) then

        dm = fs_cfactor/1000.0_rkind/fs_msalt

      else

        dm = fs_cfactor/1000.0_rkind/(fs_msalt*(1.0_rkind - w)**2)

      end if

      m = w/(fs_msalt*(1.0_rkind - w))

    end subroutine frzsalt_molality


    !> logarithm of the water activity and its derivative with respect to the concentration
    subroutine frzsalt_lnaw(c, lnaw, dlnaw)
      use typy

      !> concentration [ADE units]
      real(kind=rkind), intent(in) :: c
      !> ln a_w [-]
      real(kind=rkind), intent(out) :: lnaw
      !> d ln a_w / dc [1 / concentration unit]
      real(kind=rkind), intent(out) :: dlnaw

      real(kind=rkind) :: m

      real(kind=rkind) :: dm

      real(kind=rkind) :: aw


      call frzsalt_molality(c, m, dm)

      select case(frzsalt_mode)

        case(1)

          lnaw = -fs_nu*fs_phi*mwat*m

          dlnaw = -fs_nu*fs_phi*mwat*dm

        case(2)

          aw = 1.0_rkind - 3.1327e-2_rkind*m - 1.4553e-3_rkind*m*m

          if (aw <= awmin) then

            lnaw = log(awmin)

            dlnaw = 0

          else

            lnaw = log(aw)

            dlnaw = (-3.1327e-2_rkind - 2.0_rkind*1.4553e-3_rkind*m)*dm/aw

          end if

        case default

          lnaw = 0

          dlnaw = 0

      end select

    end subroutine frzsalt_lnaw


    !> freezing temperature of the soil solution T_f(c) [K], see the file description
    function frzsalt_tf(quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      use freeze_globs, only: Lf, Tfk

      !> Gauss quadrature point structure, quadpnt%column selects the time level
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: freezing temperature [K]
      real(kind=rkind) :: val

      real(kind=rkind) :: lnaw

      real(kind=rkind) :: dlnaw


      call frzsalt_lnaw(pde(frzsalt_ord)%getval(quadpnt), lnaw, dlnaw)

      val = max(Tfk*exp(rgas*Tfk/(mwat*Lf)*lnaw), fs_teut)

    end function frzsalt_tf


    !> derivative of the freezing temperature with respect to the concentration dT_f/dc [K / concentration unit]
    function frzsalt_dtf_dc(quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      use freeze_globs, only: Lf, Tfk

      !> Gauss quadrature point structure, quadpnt%column selects the time level
      type(integpnt_str), intent(in) :: quadpnt
      !> return value [K / concentration unit]
      real(kind=rkind) :: val

      real(kind=rkind) :: lnaw

      real(kind=rkind) :: dlnaw

      real(kind=rkind) :: tf


      call frzsalt_lnaw(pde(frzsalt_ord)%getval(quadpnt), lnaw, dlnaw)

      tf = Tfk*exp(rgas*Tfk/(mwat*Lf)*lnaw)

      if (tf <= fs_teut) then

        val = 0

      else

        val = tf*rgas*Tfk/(mwat*Lf)*dlnaw

      end if

    end function frzsalt_dtf_dc



    !> derivatives of the liquid water content theta_l with respect to the pressure head h_w, the temperature and
    !! the solute concentration, in quadpnt (time level quadpnt%column)
    subroutine frzade_dtheta(layer, quadpnt, dth_h, dth_t, dth_c)
      use typy
      use global_objs
      use pde_objs
      use freeze_globs, only: wat
      use freeze_helper, only: capacity_l, dhldT, T_fr, temp_qp
      use freeze_fnc, only: dthetal_dc

      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> d theta_l / d h_w [m^-1]
      real(kind=rkind), intent(out) :: dth_h
      !> d theta_l / d T [K^-1]
      real(kind=rkind), intent(out) :: dth_t
      !> d theta_l / d c [1 / concentration unit]
      real(kind=rkind), intent(out) :: dth_c

      real(kind=rkind) :: cl


      cl = capacity_l(layer, quadpnt)

      ! h_l = min(h_w, 0) + the Clausius-Clapeyron term
      if (pde(wat)%getval(quadpnt) < 0.0_rkind) then

        dth_h = cl

      else

        dth_h = 0

      end if

      dth_t = cl*dhldT(temp_qp(quadpnt), T_fr(pde(wat), layer, quadpnt))

      dth_c = dthetal_dc(layer, quadpnt)

    end subroutine frzade_dtheta


    !> capacity of the transport equation with respect to the concentration: theta_l^k + c^k dtheta_l/dc + the
    !! equilibrium sorption terms of ADE_fnc::ADE_tder_coef
    function frzade_cap_cc(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_fnc, only: ADE_tder_coef, ade_theta

      !> pde object of the transport equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> capacity [-]
      real(kind=rkind) :: val

      type(integpnt_str) :: qnew

      real(kind=rkind) :: dth_h

      real(kind=rkind) :: dth_t

      real(kind=rkind) :: dth_c


      qnew = quadpnt

      qnew%column = 2

      call frzade_dtheta(layer, qnew, dth_h, dth_t, dth_c)

      val = ADE_tder_coef(pde_loc, layer, quadpnt) - ade_theta(layer, quadpnt) + ade_theta(layer, qnew)

      val = val + pde(frzsalt_ord)%getval(qnew)*dth_c

    end function frzade_cap_cc


    !> capacity of the transport equation with respect to the pressure head of the water flow: c^k dtheta_l/dh_w
    function frzade_cap_ch(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs

      !> pde object of the transport equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> capacity [concentration unit / m]
      real(kind=rkind) :: val

      type(integpnt_str) :: qnew

      real(kind=rkind) :: dth_h

      real(kind=rkind) :: dth_t

      real(kind=rkind) :: dth_c


      qnew = quadpnt

      qnew%column = 2

      call frzade_dtheta(layer, qnew, dth_h, dth_t, dth_c)

      val = pde(frzsalt_ord)%getval(qnew)*dth_h

    end function frzade_cap_ch


    !> capacity of the transport equation with respect to the temperature: c^k dtheta_l/dT
    function frzade_cap_ct(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs

      !> pde object of the transport equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> capacity [concentration unit / K]
      real(kind=rkind) :: val

      type(integpnt_str) :: qnew

      real(kind=rkind) :: dth_h

      real(kind=rkind) :: dth_t

      real(kind=rkind) :: dth_c


      qnew = quadpnt

      qnew%column = 2

      call frzade_dtheta(layer, qnew, dth_h, dth_t, dth_c)

      val = pde(frzsalt_ord)%getval(qnew)*dth_t

    end function frzade_cap_ct


    !> zero order term of the transport equation: ADE_fnc::ADE_zerorder and the remainder of the linearized storage,
    !! - [theta^k c^k - theta^n c^n - C_cc (c^k - c^n) - C_ch (h^k - h^n) - C_cT (T^k - T^n)] / dt
    function frzade_zerord(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use globals
      use global_objs
      use pde_objs
      use freeze_globs, only: wat, heat_proc
      use freeze_helper, only: temp_qp
      use ADE_fnc, only: ADE_zerorder, ade_theta

      !> pde object of the transport equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> zero order source [concentration unit / s]
      real(kind=rkind) :: val

      type(integpnt_str) :: qnew

      type(integpnt_str) :: qold

      real(kind=rkind) :: dth_h

      real(kind=rkind) :: dth_t

      real(kind=rkind) :: dth_c

      real(kind=rkind) :: cnew

      real(kind=rkind) :: cold

      real(kind=rkind) :: thnew

      real(kind=rkind) :: rem


      val = ADE_zerorder(pde_loc, layer, quadpnt)

      qnew = quadpnt

      qnew%column = 2

      qold = quadpnt

      qold%column = 1

      call frzade_dtheta(layer, qnew, dth_h, dth_t, dth_c)

      cnew = pde(frzsalt_ord)%getval(qnew)

      cold = pde(frzsalt_ord)%getval(qold)

      thnew = ade_theta(layer, qnew)

      rem = thnew*cnew - ade_theta(layer, qold)*cold - (thnew + cnew*dth_c)*(cnew - cold)

      rem = rem - cnew*dth_h*(pde(wat)%getval(qnew) - pde(wat)%getval(qold))

      rem = rem - cnew*dth_t*(temp_qp(qnew) - temp_qp(qold))

      val = val - rem/time_step

    end function frzade_zerord


end module ADE_frzsalt

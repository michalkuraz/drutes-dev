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

!> \file ADE_solprops.f90
!! \brief Properties of the soil solution for the coupled water, heat and solute transport.
!!
!! The module is compiled before the REevap model, whose constitutive functions call it. If the solute
!! transport is not coupled with REevap (noborio_on = .false.) all functions return the values of pure water
!! (water activity 1, viscosity factor 1, zero solute terms), so that REevap alone is not affected.
!!
!! Noborio, K., McInnes, K. J., Heilman, J. L. (1996): Two-dimensional model for water, heat, and solute
!! transport in furrow-irrigated soil: I. Theory, II. Field evaluation. Soil Sci. Soc. Am. J. 60, 1001-1021.
!!
!! Units: SI (m, s, kg, deg. C) as in REevap. The ADE concentration c is converted to the mass of salt per volume
!! of solution [kg.m^-3] by the factor nob_conv%cfactor, the mass fraction is w = c cfactor / rho_w with rho_w = 1000
!! kg.m^-3, and the molality S [mol.kg^-1 of water] = w / (M_salt (1 - w)), eq. [8] of part II.
!!
!! Implemented relations (Table 1 and eqs. [2]-[14] of part II):
!!   - water activity \f$ h_\pi = 1 - 3.1327 \cdot 10^{-2} S - 1.4553 \cdot 10^{-3} S^2 \f$,
!!   - osmotic head \f$ h_o = \frac{R T}{M_w g} \ln h_\pi \f$ [m] (the osmotic potential \f$ \psi_\pi \f$ divided by g),
!!   - surface tension \f$ \gamma(T,S) \f$ and the dynamic viscosity \f$ \mu(T,S) \f$ of the NaCl solution,
!!   - hydraulic conductivity \f$ K = [1 - G_K (1 - \mu^\circ/\mu)] K^\circ \f$, eq. [2], \f$ \mu^\circ = \mu(25^\circ C, 0) \f$,
!!   - osmotic efficiency \f$ \sigma = (r_s - r_w)/(b - r_w) \f$, eq. [5], or a constant,
!!   - specific heat of the solution \f$ C_{p\ell} = 4.18 \cdot 10^3 [0.730 + 0.270 \exp(-0.268 S)] \f$.
!<

module ADE_solprops
  use typy
  use qp_cache

  implicit none

  !> .true. if the solute transport is coupled with REevap: the Noborio et al. (1996) solute effects are active
  logical, public :: noborio_on = .false.

  !> .true. for the density dependent flow, \f$ \rho = \rho_0 (1 + \eta c) \f$ (Boussinesq approximation)
  logical, public :: density_on = .false.

  !> process number of the solute in the liquid phase (0 if no solute is coupled with the flow)
  integer(kind=ikind), public :: solute_ord = 0

  !> process number of the heat transport (0 if the temperature is not solved)
  integer(kind=ikind), public :: sp_heat_ord = 0

  !> density coefficient \f$ \eta \f$ [1/concentration unit]
  real(kind=rkind), public :: dens_eta = 0.0_rkind

  !> concentration of the saline water at the hydrostatic saline boundary of the Richards equation (RE boundary type 11)
  real(kind=rkind), public :: dens_csea = 0.0_rkind

  !> global parameters from drutes.conf/ADE/noborio.conf
  type, public :: nob_conv_str
    !> ADE concentration * cfactor = kg of salt per m3 of solution
    real(kind=rkind) :: cfactor = 1.0_rkind
    !> molar mass of the salt [kg.mol^-1]
    real(kind=rkind) :: msalt = 0.05844_rkind
    !> gain factor of the viscosity effect on the hydraulic conductivity, \f$ G_{K\psi} \f$ in eq. [2]
    real(kind=rkind) :: gk = 1.0_rkind
  end type nob_conv_str

  !> parameters of the osmotic efficiency for each layer
  type, public :: nob_layer_str
    !> constant osmotic efficiency, a negative value selects the film model eq. [5]
    real(kind=rkind) :: sigma
    !> hydrated radius of the ions [m]
    real(kind=rkind) :: rs
    !> radius of a water molecule [m]
    real(kind=rkind) :: rw
    !> bulk density [kg.m^-3]
    real(kind=rkind) :: rhob
    !> specific surface area [m^2.kg^-1]
    real(kind=rkind) :: ssa
  end type nob_layer_str

  type(nob_conv_str), public :: nob_conv

  type(nob_layer_str), dimension(:), allocatable, public :: nobpar

  !> universal gas constant [J.mol^-1.K^-1]
  real(kind=rkind), parameter, private :: rgas = 8.314_rkind

  !> molar mass of water [kg.mol^-1]
  real(kind=rkind), parameter, private :: mwat = 0.018015_rkind

  !> gravity acceleration [m.s^-2]
  real(kind=rkind), parameter, private :: grav = 9.80665_rkind

  !> lower limit of the water activity (the polynomial of Table 1 is valid up to the saturated NaCl solution, S ~ 6)
  real(kind=rkind), parameter, private :: awmin = 0.5_rkind

  !> values in the Gauss points (qp_cache): the REevap constitutive functions evaluate the solution properties
  !! several times per Gauss point, each time with the interpolation of c and T
  type(qp_cache_str), private :: sp_cache

  !> quantities of sp_cache: concentration, temperature, conductivity factor, osmotic efficiency (film model),
  !! specific heat factor
  integer(kind=ikind), parameter, private :: spq_c = 1, spq_t = 2, spq_kf = 3, spq_sigma = 4, spq_cp = 5

  !> number of quantities of sp_cache
  integer(kind=ikind), parameter, private :: spq_n = 5

  public :: sp_conc, sp_molality, sp_dmolality_dc
  public :: nob_aw, nob_daw_dc, nob_hosm, nob_dhosm_dc, nob_dhosm_dt
  public :: nob_visc, nob_kfactor, nob_gamma, nob_dgamma_dc
  public :: nob_reflect
  public :: nob_sigma, nob_klc_factor, nob_klt_osm, nob_cpfactor
  public :: noborio_read, vert_cos
  private :: sp_temp

  contains


    !> concentration of the solute in the liquid phase at the point, negative values (oscillations) are cut off
    function sp_conc(quadpnt) result(c)
      use typy
      use global_objs
      use pde_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> concentration [ADE units]
      real(kind=rkind) :: c

      logical :: cached


      if (solute_ord > 0) then

        if (qp_cache_get(sp_cache, spq_n, spq_c, quadpnt, c, cached)) RETURN

        c = max(pde(solute_ord)%getval(quadpnt), 0.0_rkind)

        if (cached) then

          call qp_cache_put(sp_cache, spq_c, quadpnt, c)

        end if

      else

        c = 0.0_rkind

      end if

    end function sp_conc


    !> temperature [deg. C] at the point, 25 deg. C if the heat transport is not solved
    function sp_temp(quadpnt) result(T)
      use typy
      use global_objs
      use pde_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> temperature [deg. C]
      real(kind=rkind) :: T

      logical :: cached


      if (sp_heat_ord > 0) then

        if (qp_cache_get(sp_cache, spq_n, spq_t, quadpnt, T, cached)) RETURN

        T = pde(sp_heat_ord)%getval(quadpnt)

        if (cached) then

          call qp_cache_put(sp_cache, spq_t, quadpnt, T)

        end if

      else

        T = 25.0_rkind

      end if

    end function sp_temp


    !> molality S [mol.kg^-1 of water] of the solution with the concentration c, eq. [8] of part II
    function sp_molality(c) result(S)
      use typy

      !> concentration [ADE units]
      real(kind=rkind), intent(in) :: c
      !> molality [mol.kg^-1]
      real(kind=rkind) :: S

      real(kind=rkind) :: w


      w = min(max(c, 0.0_rkind)*nob_conv%cfactor/1000.0_rkind, 0.5_rkind)

      S = w/(nob_conv%msalt*(1.0_rkind - w))

    end function sp_molality


    !> derivative of the molality with respect to the concentration [mol.kg^-1 / ADE unit]
    function sp_dmolality_dc(c) result(dS)
      use typy

      !> concentration [ADE units]
      real(kind=rkind), intent(in) :: c
      !> dS/dc
      real(kind=rkind) :: dS

      real(kind=rkind) :: w


      w = min(max(c, 0.0_rkind)*nob_conv%cfactor/1000.0_rkind, 0.5_rkind)

      dS = nob_conv%cfactor/1000.0_rkind/(nob_conv%msalt*(1.0_rkind - w)**2)

    end function sp_dmolality_dc


    !> water activity of the soil solution \f$ h_\pi \f$ [-] (Table 1), 1 if the Noborio model is not active
    function nob_aw(quadpnt) result(aw)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> water activity [-]
      real(kind=rkind) :: aw

      real(kind=rkind) :: S


      if (.not. noborio_on) then

        aw = 1.0_rkind

        RETURN

      end if

      S = sp_molality(sp_conc(quadpnt))

      aw = max(1.0_rkind - 3.1327e-2_rkind*S - 1.4553e-3_rkind*S*S, awmin)

    end function nob_aw


    !> derivative of the water activity with respect to the concentration [1/ADE unit]
    function nob_daw_dc(quadpnt) result(daw)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> d h_pi / dc
      real(kind=rkind) :: daw

      real(kind=rkind) :: S, c


      if (.not. noborio_on) then

        daw = 0.0_rkind

        RETURN

      end if

      c = sp_conc(quadpnt)

      S = sp_molality(c)

      if (1.0_rkind - 3.1327e-2_rkind*S - 1.4553e-3_rkind*S*S <= awmin) then

        daw = 0.0_rkind

      else

        daw = (-3.1327e-2_rkind - 2.0_rkind*1.4553e-3_rkind*S)*sp_dmolality_dc(c)

      end if

    end function nob_daw_dc


    !> osmotic head \f$ h_o = \frac{R T}{M_w g} \ln h_\pi \f$ [m]
    function nob_hosm(quadpnt) result(ho)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> osmotic head [m]
      real(kind=rkind) :: ho


      ho = rgas*(sp_temp(quadpnt) + 273.15_rkind)/(mwat*grav)*log(nob_aw(quadpnt))

    end function nob_hosm


    !> derivative of the osmotic head with respect to the concentration [m / ADE unit], eq. [7] divided by g
    function nob_dhosm_dc(quadpnt) result(dho)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> d h_o / dc
      real(kind=rkind) :: dho


      dho = rgas*(sp_temp(quadpnt) + 273.15_rkind)/(mwat*grav)*nob_daw_dc(quadpnt)/nob_aw(quadpnt)

    end function nob_dhosm_dc


    !> derivative of the osmotic head with respect to the temperature [m.K^-1], eq. [4] divided by g
    function nob_dhosm_dt(quadpnt) result(dho)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> d h_o / dT
      real(kind=rkind) :: dho


      dho = rgas/(mwat*grav)*log(nob_aw(quadpnt))

    end function nob_dhosm_dt


    !> dynamic viscosity of the NaCl solution [Pa.s] (Table 1)
    function nob_visc(T, S) result(mu)
      use typy

      !> temperature [deg. C]
      real(kind=rkind), intent(in) :: T
      !> molality [mol.kg^-1]
      real(kind=rkind), intent(in) :: S
      !> dynamic viscosity [Pa.s]
      real(kind=rkind) :: mu


      mu = 10.0_rkind**(-1.469_rkind + 200.93_rkind/(T + 116.71_rkind))*1e-3_rkind* &
           (1.0_rkind + 9.359e-2_rkind*S + 9.320e-3_rkind*S*S)

    end function nob_visc


    !> factor of the hydraulic conductivity \f$ 1 - G_K (1 - \mu^\circ/\mu) \f$, eq. [2], 1 if the Noborio model is
    !! not active
    function nob_kfactor(quadpnt) result(kf)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> conductivity factor [-]
      real(kind=rkind) :: kf

      real(kind=rkind) :: mu0, mu
      logical :: cached


      if (.not. noborio_on) then

        kf = 1.0_rkind

        RETURN

      end if

      if (qp_cache_get(sp_cache, spq_n, spq_kf, quadpnt, kf, cached)) RETURN

      mu0 = nob_visc(25.0_rkind, 0.0_rkind)

      mu = nob_visc(sp_temp(quadpnt), sp_molality(sp_conc(quadpnt)))

      kf = max(1.0_rkind - nob_conv%gk*(1.0_rkind - mu0/mu), 0.0_rkind)

      if (cached) then

        call qp_cache_put(sp_cache, spq_kf, quadpnt, kf)

      end if

    end function nob_kfactor


    !> surface tension of the NaCl solution [N.m^-1] (Table 1)
    function nob_gamma(T, S) result(gam)
      use typy

      !> temperature [deg. C]
      real(kind=rkind), intent(in) :: T
      !> molality [mol.kg^-1]
      real(kind=rkind), intent(in) :: S
      !> surface tension [N.m^-1]
      real(kind=rkind) :: gam


      gam = 7.5617e-2_rkind - 1.3595e-4_rkind*T - 4.0815e-7_rkind*T*T + 1.6342e-3_rkind*S

    end function nob_gamma


    !> derivative of the surface tension with respect to the concentration [N.m^-1 / ADE unit]
    function nob_dgamma_dc(quadpnt) result(dgam)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> d gamma / dc
      real(kind=rkind) :: dgam


      dgam = 1.6342e-3_rkind*sp_dmolality_dc(sp_conc(quadpnt))

    end function nob_dgamma_dc


    !> osmotic efficiency \f$ \sigma \f$ [-], eq. [5]: constant, or the film model with the half thickness of the
    !! solution film \f$ b = \theta / (2 \rho_b A_s) \f$
    function nob_sigma(layer, quadpnt) result(sigma)
      use typy
      use global_objs
      use pde_objs
      use re_constitutive

      !> material (layer) id
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> osmotic efficiency [-]
      real(kind=rkind) :: sigma

      real(kind=rkind) :: theta, b
      logical :: cached


      if (.not. noborio_on) then

        sigma = 0.0_rkind

        RETURN

      end if

      if (nobpar(layer)%sigma >= 0.0_rkind) then

        sigma = nobpar(layer)%sigma

      else

        if (qp_cache_get(sp_cache, spq_n, spq_sigma, quadpnt, sigma, cached)) RETURN

        theta = vangen(pde(1), layer, quadpnt)

        b = theta/(2.0_rkind*nobpar(layer)%rhob*nobpar(layer)%ssa)

        if (b <= nobpar(layer)%rs) then

          sigma = 1.0_rkind

        else

          sigma = (nobpar(layer)%rs - nobpar(layer)%rw)/(b - nobpar(layer)%rw)

        end if

        if (cached) then

          call qp_cache_put(sp_cache, spq_sigma, quadpnt, sigma)

        end if

      end if

    end function nob_sigma


    !> liquid conductivity for the concentration gradient divided by the hydraulic conductivity, eq. [6] in heads:
    !! \f$ K_{c\ell}/K = h \frac{1}{\gamma^\circ} \frac{\partial \gamma}{\partial c} + \sigma \frac{\partial h_o}{\partial c} \f$ [m / ADE unit]
    function nob_klc_factor(layer, quadpnt) result(f)
      use typy
      use global_objs
      use pde_objs

      !> material (layer) id
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> K_cl/K
      real(kind=rkind) :: f

      real(kind=rkind) :: h


      if (.not. noborio_on) then

        f = 0.0_rkind

        RETURN

      end if

      h = min(pde(1)%getval(quadpnt), 0.0_rkind)

      f = h/nob_gamma(25.0_rkind, 0.0_rkind)*nob_dgamma_dc(quadpnt) + nob_sigma(layer, quadpnt)*nob_dhosm_dc(quadpnt)

    end function nob_klc_factor


    !> reflection coefficient of the solute (Kedem and Katchalsky; Bresler 1973) [-]: the osmotic efficiency
    !! \f$ \sigma \f$ of eq. [5], the solute is advected by the fraction \f$ 1 - \sigma \f$ of the liquid flux,
    !! 0 without the Noborio solute effects
    function nob_reflect(layer, quadpnt) result(f)
      use typy
      use global_objs

      !> material (layer) id
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> reflection coefficient sigma [-]
      real(kind=rkind) :: f


      if (.not. noborio_on) then

        f = 0.0_rkind

        RETURN

      end if

      f = nob_sigma(layer, quadpnt)

    end function nob_reflect


    !> osmotic part of the liquid conductivity for the temperature gradient divided by the hydraulic conductivity,
    !! \f$ \sigma \frac{\partial h_o}{\partial T} \f$ in eq. [3] [m.K^-1]
    function nob_klt_osm(layer, quadpnt) result(f)
      use typy
      use global_objs

      !> material (layer) id
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> sigma d h_o/dT
      real(kind=rkind) :: f


      if (.not. noborio_on) then

        f = 0.0_rkind

        RETURN

      end if

      f = nob_sigma(layer, quadpnt)*nob_dhosm_dt(quadpnt)

    end function nob_klt_osm


    !> specific heat of the solution relative to the pure water, \f$ 0.730 + 0.270 \exp(-0.268 S) \f$ (Table 1)
    function nob_cpfactor(quadpnt) result(f)
      use typy
      use global_objs

      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> C_pl / C_pw
      real(kind=rkind) :: f

      logical :: cached


      if (.not. noborio_on) then

        f = 1.0_rkind

        RETURN

      end if

      if (qp_cache_get(sp_cache, spq_n, spq_cp, quadpnt, f, cached)) RETURN

      f = 0.730_rkind + 0.270_rkind*exp(-0.268_rkind*sp_molality(sp_conc(quadpnt)))

      if (cached) then

        call qp_cache_put(sp_cache, spq_cp, quadpnt, f)

      end if

    end function nob_cpfactor



    !> vertical component of the unit vector of the gravity direction e_z: 1 in 2D and 3D, the cosine of the
    !! column angle in 1D (as in the Richards equation)
    function vert_cos(layer) result(val)
      use typy
      use globals
      use global_objs
      use re_globals

      !> material (layer) id
      integer(kind=ikind), intent(in) :: layer
      !> e_z component along the last coordinate
      real(kind=rkind) :: val


      if (drutes_config%dimen == 1) then

        val = cos(vgset(layer)%anisoangle(1))

      else

        val = 1.0_rkind

      end if

    end function vert_cos

    !> reads drutes.conf/ADE/noborio.conf
    subroutine noborio_read()
      use typy
      use globals
      use global_objs
      use core_tools
      use readtools

      integer :: fileid, ierr
      integer(kind=ikind) :: i, nlayers
      real(kind=rkind), dimension(5) :: tmp
      character(len=4096) :: msg


      open(newunit=fileid, file="drutes.conf/ADE/noborio.conf", status="old", action="read", iostat=ierr)

      if (ierr /= 0) then

        call write_log("Unable to open drutes.conf/ADE/noborio.conf, the solute transport coupled with REevap &
                       &needs the parameters of the Noborio et al. (1996) model, exiting....")

        ERROR STOP

      end if

      call fileread(nob_conv%cfactor, fileid, ranges=(/epsilon(1.0_rkind), huge(1.0_rkind)/), &
           errmsg="noborio.conf: the factor converting the concentration to kg of salt per m3 of solution")

      call fileread(nob_conv%msalt, fileid, ranges=(/epsilon(1.0_rkind), huge(1.0_rkind)/), &
           errmsg="noborio.conf: the molar mass of the salt [kg/mol]")

      call fileread(nob_conv%gk, fileid, ranges=(/0.0_rkind, huge(1.0_rkind)/), &
           errmsg="noborio.conf: the gain factor of the viscosity effect on the hydraulic conductivity")

      nlayers = maxval(elements%material)

      allocate(nobpar(nlayers))

      do i=1, nlayers

        write(unit=msg, fmt=*) "noborio.conf: define for each layer (number of layers: ", nlayers, ") ", &
          "sigma r_s r_w rho_b A_s, sigma < 0 selects the film model for the osmotic efficiency"

        call fileread(tmp, fileid, errmsg=trim(msg), checklen=.true.)

        nobpar(i)%sigma = tmp(1)
        nobpar(i)%rs = tmp(2)*1e-9_rkind
        nobpar(i)%rw = tmp(3)*1e-9_rkind
        nobpar(i)%rhob = tmp(4)
        nobpar(i)%ssa = tmp(5)

        if (nobpar(i)%sigma < 0.0_rkind) then

          if (nobpar(i)%rhob <= 0.0_rkind .or. nobpar(i)%ssa <= 0.0_rkind .or. nobpar(i)%rs <= nobpar(i)%rw) then

            write(unit=msg, fmt=*) "noborio.conf: the film model of the osmotic efficiency needs r_s > r_w, ", &
              "rho_b > 0 and A_s > 0, layer: ", i

            call file_error(fileid, trim(msg))

          end if

        end if

      end do

      close(fileid)

    end subroutine noborio_read


end module ADE_solprops

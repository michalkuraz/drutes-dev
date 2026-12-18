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


module evapbc4heat
  private :: RNterm, Hterm, Eterm, Eterm_dh, albedo_fnc, getmeteopos, resH, rain_now, ebalance_node, ebalance_write
  public :: ebalance_flux, evaporation_bcflux
  
  contains
    function RNterm(quadpnt, layer) result(Rn)
      use typy
      use global_objs
      use evap_RE_constitutive
      use evapglob
      use pde_objs
      use re_constitutive
      use debug_tools
     
      
      type(integpnt_str), intent(in) :: quadpnt
      integer(kind=ikind) :: layer
      real(kind=rkind) :: Rn
      
      real(kind=rkind) :: Rns, Rnl, eps_s, Rld, Rlu, eps_a, ea, sigm = 5.67e-8, T_s, T_a, c, T_a_K, T_s_K 
      integer(kind=ikind) :: pos
      
      pos = getmeteopos()
      
      ! T_a for Boltzman law in kelvin
      T_a = meteo4evap(pos)%T_air
      T_a_K = T2kelv(T_a)
      c = meteo4evap(pos)%cloudiness
      
      
      Rns = (1-albedo_fnc(quadpnt, layer))*meteo4evap(pos)%inradiation
      
  

      eps_s = min(0.9 + 0.18*vangen(pde(re_ord),  layer, quadpnt), 1.0_rkind)
      
      !atmospheric vapour pressure 
      ea = 0.611 * meteo4evap(pos)%relhum * exp(17.27*T_a/(T_a_K - 35.85))
      
      select case(atm_emis_method) 
		case("BRUT")
			!> Brutsaert (1975): ea in hPa (= 10*kPa), C_e = 1.24 for clear sky
			eps_a = emisivity_const*(10*ea/T2kelv(T_a))**(1.0_rkind/7.0_rkind)
		case("IDSO")
			eps_a =  0.7 + 5.95e-5 * ea *exp (1500/T2kelv(T_a))
		case default
			print *, "Undefined atm emisivity method, contact developer"
			ERROR STOP
	   end select
      
      Rld = ((1-0.84*c)*eps_a + 0.84*c) * sigm * T_a_K**4
      
      T_s = pde(heat_ord)%getval(quadpnt)

      T_s_K= T2kelv(T_s)
      
      Rlu = eps_s*sigm*T_s_K**4
      
      Rnl = eps_s*Rld - Rlu
      Rn = Rnl + Rns
    
    end function RNterm
    
    function getmeteopos() result(pos)
      use typy
      use globals
      use evapglob
      use debug_tools
      
      
      integer(kind=ikind) :: pos
      integer(kind=ikind) :: i
      
      
      if (time >= meteo4evap( ubound(meteo4evap,1))%time) then
        pos = ubound(meteo4evap,1)
        RETURN
      end if
      

      
      do i=meteo4evap(1)%datapos, ubound(meteo4evap,1) - 1
        if (time >= meteo4evap(i)%time .and. time <  meteo4evap(i+1)%time ) then
          meteo4evap(1)%datapos = i
          pos = i
          RETURN
        else if ( i == ubound(meteo4evap,1) - 1 .and. time >=   meteo4evap(i+1)%time) then
          meteo4evap(1)%datapos = i+1
          pos = i+1
        else if (i == 1 .and. time < meteo4evap(i)%time) then
          pos = 1
          RETURN
        end if
        
      end do
        

    
    end function getmeteopos
    
    function resH() result(val)
      use typy
      use evapglob
      
      real(kind=rkind) :: val
      real(kind=rkind) :: Ustar, wind
      integer(kind=ikind) :: pos
      ! crop height
      real(kind = rkind) :: h
      ! displacement height
      real(kind = rkind) :: d
      ! roughness length for momentum transfer and of heat and vapour
      real(kind = rkind) :: zom, zoh
      
      h = 0.5 !refers plant height, should be provided in configs
      d = 0.666*h ! also should be provided in configs, for bare soil d=0
      zom = 0.123*h
      zoh = 0.1*zom
      pos = getmeteopos()

      ! calm air (wind speed 0) would give Ustar = 0 and a division by zero below
      wind = max(meteo4evap(pos)%wind_speed, wind_min)

      Ustar = wind * karman / log((zref-d)/zom)

      val = 1/(karman * Ustar)*log((zref-d)/zoh)
    
    end function resH
    
        
    function Hterm(quadpnt) result(H)
      use typy
      use global_objs
      use evapglob
      use pde_objs
      
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: H
      
      integer(kind=ikind) :: pos


      pos = getmeteopos()

      H = rho_air * C_air * (pde(heat_ord)%getval(quadpnt) - meteo4evap(pos)%T_air)/ resH()
      
    end function Hterm
    
    
    function Eterm(quadpnt, layer) result(E)
      use typy
      use global_objs
      use re_constitutive
      use re_globals
      use evap_RE_constitutive
      use pde_objs
      use evapglob
      
      type(integpnt_str), intent(in) :: quadpnt
      integer(kind=ikind), intent(in) :: layer
      real(kind=rkind) :: E
      
      real(kind=rkind) :: rs, theta, ths
      !> stomatal resistance
      real(kind = rkind) :: rl
      !> Leaf area index and active LAI (interacting with momentum transfers)
      real(kind = rkind) :: LAI, LAI_active
      integer(kind=ikind) :: pos
      type(integpnt_str) :: quad4atm
      
      theta = vangen(pde(re_ord), layer, quadpnt)
      ths = vgset(layer)%ths
      

      !> Bare soil
      !rs = max(-805 + 4140*(ths-theta), 0.0_rkind)
      rs = 10*exp(surf_resis%Cr*(surf_resis%th_lim-theta))
      !rs = 0
      !> Plants
!      rl = 100
!      LAI = 1.0
!      LAI_active = LAI*0.3
!      rs = rl/LAI_active
      
      pos = getmeteopos()
      quad4atm%type_pnt = numb
      quad4atm%this_is_the_value = meteo4evap(pos)%T_air
      
      E = (dens_satvap(quad4atm)*meteo4evap(pos)%relhum - dens_satvap(quadpnt)*relhumid(quadpnt)) / & 
			((resH() + rs)*dens_liquid(quadpnt))
      
      E = min(E, 0.0_rkind)
           
      
      
    end function Eterm
    
    !> Rainfall rate [m.s-1] at the current time from drutes.conf/evaporation/rain.in
    !! (piecewise constant, the value of the record that starts the interval).
    function rain_now() result(rain)
      use typy
      use globals
      use evapglob

      real(kind=rkind) :: rain

      integer(kind=ikind) :: i


      rain = 0

      if (ubound(evap4rain,1) > 0) then

        do i=evap4rain_pos, ubound(evap4rain,1)

          if (i>1) then

            if (evap4rain(i-1,1) < time .and. evap4rain(i,1) >= time) then

              rain=evap4rain(i-1,2)

              evap4rain_pos = i-1

              EXIT

            end if

          else

            if (time <= evap4rain(i,1)) then

              rain = evap4rain(i,2)

            end if

          end if

        end do

      end if

    end function rain_now


    !> Surface energy balance terms at a boundary node: vals = R, H, LE, E, G = R - H + LE,
    !! infiltrating rainfall [m.s-1], the surface temperature T_s, the transfer coefficients of the
    !! sensible heat alpha_H = rho_air C_air/r_H and of the longwave emission alpha_LW = 4 eps_s sigma T_s^3
    !! [W.m-2.K-1] and the explicit part of the flux q_0 = R + LE + alpha_LW (T_s - T_air), see ebalance_flux.
    !! The rainfall infiltrates unless the surface is ponded (h >= h_crit_high), the same rule as
    !! evaporation_bcflux.
    subroutine ebalance_node(el_id, node_order, rain, vals)
      use typy
      use globals
      use global_objs
      use pde_objs
      use evap_heat_constitutive
      use evapglob
      use evap_RE_constitutive
      use re_globals
      use re_constitutive, only: vangen

      !> element id
      integer(kind=ikind), intent(in) :: el_id
      !> local order of the node in the element
      integer(kind=ikind), intent(in) :: node_order
      !> rainfall rate [m.s-1]
      real(kind=rkind), intent(in) :: rain
      !> R, H, LE, E, G, infiltrating rainfall, T_s, alpha_H, alpha_LW, q_0
      real(kind=rkind), dimension(:), intent(out) :: vals

      type(integpnt_str) :: quadpnt_loc
      integer(kind=ikind) :: layer, pos
      real(kind=rkind) :: h, eps_s, T_air
      real(kind=rkind), parameter :: sigm = 5.67e-8


      layer = elements%material(el_id)

      quadpnt_loc%column = 2

      quadpnt_loc%type_pnt = ndpt

      quadpnt_loc%order = elements%data(el_id, node_order)

      vals(1) = Rnterm(quadpnt_loc, layer)

      vals(2) = Hterm(quadpnt_loc)

      vals(4) = Eterm(quadpnt_loc, layer)

      vals(3) = latentheat(quadpnt_loc)*vals(4)*dens_liquid(quadpnt_loc)

      vals(5) = vals(1) - vals(2) + vals(3)

      vals(7) = pde(heat_ord)%getval(quadpnt_loc)

      pos = getmeteopos()

      T_air = meteo4evap(pos)%T_air

      vals(8) = rho_air*C_air/resH()

      ! emissivity of the surface as in RNterm
      eps_s = min(0.9 + 0.18*vangen(pde(re_ord), layer, quadpnt_loc), 1.0_rkind)

      vals(9) = 4*eps_s*sigm*T2kelv(vals(7))**3

      vals(10) = vals(1) + vals(3) + vals(9)*(vals(7) - T_air)

      quadpnt_loc%column = 1

      quadpnt_loc%preproc = .true.

      h = pde(re_ord)%getval(quadpnt_loc)

      if (h < h_crit_high) then

        vals(6) = rain

      else

        vals(6) = 0

      end if

    end subroutine ebalance_node


    !> Heat flux through the boundary with the surface energy balance, a Robin condition
    !! (see fem_tools::add_robin_facet), inflow heat flux [W.m-2]:
    !!
    !!   q = G + rho_w c_w q_inf (T_air - T_s),   G = R - H + LE,
    !!
    !! The sensible heat H = alpha_H (T_s - T_air) and the linearised longwave emission
    !! R(T_s) = R(T_k) - alpha_LW (T_s - T_k), T_k the current iterate, are treated implicitly:
    !!
    !!   q = (alpha_r + alpha_H + alpha_LW) (T_air - T_s) + q_0,   q_0 = R(T_k) + LE + alpha_LW (T_k - T_air),
    !!
    !! at convergence (T_s = T_k) this is exactly G + rho_w c_w q_inf (T_air - T_s). Treating G as a known
    !! flux (lagged in T_s) made the Picard iteration unstable in 2D when the surface wets.
    !!
    !! the second term is the heat of the infiltrating rainfall q_inf [m.s-1] that enters at the air
    !! temperature (the convection term of the heat equation is in advective form and carries the
    !! infiltrating water at the surface temperature T_s, so this term is not counted twice).
    !! valarray = (alpha, u_ext, q_0) = (alpha_r + alpha_H + alpha_LW, T_air, q_0), alpha_r = rho_w c_w q_inf.
    !!
    !! The coefficients are the means of the nodal values over the boundary facet (bcpts), constant on
    !! the facet as the Robin facet integration requires. The terms are written into out/ebalance.out as
    !! integrals over the whole boundary with this condition (see ebalance_write).
    subroutine ebalance_flux(pde_loc, el_id, node_order, value, code, valarray, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use evapglob
      use evap_RE_constitutive
      
      !> pde object (heat equation)
      class(pde_str), intent(in) :: pde_loc
      !> element id
      integer(kind=ikind), intent(in)  :: el_id
      !> local order of the node in the element
      integer(kind=ikind), intent(in)  :: node_order
      !> external temperature (air temperature), as dummy_procs::robin_bc
      real(kind=rkind), intent(out), optional    :: value
      !> boundary type: 5 - Robin
      integer(kind=ikind), intent(out), optional :: code
      !> Robin coefficients: alpha [W.m-2.K-1], u_ext = T_air, q_0 = G [W.m-2]
      real(kind=rkind), dimension(:), intent(out), optional :: valarray
      !> boundary facet of the element (local orders of its nodes and the opposite vertex)
      type(bcpts_str), intent(in), optional :: bcpts
      
      integer(kind=ikind) :: i, pos, D
      real(kind=rkind) :: rain, T_air, alpha
      real(kind=rkind), dimension(10) :: vals, fvals
      type(integpnt_str) :: quadpnt_loc
      
      
      D = drutes_config%dimen

      if (present(code)) then

        code = 5

      end if

      if (.not. (present(value) .or. present(valarray))) RETURN

      pos = getmeteopos()

      T_air = meteo4evap(pos)%T_air

      if (present(value)) then

        value = T_air

      end if

      if (.not. present(valarray)) RETURN

      rain = rain_now()

      fvals = 0

      if (present(bcpts)) then

        do i=1, D

          call ebalance_node(el_id, bcpts%border(i), rain, vals)

          fvals = fvals + vals/D

        end do

      else

        call ebalance_node(el_id, node_order, rain, fvals)

      end if

      quadpnt_loc%column = 2

      quadpnt_loc%type_pnt = ndpt

      quadpnt_loc%order = elements%data(el_id, node_order)

      alpha = C_liq*dens_liquid(quadpnt_loc)*fvals(6)

      valarray = 0

      valarray(1) = alpha + fvals(8) + fvals(9)

      valarray(2) = T_air

      valarray(3) = fvals(10)

      if (present(bcpts)) then

        call ebalance_write(pde_loc, el_id, bcpts%extpt, fvals, alpha*(T_air - fvals(7)))

      end if
    
    end subroutine ebalance_flux


    !> out/ebalance.out: integrals over the boundary with the energy balance condition of
    !! R, H, LE, E, G, the rainfall heat rho_w c_w q_inf (T_air - T_s) and the total heat flux into
    !! the soil G + rainfall heat; sum over the boundary facets of the facet mean times the facet
    !! measure. Units: heat [W.m-2 . m^(D-1)], E [m.s-1 . m^(D-1)]; in 1D the facet measure is 1 and the
    !! integrals are the point values.
    !! The facet values are overwritten at each evaluation, a record is written at the first evaluation
    !! of an accepted time step and holds the values of the last evaluation of the previous step.
    subroutine ebalance_write(pde_loc, el_id, kk, fvals, qrain)
      use typy
      use globals
      use global_objs
      use pde_objs
      use printtools
      use geom_tools, only: facet_measure

      !> pde object (heat equation)
      class(pde_str), intent(in) :: pde_loc
      !> element id
      integer(kind=ikind), intent(in) :: el_id
      !> facet of the element (opposite local vertex kk)
      integer(kind=ikind), intent(in) :: kk
      !> facet means of R, H, LE, E, G, infiltrating rainfall, T_s
      real(kind=rkind), dimension(:), intent(in) :: fvals
      !> rainfall heat on the facet [W.m-2]
      real(kind=rkind), intent(in) :: qrain

      !> output file out/ebalance.out
      integer, save :: outfile
      !> time of the last evaluation
      real(kind=rkind), save :: time4write = -huge(1.0_rkind)
      !> index of a boundary facet with this condition, (element, facet), 0 elsewhere
      integer(kind=ikind), dimension(:,:), allocatable, save :: fidx
      !> facet values R, H, LE, E, G, rainfall heat, total heat; facet measures
      real(kind=rkind), dimension(:,:), allocatable, save :: facetvals
      real(kind=rkind), dimension(:), allocatable, save :: fmeasure

      integer(kind=ikind) :: e, k, m, nf, i, D
      integer :: ierr
      real(kind=rkind), dimension(7) :: integ


      D = drutes_config%dimen

      if (.not. allocated(fidx)) then

        allocate(fidx(elements%kolik, D+1))

        fidx = 0

        nf = 0

        do e=1, elements%kolik

          do k=1, D+1

            m = elements%bfaceid(e,k)

            if (m < lbound(pde_loc%bc,1) .or. m > ubound(pde_loc%bc,1)) cycle

            if (elements%bfacedup(e,k)) cycle

            if (pde_loc%bc(m)%code /= 3) cycle

            nf = nf + 1

            fidx(e,k) = nf

          end do

        end do

        allocate(facetvals(nf, 7))

        allocate(fmeasure(nf))

        facetvals = 0

        do e=1, elements%kolik

          do k=1, D+1

            if (fidx(e,k) > 0) fmeasure(fidx(e,k)) = facet_measure(e, k)

          end do

        end do

        open(newunit=outfile, file="out/ebalance.out", status="replace", action="write", iostat=ierr)

        if (ierr /=0) then

          print *, "error opening file out/ebalance.out"

          ERROR STOP

        end if

        call print_logo(outfile)

        write(unit=outfile, fmt=*) "#-----------------------------------------------------------------------------------------"

        write(unit=outfile, fmt=*) "# integrals over the boundary with the energy balance condition"

        write(unit=outfile, fmt=*) "# number of boundary facets:", nf, " boundary measure [m^(D-1)]:", sum(fmeasure)

        write(unit=outfile, fmt=*) "# heat [W.m-2 . m^(D-1)], E [m.s-1 . m^(D-1)], D = ", D, &
                                   "; mean = integral / boundary measure"

        write(unit=outfile, fmt=*) "# Q_rain = rho_w c_w q_inf (T_air - T_s), heat of the infiltrating rainfall"

        write(unit=outfile, fmt=*) "# Q_soil = G + Q_rain, total heat flux into the soil (positive = inflow)"

        write(unit=outfile, fmt=*) "#-----------------------------------------------------------------------------------------"

        write(unit=outfile, fmt=*) "#time      R      H      LE      E      G = R - H + LE      Q_rain      Q_soil"

        write(unit=outfile, fmt=*) "#- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -"

      end if

      ! a new accepted time step: write the integrals of the previous one
      ! (the tolerance skips the re-evaluation of the accepted step, femmat::bcflux_conservative,
      !  whose time differs from the step time by round-off)
      if (itcount == 1 .and. time > time4write + 100*epsilon(time)*abs(time) .and. &
          time4write > epsilon(time) .and. iter_succesfull) then

        do i=1, 7

          integ(i) = dot_product(fmeasure, facetvals(:,i))

        end do

        write(unit=outfile, fmt=*) time4write, integ

      end if

      if (fidx(el_id, kk) > 0) then

        facetvals(fidx(el_id, kk), 1:5) = fvals(1:5)

        facetvals(fidx(el_id, kk), 6) = qrain

        facetvals(fidx(el_id, kk), 7) = fvals(5) + qrain

        time4write = time

      end if

    end subroutine ebalance_write
    
    
    
    
    !> Derivative of the evaporation rate Eterm with respect to the pressure head, dE/dh [s-1].
    !!
    !!   E = (rho_sv(T_air) RH_air - rho_sv(T_s) RH_s(h)) / ((r_H + r_s(theta(h))) rho_w),   E <= 0,
    !!
    !!   dE/dh = - rho_sv(T_s) dRH_s/dh / ((r_H + r_s) rho_w) - E dr_s/dh / (r_H + r_s),
    !!
    !! with RH_s = exp(h M g/(R T)) (Kelvin), dRH_s/dh = RH_s M g/(R T) (0 for h >= 0), and
    !! r_s = 10 exp(C_r (theta_lim - theta)), dr_s/dh = -C_r r_s C(h), C(h) = dtheta/dh.
    !! dE/dh <= 0 (evaporation, negative inflow, grows with a wetter surface); 0 where E is clipped to 0.
    function Eterm_dh(quadpnt, layer) result(dEdh)
      use typy
      use global_objs
      use re_constitutive
      use evap_RE_constitutive
      use pde_objs
      use evapglob

      !> integration point (node) at the boundary
      type(integpnt_str), intent(in) :: quadpnt
      !> material id
      integer(kind=ikind), intent(in) :: layer
      !> dE/dh [s-1]
      real(kind=rkind) :: dEdh

      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: E, theta, rs, rH, T, h, dRH, drs, C


      E = Eterm(quadpnt, layer)

      if (E >= 0) then

        dEdh = 0

        RETURN

      end if

      quadpnt_loc = quadpnt

      quadpnt_loc%preproc = .true.

      theta = vangen(pde(re_ord), layer, quadpnt_loc)

      rs = 10*exp(surf_resis%Cr*(surf_resis%th_lim - theta))

      rH = resH()

      T = T2kelv(pde(heat_ord)%getval(quadpnt_loc))

      h = pde(re_ord)%getval(quadpnt_loc)

      if (h >= 0) then

        dRH = 0

      else

        dRH = relhumid(quadpnt_loc)*MolWat*gravity/(R_gas*T)

      end if

      C = vangen_elast(pde(re_ord), layer, quadpnt_loc)

      drs = -surf_resis%Cr*rs*C

      dEdh = -dens_satvap(quadpnt_loc)*dRH/((rH + rs)*dens_liquid(quadpnt_loc)) - E*drs/(rH + rs)

    end function Eterm_dh


    !> Water flux through the atmospheric boundary of REevap, a Robin condition in the total head H
    !! (see fem_tools::add_robin_facet), inflow flux [m.s-1]:
    !!
    !!   q = q_inf + E(h),   E(h) ~ E(h_k) + dE/dh (h - h_k) = E(h_k) + alpha_E (H_k - H),
    !!
    !! alpha_E = -dE/dh >= 0 (Eterm_dh), h_k, H_k the current iterate; valarray = (alpha, u_ext, q_0) =
    !! (alpha_E, H_k, q_inf + E(h_k)). At convergence the flux is exactly q_inf + E(h). The evaporation
    !! decreases smoothly as the surface dries (surface resistance r_s(theta), Kelvin humidity RH_s(h)), no
    !! cut-off (h_crit_low) is used; E is the same as in the heat balance (ebalance_flux, LE).
    !! The rainfall q_inf infiltrates unless the surface was ponded at the previous time level
    !! (h >= h_crit_high).
    !! The coefficients are the means of the nodal values over the boundary facet (bcpts).
    subroutine evaporation_bcflux(pde_loc, el_id, node_order, value, code, valarray, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use evap_RE_constitutive
      use evapglob
      use re_globals
      
      !> pde object (Richards equation, total head)
      class(pde_str), intent(in) :: pde_loc
      !> element id
      integer(kind=ikind), intent(in)  :: el_id
      !> local order of the node in the element
      integer(kind=ikind), intent(in)  :: node_order
      !> inflow flux at the current iterate q_inf + E(h_k) [m.s-1]
      real(kind=rkind), intent(out), optional    :: value
      !> boundary type: 5 - Robin
      integer(kind=ikind), intent(out), optional :: code
      !> Robin coefficients: alpha_E [s-1], u_ext = H_k [m], q_0 = q_inf + E(h_k) [m.s-1]
      real(kind=rkind), dimension(:), intent(out), optional :: valarray
      !> boundary facet of the element (local orders of its nodes and the opposite vertex)
      type(bcpts_str), intent(in), optional :: bcpts
      
      integer(kind=ikind) :: layer, i, D, nn
      integer(kind=ikind), dimension(3) :: nds
      real(kind=rkind) :: rain, h, alpha, uext, q0
      type(integpnt_str) :: quadpnt_loc


      if (present(code)) then

        code = 5

      end if

      if (.not. (present(value) .or. present(valarray))) RETURN

      D = drutes_config%dimen

      layer = elements%material(el_id)

      if (present(bcpts) .and. present(valarray)) then

        nn = D

        nds(1:D) = bcpts%border(1:D)

      else

        nn = 1

        nds(1) = node_order

      end if

      rain = rain_now()

      alpha = 0

      uext = 0

      q0 = 0

      do i=1, nn

        quadpnt_loc%type_pnt = ndpt

        quadpnt_loc%order = elements%data(el_id, nds(i))

        ! ponding at the previous time level: no infiltration of the rainfall
        quadpnt_loc%column = 1

        quadpnt_loc%preproc = .true.

        h = pde_loc%getval(quadpnt_loc)

        if (h < h_crit_high) then

          q0 = q0 + rain/nn

        end if

        ! evaporation at the current iterate
        quadpnt_loc%column = 2

        q0 = q0 + Eterm(quadpnt_loc, layer)/nn

        alpha = alpha + max(-Eterm_dh(quadpnt_loc, layer), 0.0_rkind)/nn

        quadpnt_loc%preproc = .false.

        uext = uext + pde_loc%getval(quadpnt_loc)/nn

      end do

      if (present(value)) then

        value = q0

      end if

      if (present(valarray)) then

        valarray = 0

        valarray(1) = alpha

        valarray(2) = uext

        valarray(3) = q0

      end if
      
    end subroutine evaporation_bcflux
    
    function albedo_fnc(quadpnt, layer) result(val)
      use typy
      use global_objs
      use evapglob
      use pde_objs
      use globals
      use re_constitutive
      
      type(integpnt_str), intent(in) :: quadpnt
      integer(kind=ikind), intent(in) :: layer
      real(kind=rkind) :: val
      
      integer(kind=ikind) :: i
      real(kind=rkind) :: theta
      
      
      select case(albedo_conf%method)
        case(1)
          do i=albedo_conf%datapos, ubound(albedo_conf%albdat,1) - 1
            if (time >= albedo_conf%albdat(i,1) .and. time < albedo_conf%albdat(i+1,1)) then
              val = albedo_conf%albdat(i,2)
              albedo_conf%datapos = i
              EXIT
            else if ( i == ubound(albedo_conf%albdat,1) - 1 .and. time >= albedo_conf%albdat(i+1,1)) then
              val = albedo_conf%albdat(i+1,2)
              EXIT
            end if
          end do
        case(2)
          theta = vangen(pde(re_ord), layer, quadpnt)
          if (theta < albedo_conf%theta_min) val = albedo_conf%albd_max
          if (theta >= albedo_conf%theta_max) val = albedo_conf%albd_min
          if (theta >=  albedo_conf%theta_min .and. theta < albedo_conf%theta_max) val = albedo_conf%A - theta
        end select
        
        
      
    
    end function albedo_fnc


end module evapbc4heat

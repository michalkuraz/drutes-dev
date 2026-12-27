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

!> \file ADE_pointers.f90
!! \brief Sets pde pointers to ADE functions
!<


module ADE_pointers
  use pde_objs, only: robin_bc_code
  use dummy_procs, only: robin_bc
  use typy
  public :: ADE
  public :: ADEkinsorb
  
  public :: ADE_processes
  private :: ade_nonlinear
  
  contains
  
    subroutine ADE_processes(processes)
      use typy
      use readtools
      use ADE_globals
      use ADE_solprops
      use core_tools
      use globals
      
      use freeze_globs, only: frz_name
      use freeze_pointers, only: freeze_processes
      
      integer(kind=ikind), intent(out) :: processes
      integer :: adeconf, ierr
      real(kind=rkind), dimension(:), allocatable :: tmp_array
      integer(kind=ikind) :: i, D, itmp
      character(len=4096) :: msg
      character(len=6) :: flowch
      character(len=256) :: line
      real(kind=rkind), dimension(2) :: dens
      !> number of the equations of the freeze model
      integer(kind=ikind) :: nflow
      
      D = drutes_config%dimen
      
      open(newunit=adeconf, file="drutes.conf/ADE/ADE.conf", status="old", action="read", iostat=ierr)
      
      if (ierr /= 0) then
        call write_log("Unable to open drutes.conf/ADE/ADE.conf, exiting....")
        ERROR STOP
      end if

      ! coupling with the water flow: n (convection in this file), y or RE (Richards equation), REevap (Richards
      ! equation with vapor, heat transport and evaporation, Noborio et al. (1996) solute effects), freeze or LTNE
      ! (water and heat flow in a freezing soil, drutes.conf/freeze/)
      call fileread(flowch, adeconf, options=(/"n     ", "y     ", "RE    ", "REevap", "freeze", "LTNE  "/), &
           errmsg="ADE.conf: coupling with the water flow, allowed values n, y (= RE), RE, REevap, freeze, LTNE")

      select case(cut(flowch))

        case("n")

          ade_flow = "none"

        case("y", "RE")

          ade_flow = "RE"

        case("REevap")

          ade_flow = "REevap"

          ! the readers of the Richards and heat equations take the atmospheric data from drutes.conf/evaporation/
          with_evaporation = .true.

        case("freeze", "LTNE")

          ade_flow = cut(flowch)

      end select

      use_richards = (ade_flow /= "none")
      
      allocate(adepar(maxval(elements%material)))
      
      if (.not. use_richards) then
         allocate(tmp_array(D+1))
         do i=1, maxval(elements%material)
           call fileread(tmp_array, adeconf, errmsg="Convection and water content has to be defined for each layer.", &
                        checklen=.true.)
           adepar(i)%convection(1:D) = tmp_array(1:D)
           adepar(i)%water_cont = tmp_array(D+1)
         end do
      end if
      
      if (use_richards) then
        write(unit=msg, fmt=*) "HINT1: Have you commented out all lines with convection values? ", &
        "Since the convection is computed from the Richards equation."
      else
        write(unit=msg, fmt=*) "Is the number of lines with convection definition corresponding & 
          with the number of layers?"
      end if
      
      call fileread(use_sorption, adeconf, errmsg=msg)
      
      if (use_sorption) then
        call fileread(no_solids, adeconf, ranges=(/1_ikind, huge(1_ikind)/))
      else
        no_solids = 0

        ! the line with the number of solids may stay in the file also without sorption: skip it
        call comment(adeconf)

        read(unit=adeconf, fmt="(a)", iostat=ierr) line

        if (ierr == 0) then

          read(unit=line, fmt=*, iostat=ierr) itmp

          if (ierr /= 0) backspace(adeconf)

        end if

      end if

      ! density dependent flow (optional line, default n): rho = rho_0 (1 + eta c), Boussinesq approximation
      call fileread(density_on, adeconf, noexit=.true., defaultval=.false.)

      if (density_on) then

        if (.not. use_richards) then

          call file_error(adeconf, "ADE.conf: the density dependent flow needs the coupling with the water flow")

        end if

        call fileread(dens, adeconf, checklen=.true., &
             errmsg="ADE.conf: density dependent flow, define eta [1/concentration unit] and c_sea, the concentration &
             &of the saline water at the hydrostatic saline boundary of the Richards equation (type 11)")

        dens_eta = dens(1)

        dens_csea = dens(2)

      end if

      close(adeconf)

      processes =  no_solids + 1

      select case(ade_flow)

        case("RE")

          processes = processes + 1

        case("REevap")

          ! water and heat
          processes = processes + 2

        case("freeze", "LTNE")

          ! water and heat (freeze), water, heat of the liquid and heat of the solid (LTNE), the freeze model
          ! sets the process numbers wat, heat_proc and heat_solid (freeze_read::read_frrate)
          frz_name = ade_flow

          call freeze_processes(nflow)

          processes = processes + nflow

      end select
      
      
    end subroutine ADE_processes
    
    
  
    subroutine ADE()
      use typy
      use globals
      use global_objs
      use pde_objs
      use ADE_fnc
      use ADE_reader
      use ADE_globals
      use RE_pointers
      use re_constitutive
      use ADE_solprops
      use ADE_coupling
      use evappointers
      use evapglob
      use evap_RE_constitutive
      use evap_heat_constitutive
      use dummy_procs, only: dummy_vector
      use freeze_globs, only: wat, heat_proc, freeze_par, frz_salt_ord, frz_tfsalt, frz_dtfsalt_dc, frz_dens_ord, &
                              frz_dens_eta
      use freeze_pointers, only: frz_pointers
      use freeze_fnc, only: all_fluxes, capacityhc, capacityTc, diffhc, diffTc, frz_buoyancy, frz_buoyancy_heat
      use freeze_helper, only: thetal
      use ADE_frzsalt
      use stabilization, only: stab_config
      
      integer(kind=ikind) :: i
      real(kind=rkind) :: r
      
      select case(ade_flow)

        case("RE")

          adepos = 2

        case("REevap")

          adepos = 3

        case("freeze")

          adepos = 3

        case("LTNE")

          adepos = 4

        case default

          adepos = 1

      end select

      
      
      call ADE_read(pde(adepos))
 
 
      pde(adepos)%pde_fnc(adepos)%dispersion => ADEdispersion
      
      pde(adepos)%pde_fnc(adepos)%convection => ADE_convection

      pde(adepos)%pde_fnc(adepos)%elasticity => ADE_tder_coef
      
      pde(adepos)%mass(1)%val => ADE_mass

      pde(adepos)%pde_fnc(adepos)%reaction => ADE_reaction
            
      pde(adepos)%pde_fnc(adepos)%zerord => ADE_zerorder

	  
      do i=lbound(pde(adepos)%bc,1), ubound(pde(adepos)%bc,1)
        select case(pde(adepos)%bc(i)%code)
          case(robin_bc_code)
            pde(adepos)%bc(i)%value_fnc => robin_bc
          case(0)
            pde(adepos)%bc(i)%value_fnc => re_null_bc
          case(1)
            pde(adepos)%bc(i)%value_fnc => ADE_dirichlet
          case(2)
            pde(adepos)%bc(i)%value_fnc => ADE_neumann
          case(ade_solflux_code, ade_cin_code)
            ! prescribed solute flux (Robin/Cauchy), integrated over the boundary facets
            pde(adepos)%bc(i)%value_fnc => ADE_robin
            pde(adepos)%bc(i)%robin = .true.
        end select
      end do    
	
      pde(adepos)%flux => ADE_flux

      ! advective form (no coupling or RE), the conservative forms (REevap, freeze, LTNE) switch it off below
      pde(adepos)%advective_bcflux = .true.
      
      pde(adepos)%initcond => ADE_icond

      
      select case(ade_flow)

        case("RE")

          call REstdH(pde(1))

          pde(adepos)%carrier_proc = 1

        case("REevap")

          ! water (process 1) and heat (process 2) with evaporation, the solute in the liquid is process 3
          call REevap_linker()

        case("freeze", "LTNE")

          ! water and heat flow in a freezing soil (processes 1 - 2, LTNE 1 - 3), the solute is the next process
          call frz_pointers()

          ! the solute moves with the liquid water in the unfrozen water content
          ade_liqflux => all_fluxes

          ade_thetafnc => thetal

          ade_watpos = wat

          allocate(ade_ths(ubound(freeze_par,1)))

          ade_ths = freeze_par(:)%ths

          ! conservative form solved after the water and heat flow (staged): the freezing water leaves the solute
          ! in the liquid, d(theta_l c)/dt = theta_l^n dc/dt + c (theta_l - theta_l^n)/dt, theta_l known
          ade_conservative = .true.

          pde(adepos)%advective_bcflux = .false.

          pde(adepos)%pde_fnc(adepos)%convection => dummy_vector

          pde(adepos)%pde_fnc(adepos)%cons_convect => ADE_convection

          pde(adepos)%pde_fnc(adepos)%elasticity => ADE_tder_cons

          pde(adepos)%pde_fnc(adepos)%reaction => ADE_reaction_cons
          
          ! freezing point depression by the solute, drutes.conf/ADE/freeze_solute.conf
          call frzsalt_read()
          
          if (frzsalt_mode > 0) then
          
            ! the freezing temperature T_f(c) enters h_l, theta_l, theta_i and the latent heat: the water flow gets
            ! the capacity d(theta_l + rho_i/rho_l theta_i)/dc and the liquid flux the term -K dh_l/dc grad c,
            ! the heat equation the capacity dE/dc and the advection of the sensible heat by this flux;
            ! d(theta_l c)/dt of the transport stays exact with theta_l of the current Picard iterate
            call frzsalt_set(adepos)
            
            frz_salt_ord = adepos
            
            frz_tfsalt => frzsalt_tf
            
            frz_dtfsalt_dc => frzsalt_dtf_dc
            
            pde(wat)%pde_fnc(adepos)%elasticity => capacityhc
            
            pde(wat)%pde_fnc(adepos)%dispersion => diffhc
            
            pde(heat_proc)%pde_fnc(adepos)%elasticity => capacityTc
            
            pde(heat_proc)%pde_fnc(adepos)%dispersion => diffTc
            
            ! the storage theta_l c linearized in h_w, T and c (see ADE_frzsalt), the remainder in the zero order term
            pde(adepos)%pde_fnc(adepos)%elasticity => frzade_cap_cc
            
            pde(adepos)%pde_fnc(wat)%elasticity => frzade_cap_ch
            
            pde(adepos)%pde_fnc(heat_proc)%elasticity => frzade_cap_ct
            
            pde(adepos)%pde_fnc(adepos)%reaction => ADE_reaction
            
            pde(adepos)%pde_fnc(adepos)%zerord => frzade_zerord
            
          end if
          
          if (density_on) then
          
            ! density dependent flow of the liquid water, rho = rho_0 (1 + eta c): buoyancy div(w c) in the water flow
            ! and the advection of the sensible heat by w c, the term w c is a part of the liquid flux (all_fluxes)
            frz_dens_ord = adepos
            
            frz_dens_eta = dens_eta
            
            pde(wat)%pde_fnc(adepos)%cons_convect => frz_buoyancy
            
            pde(heat_proc)%pde_fnc(adepos)%cons_convect => frz_buoyancy_heat
            
          end if

      end select

      if (use_richards) then

        solute_ord = adepos

      end if

      if (ade_flow == "REevap") then

        ! Noborio et al. (1996): osmotic and surface tension liquid flux, water activity in the vapor density,
        ! viscosity and heat capacity of the solution
        noborio_on = .true.

        sp_heat_ord = heat_ord

        call noborio_read()

        pde(re_ord)%pde_fnc(adepos)%dispersion => REdiffhc

        pde(re_ord)%pde_fnc(adepos)%elasticity => REcapacityhc

        pde(heat_ord)%pde_fnc(adepos)%dispersion => heatdiffTc

        pde(heat_ord)%pde_fnc(adepos)%elasticity => heatcap_Tc

        ! the solute moves with the liquid water only, reflected by the solute films: (1 - sigma) q_l
        ! (Kedem and Katchalsky, Bresler 1973)
        ade_liqflux => darcy4solute

        ! conservative form: the liquid water evaporating inside the soil leaves the solute behind
        ade_conservative = .true.

        pde(adepos)%advective_bcflux = .false.

        pde(adepos)%pde_fnc(adepos)%convection => dummy_vector

        pde(adepos)%pde_fnc(adepos)%cons_convect => ADE_convection

        pde(adepos)%pde_fnc(re_ord)%elasticity => ADE_cons_cap_ch

        pde(adepos)%pde_fnc(adepos)%zerord => ADE_cons_zerord

        pde(adepos)%pde_fnc(adepos)%elasticity => ADE_tder_cons

      end if

      if (density_on .and. (ade_flow == "RE" .or. ade_flow == "REevap")) then

        ! buoyancy -div(w c), w = -eta K e_z, in the Richards equation
        pde(1)%pde_fnc(adepos)%cons_convect => REbuoyancy

        ! REevap: the buoyancy is a part of the liquid flux (evap_RE_constitutive::darcy4liq)
        if (ade_flow == "RE") pde(1)%flux => ADE_RE_densflux

      end if

      do i=lbound(pde(1)%bc,1), ubound(pde(1)%bc,1)

        ! the saline boundary of the Richards equation (RE and REevap, the water flow is process 1)
        if (ade_flow /= "RE" .and. ade_flow /= "REevap") EXIT

        if (pde(1)%bc(i)%code == re_saline_code) then

          if (.not. density_on) then

            print *, "ERROR: the hydrostatic saline boundary of the Richards equation (type 11) needs the density &
                     &dependent flow, see drutes.conf/ADE/ADE.conf"

            ERROR STOP

          end if

          pde(1)%bc(i)%value_fnc => re_saline_bc

        end if

      end do


      if (use_sorption) then 
        call ADEkinsorb(adepos,no_solids+adepos)
      end if 


      if (ade_flow == "REevap" .or. density_on .or. frzsalt_mode > 0) then

        ! two way coupling (Noborio et al. (1996) solute effects, the density dependent flow or the freezing point
        ! depression by the solute): the water flow, heat and solute transport are solved together (monolithic
        ! Picard iteration)
        pde_common%nonlinear = .true.

      else if (use_richards) then

        ! one way coupling: the Richards equation (freeze: water and heat) is solved first (stage 1), then the
        ! transport on the converged flow field (stage 2, solute in liquid and the kinetic sorption processes)
        allocate(pde_common%stage(ubound(pde,1)))

        pde_common%stage = 2

        ! the flow equations (RE: 1, freeze: water and heat, LTNE: water, heat of the liquid and of the solid)
        pde_common%stage(1:adepos-1) = 1

        allocate(pde_common%stage_nonlinear(2))

        pde_common%stage_nonlinear(1) = .true.

        pde_common%stage_nonlinear(2) = ade_nonlinear()

      else

        pde_common%nonlinear = ade_nonlinear()

      end if

      ! optional SUPG / shock capturing of the solute transport (femtools/stabilization.f90)
      call stab_config(pde(adepos), "drutes.conf/ADE/stabilization.conf")
      
    
    end subroutine ADE


    !> .true. if the transport equations are nonlinear in the concentrations (for a given flow field):
    !! nonlinear sorption isotherms or reactions of order other than 0 and 1
    function ade_nonlinear() result(nonlin)
      use typy
      use ADE_globals

      logical :: nonlin

      integer(kind=ikind) :: i, j, k


      nonlin = .false.

      do i=1, ubound(adepar,1)

        do k=1, ubound(adepar(i)%orders,1)

          if (abs(adepar(i)%orders(k)) > 100*epsilon(1.0_rkind) .and. &
              abs(adepar(i)%orders(k) - 1.0_rkind) > 100*epsilon(1.0_rkind)) then

            nonlin = .true.

          end if

        end do

      end do

      if (use_sorption .and. allocated(sorption)) then

        do i=1, ubound(sorption,1)

          do j=1, ubound(sorption,2)

            select case(sorption(i,j)%name)

              case("langmu")

                nonlin = .true.

              case("freund")

                if (abs(sorption(i,j)%third - 1.0_rkind) > 10*epsilon(1.0_rkind)) nonlin = .true.

            end select

          end do

        end do

      end if


    end function ade_nonlinear
    
    subroutine ADEkinsorb(lb, tb)
      use typy
      use globals
      use global_objs
      use pde_objs
      use ADE_fnc
      use ADE_reader
!       use debug_tools
      !>lb = low bound of pde, tp = top bound of pde to deal with
      integer(kind=ikind), intent(in) :: lb, tb
      integer(kind=ikind) :: i, j
      
      
      call ADEcs_read(lb, tb)
      
      do i=lb+1, tb
      
        pde(i)%pde_fnc(i)%elasticity => ADE_tder_cscs
      
        pde(lb)%pde_fnc(i)%elasticity => ADE_tder_cscl
      
        pde(i)%pde_fnc(lb)%reaction => ADE_cscl_react
      
        pde(i)%pde_fnc(i)%reaction => ADE_cscs_react
      
        allocate(pde(i)%bc(lbound(pde(lb)%bc,1) : (ubound(pde(lb)%bc,1) )  ))
        
        
        do j=lbound(pde(i)%bc,1), ubound(pde(i)%bc,1)
          pde(i)%bc(j)%code = 0
          pde(i)%bc(j)%value_fnc => ADE_null_bc
        end do 
      
        pde(i)%initcond => ADEcs_icond

        ! the sorbed concentration has no configuration file of its own: Picard tolerance of the liquid phase
        pde(i)%picard_tol = pde(lb)%picard_tol

      end do

    
    end subroutine ADEkinsorb
    
      
  

end module ADE_pointers

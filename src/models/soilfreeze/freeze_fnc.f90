module freeze_fnc
  use pde_objs
  use typy
  use freeze_globs
  use debug_tools
  use freeze_helper
  
  public :: capacityhh,  diffhh, diffhT, Dirichlet_mass_bc
  public :: capacityTT, capacityTh, diffTT, convectTT, thermal_k, heat_flux_freeze
  public :: Dirichlet_Neumann_switch_bc, infiltration_bc
  public :: capacityTsTs, thermal_p, diffTsTs, heat_flux_s_LTNE
  public :: T_m, qsl_neg, qsl_pos
  public :: dCpdhw, dCpdT, dCpdhl, diffTh
  public :: freeze_wat_storage, freeze_energy, zerord_mixed_wat, zerord_mixed_heat
  public :: dthetal_dc, capacityhc, capacityTc, diffhc, diffTc, frz_buoyancy, frz_buoyancy_heat
        
      
  
  contains
  
    !> Ice over time for pressure head terms
    function dice_dhw(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
    
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val, C_hl, C_hw

      C_hw = vangen_elast_fr(pde(wat), layer, quadpnt)
      C_hl = capacity_l(layer, quadpnt)
      val = C_hw-C_hl

    end function dice_dhw
    
    function dice_dT(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
    
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> water capacity of liquid water
      real(kind=rkind) :: C_hl
      !> temperature in K
      real(kind=rkind) :: temp_K
      
      C_hl = capacity_l(layer, quadpnt)
      temp_K = temp_qp(quadpnt)
      val = -C_hl*dhldT(temp_K, T_fr(pde(wat), layer, quadpnt))
    end function dice_dT
    !> Capacity term due to pressure head for flow model
    !> so pde(wat)
    function capacityhh(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> water caoacity of total water content
      real(kind = rkind) ::C_hw
      integer(kind=ikind):: edge_id, kolik

      C_hw = vangen_elast_fr(pde(wat), layer, quadpnt)

      select case (frz_model)
        case (frz_lte)
          val = C_hw+dice_dhw(pde_loc, layer, quadpnt)*(rho_ice/rho_wat(quadpnt)-1)
         case (frz_ltne)
           val = C_hw+dice_dhw(pde_loc, layer, quadpnt)*(rho_ice/rho_wat(quadpnt)-1)
         case (frz_icene)
         ! C_hl here
           val = C_hw
        case default
          print *, "procedure called when unexpected problem name"
          print *, "exited from freeze_fnc::capacityhh"
          error stop
      end select
      
      
!             
!       kolik = elements%kolik
!       
!       if(quadpnt%element == kolik) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(wat)%bc(edge_id)%code == 3 .or. pde(wat)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
! 
!       if(quadpnt%element == 1) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(wat)%bc(edge_id)%code == 3 .or. pde(wat)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
      
      
    end function capacityhh
                 
    !> Capacity term due to temperature for flow model
    !> so pde(wat)
    function capacityhT(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
    
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      integer(kind=ikind):: edge_id, kolik
    

      select case (frz_model)
        case (frz_lte)
          val = (rho_ice/rho_wat(quadpnt)-1)*dice_dT(pde_loc, layer, quadpnt)       
        case (frz_ltne)
            val = (rho_ice/rho_wat(quadpnt)-1)*dice_dT(pde_loc, layer, quadpnt)         
        case (frz_icene)
           val = 0
        case default
          print *, "procedure called when unexpected problem name"
          print *, "exited from freeze_fnc::capacityhT"
          error stop
      end select
            kolik = elements%kolik
      
!       if(quadpnt%element == kolik) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(wat)%bc(edge_id)%code == 3 .or. pde(wat)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
! 
!       if(quadpnt%element == 1) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(wat)%bc(edge_id)%code == 3 .or. pde(wat)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
    end function capacityhT

    function capacityhice (pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      
      val = rho_ice/rho_wat(quadpnt)
    end function capacityhice 
    !> diffusion due to pressure head for flow model
    !> so pde(wat)
    subroutine diffhh(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      !> temperature in K
      real(kind=rkind) :: temp_K
      !> viscosity at given temperature
      real(kind=rkind):: u_temp
      
      temp_K = temp_qp(quadpnt)
      if(temp_K < 263.15) then
        ! formulation only valid until supercool temperature of -10 deg C
        u_temp=exp(ul_a+ul_b/(ul_c+263.15))/1000_rkind
      else
        u_temp=exp(ul_a+ul_b/(ul_c+temp_K))/1000_rkind
      end if 
      if (present(tensor)) then
        if(present(quadpnt)) then 
          select case (frz_model)
            case (frz_lte, frz_ltne)
              tensor = kl_rel(layer, quadpnt)*freeze_par(layer)%Ks
            case(frz_icene)
              call mualem_fr(pde(wat), layer, quadpnt, tensor = tensor)
            end select
          if(isnan(tensor(1,1))) then
           print*, hl(pde(wat), layer, quadpnt)
           print*, "Q reduction", Q_reduction(layer, quadpnt)
           call wait()
          end if
          tensor = 10**(-Omega*Q_reduction(layer, quadpnt))*tensor*ul_20/u_temp
        end if
        if (present(x)) then
          print*, "quadpnt required"
          print *, "exited from diffhh::freeze_fnc"
          ERROR STOP
        end if
      else
        print *, "ERROR! output tensor undefined, exited from freeze_fnc::diffhh"
      end if
     
    end subroutine diffhh
    
    !> water flow: diffusion due to temperature for flow model
    !> so pde(wat)
    subroutine diffhT(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      !> Hydraulic conductivities
      real(kind=rkind), dimension(3,3) :: Klh, Klt
      integer(kind=ikind) :: D, i,j
      !> temperature in K
      real(kind=rkind) :: temp_K
      !> viscosity at given temperature
      real(kind=rkind):: u_temp
        
      temp_K = temp_qp(quadpnt)
      
      if(temp_K < 263.15) then
       ! formulation only valid until supercool temperature of -10 deg C
        u_temp=exp(ul_a+ul_b/(ul_c+263.15))/1000_rkind
      else
        u_temp=exp(ul_a+ul_b/(ul_c+temp_K))/1000_rkind
      end if 
  
      D = drutes_config%dimen

      if (present(tensor)) then
        if (present(quadpnt)) then
          call Kliquid_temp(pde(wat), layer, quadpnt, tensor = Klt(1:D, 1:D))

          select case (frz_model)
            case (frz_lte, frz_ltne)
              Klh(1:D, 1:D) = kl_rel(layer, quadpnt)*freeze_par(layer)%Ks
              Klh(1:D,1:D) = 10**(-Omega*Q_reduction(layer, quadpnt))*Klh(1:D, 1:D)*ul_20/u_temp
              tensor = (Klt(1:D, 1:D)*ul_20/u_temp + dhldT(temp_K, T_fr(pde(wat), layer, quadpnt))*Klh(1:D,1:D))
            case (frz_icene)
                tensor = Klt(1:D, 1:D)*ul_20/u_temp
            case default
                print *, "procedure called when unexpected problem name"
                print *, "exited from freeze_fnc::diffhT"
                error stop
          end select

        end if
      else
         print *, "ERROR! output tensor undefined, exited from freeze_fnc::diffhT"
      end if   
    end subroutine diffhT
    
    
    !> heat: pde(heat_proc)
    
        
    function dCpdhw(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> capacities
      real(kind = rkind) :: C_hw, C_hl
      

        C_hw = vangen_elast_fr(pde(wat), layer, quadpnt)
        C_hl =  capacity_l(layer, quadpnt)
        val = freeze_par(layer)%Cl*rho_wat(quadpnt)*C_hl
        val = val+freeze_par(layer)%Ci*rho_ice*(C_hw-C_hl)
        val = val -freeze_par(layer)%Ca*rho_air*C_hw 


    end function dCpdhw
            
    function dCpdhl(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> capacities
      real(kind = rkind) :: C_hl
      

        C_hl = vangen_elast_fr(pde(wat), layer, quadpnt)
        val = (freeze_par(layer)%Cl*rho_wat(quadpnt)-freeze_par(layer)%Ca*rho_air)*C_hl
    end function dCpdhl
        
    function dCpdT(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> total water capacity
      real(kind = rkind) :: C_hl
      !> temperature in K
      real(kind = rkind) :: temp_K
      
      temp_K = temp_qp(quadpnt)
      C_hl =  capacity_l(layer, quadpnt)
      val = freeze_par(layer)%Cl*rho_wat(quadpnt)
      val = (val-freeze_par(layer)%Ci*rho_ice)*C_hl*dhldT(temp_K, T_fr(pde(wat), layer, quadpnt))
        
    end function dCpdT
    !> Capacity term due to pressure head for heat flow model

    function capacityTh(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> total differential of heat capacities over dhw
      real(kind=rkind) :: dcpdhw_val,dcpdhl_val
      !> temperature in K
      real(kind = rkind):: temp_K
      integer(kind = ikind):: kolik, edge_id
      
      temp_K = temp_qp(quadpnt)

      select case (frz_model)
        case (frz_lte)
          val = -dice_dhw(pde_loc, layer, quadpnt)*Lf*rho_ice
          dcpdhw_val = dCpdhw(pde_loc, layer, quadpnt)
          val = val+(temp_K - T_ref)*dcpdhw_val     
        case (frz_ltne)
          val = -dice_dhw(pde_loc, layer, quadpnt)*Lf*rho_ice
          dcpdhw_val = dCpdhw(pde_loc, layer, quadpnt)
          val = val+(temp_K - T_ref)*dcpdhw_val 
        case (frz_icene)
          dcpdhl_val = dCpdhl(pde_loc, layer, quadpnt)
          val = (temp_K - T_ref)*dcpdhl_val 
        case default
        print *, "procedure called when unexpected problem name"
        print *, "exited from freeze_fnc::capacityTh"
        error stop
     end select
     
!       kolik = elements%kolik
!       
!       if(quadpnt%element == kolik) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(heat_proc)%bc(edge_id)%code == 3 .or. pde(heat_proc)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
! 
!       if(quadpnt%element == 1) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(heat_proc)%bc(edge_id)%code == 3 .or. pde(heat_proc)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
      
      
     end function capacityTh
    
    
    !> Capacity term due to temperature for heat flow model

    function capacityTT(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> temperature in K
      real(kind=rkind) temp_K
      !> volumetric content of soil matrix
      real(kind=rkind) :: vol_soil
      !> volumetric content of air 
      real(kind=rkind):: th_air
      !> volumetric content of ice 
      real(kind=rkind)::thice
      !> heat capacity of the porous medium
      real(kind=rkind):: C_p
      !> density of the porous medium
      real(kind=rkind):: dens_p
      !> total volumetric content (LTNE)
      real(kind=rkind)::thtot
      !> saturated water content
      real(kind=rkind)::ths
      !> volumetric liquid water content
      real(kind=rkind)::theta
      !> water demsity
      real(kind=rkind) :: wat_dens, C_hl
      integer(kind = ikind) :: kolik, edge_id

      thice = thetai(pde(wat), layer, quadpnt)
      
      select case (frz_model)
        case (frz_lte, frz_ltne)
          theta = thetal(pde(wat), layer, quadpnt)
        case(frz_icene)
          theta = vangen_fr(pde(wat), layer, quadpnt)
      end select 
      ths = thetas(pde(wat), layer, quadpnt)
      wat_dens = rho_wat(quadpnt)
      vol_soil = 1_rkind - ths
      th_air = ths- thice-theta 
      
      if(th_air < 0) then
        th_air = 0
      end if
      temp_K = temp_qp(quadpnt)
      select case (frz_model)
        case (frz_ltne)
            if(air) then
                C_P = wat_dens*freeze_par(layer)%Cl*theta&
                +rho_air*freeze_par(layer)%Ca*th_air&
                +freeze_par(layer)%Ci*thice*rho_ice
            else
                C_P = wat_dens*freeze_par(layer)%Cl*theta&
                +freeze_par(layer)%Ci*thice*rho_ice
            end if
            val = C_P    
            val = val + (temp_K - T_ref)*dCpdT(pde_loc, layer, quadpnt)
            val = val- dice_dT(pde_loc, layer, quadpnt)*Lf*rho_ice
        case(frz_lte)
          val =  freeze_par(layer)%Cl*wat_dens*theta
          select case (freeze_par(layer)%mat_id)
          case (mat_soil)
            val = val + freeze_par(layer)%Cs*rho_soil*vol_soil + freeze_par(layer)%Ca*rho_air*th_air
            val = freeze_par(layer)%Ci*rho_ice*thice + val 
          case (mat_snow)
            val = val + freeze_par(layer)%Ca*rho_air*th_air + freeze_par(layer)%Ci*rho_ice*(thice)
          end select
          val = val + (temp_K - T_ref)*dCpdT(pde_loc, layer, quadpnt)
          C_hl = capacity_l(layer, quadpnt)
          val = val - dice_dT(pde_loc, layer, quadpnt)*Lf*rho_ice

        case(frz_icene)
          val =  freeze_par(layer)%Cl*wat_dens*theta
          select case (freeze_par(layer)%mat_id)
          case (mat_soil)
            val = val + freeze_par(layer)%Cs*rho_soil*vol_soil + freeze_par(layer)%Ca*rho_air*th_air
            val = freeze_par(layer)%Ci*rho_ice*thice + val 
          case (mat_snow)
            val = val + freeze_par(layer)%Ca*rho_air*th_air + freeze_par(layer)%Ci*rho_ice*(thice)
          end select

       end select
              
!       
!       kolik = elements%kolik
!       
!       if(quadpnt%element == kolik) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(heat_proc)%bc(edge_id)%code == 3 .or. pde(heat_proc)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if
! 
!       if(quadpnt%element == 1) then
!         edge_id = nodes%edge(elements%data(quadpnt%element, 1))
!         if (edge_id > 100) then
!           if(pde(heat_proc)%bc(edge_id)%code == 3 .or. pde(heat_proc)%bc(edge_id)%code == 2) then
!             val = 0
!           end if
!         end if 
!       end if


    end function capacityTT
    
    function dCpdice(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val

      val =   freeze_par(layer)%Ci*rho_ice- freeze_par(layer)%Ca*rho_air

    end function dCpdice
    
    function capacityTice (pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      !> temperature in K
      real(kind=rkind) temp_K
      temp_K = temp_qp(quadpnt)

      val =  (temp_K - T_ref)*dcpdice(pde_loc, layer, quadpnt)-Lf*rho_ice
    end function capacityTice 
    !> dispersion for heat flow model

    subroutine diffTT(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      !> thermal conductivty
      real(kind=rkind), dimension(3) :: thermal_conduct
      integer(kind=ikind) :: D, i
      !> hydraulic conductivity due to thermal gradient
      real(kind=rkind), dimension(3,3)  ::Klt
      !> temperature in K
      real(kind=rkind)::temp_K
      !> saturated water content 
      real(kind = rkind),dimension(3):: ths
      
      D = drutes_config%dimen
      
      ! tensor is intent(out): only the diagonal is set below, the off-diagonal terms (2D, 3D) must be zero
      if (present(tensor)) then
        tensor(1:D, 1:D) = 0.0_rkind
      end if
      
      select case (frz_model)
        case (frz_ltne)
          ths = thetas(pde(wat), layer, quadpnt)
          if (present(tensor)) then
            do i= 1, D
              tensor(i,i) =  thermal_p(pde(heat_proc),layer, quadpnt)*ths(1)
            end do
          end if
        case(frz_lte)
          thermal_conduct = thermal_k(pde(heat_proc),layer, quadpnt)
          if (present(tensor)) then
            do i= 1, D
              tensor(i,i) =  thermal_conduct(i)
            end do
          end if
        case(frz_icene)
          thermal_conduct = thermal_k(pde(heat_proc),layer, quadpnt)
          if (present(tensor)) then
            do i= 1, D
              tensor(i,i) =  thermal_conduct(i)
            end do
          end if
      end select 
      temp_K = temp_qp(quadpnt)
      call pde(wat)%pde_fnc(heat_proc)%dispersion(pde(wat), layer, quadpnt, tensor = Klt(1:D, 1:D))
      tensor(1:D,1:D) = tensor(1:D,1:D) + Klt(1:D,1:D)*freeze_par(layer)%Cl*rho_wat(quadpnt)*(temp_K - T_ref)
    end subroutine diffTT
    
    subroutine diffTh(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      real(kind=rkind), dimension(3) :: thermal_conduct, ths
      integer(kind=ikind) :: D
      !> tensor of liquid hydraulic conductivity
      real(kind=rkind), dimension(3,3)  ::Klh
      !> temperature in K
      real(kind=rkind)::temp_K

      temp_K = temp_qp(quadpnt)

      D = drutes_config%dimen

      call pde(wat)%pde_fnc(wat)%dispersion(pde(wat), layer, quadpnt, tensor = Klh(1:D, 1:D))
      tensor(1:D,1:D) = Klh(1:D,1:D)*(temp_K - T_ref)*freeze_par(layer)%Cl*rho_wat(quadpnt)
      
    end subroutine diffTh
    
    subroutine convectTT(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)
      use typy
      use pde_objs
      use global_objs
      use freeze_globs
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> input vector
      real(kind=rkind), dimension(:), intent(in), optional  :: vector_in
      !> output vector
      real(kind=rkind), dimension(:), intent(out), optional :: vector_out
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional               :: scalar
      
      
      if (present(vector_out)) then
        call all_fluxes(pde(wat), layer, quadpnt,  flux = vector_out)
        vector_out = freeze_par(layer)%Cl *rho_wat(quadpnt)*vector_out
      end if
        
      if (present(scalar)) then
        call all_fluxes(pde(wat), layer, quadpnt, flux_length = scalar)
        scalar =  freeze_par(layer)%Cl *rho_wat(quadpnt)*scalar
      end if
              
    end subroutine convectTT
    
    subroutine convectTTold(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
      use freeze_globs
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length
      
      
      if (present(flux)) then
        call all_fluxes(pde(wat), layer, quadpnt,  flux = flux)
        flux = freeze_par(layer)%Cl *rho_wat(quadpnt)*flux
      end if
        
      if (present(flux_length)) then
        call all_fluxes(pde(wat), layer, quadpnt, flux_length = flux_length)
        flux_length =  freeze_par(layer)%Cl *rho_wat(quadpnt)*flux_length
      end if
              
    end subroutine convectTTold
    
    function thermal_k(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind), dimension(3) :: val 
      real(kind=rkind), dimension(3) :: flux
      real(kind = rkind) :: thl, thice, tk, F
      integer(kind = ikind) :: D, i
      D = drutes_config%dimen
      
      select case (frz_model)
        case(frz_lte)
          thice = thetai(pde(wat), layer, quadpnt)
          thl = thetal(pde(wat), layer, quadpnt)
        case(frz_icene)
          thice = abs(pde(ice)%getval(quadpnt))
          thl = vangen_fr(pde(wat), layer, quadpnt)
      end select
      select case (freeze_par(layer)%mat_id)
        case (mat_soil)
          call all_fluxes(pde(wat), layer, quadpnt, flux = flux)
          !> hansson changing campbell
          F = 1+ freeze_par(layer)%F1*thice**freeze_par(layer)%F2
          tk = freeze_par(layer)%C1 + freeze_par(layer)%C2*(thl+F*thice)-& 
          (freeze_par(layer)%C1-freeze_par(layer)%C4)*exp(-(freeze_par(layer)%C3*(thl+F*thice))**freeze_par(layer)%C5)
          do i = 1, D
            val(i) = tk + freeze_par(layer)%beta*freeze_par(layer)%Cl*rho_wat(quadpnt)*abs(flux(i))
          end do 
        case(mat_snow)
          tk = freeze_par(layer)%snow_density**2*2.5e-6-1.23e-4*freeze_par(layer)%snow_density+0.024
          do i = 1, D
            val(i) = tk
          end do 
      end select
      
    end function thermal_k
    
    subroutine all_fluxes(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length

      real(kind=rkind), dimension(3,3)  :: Klh, Klt
      integer                           :: D
      integer(kind=ikind), dimension(3) :: nablaz
      real(kind=rkind), dimension(3)  :: gradH
      real(kind=rkind), dimension(3)  :: vct
      real(kind=rkind) :: h
      real(kind=rkind), dimension(:), allocatable, save :: gradient, gradientT, gradientc
      real(kind=rkind), dimension(3,3)  :: Klc
      real(kind=rkind), dimension(3)  :: wbuoy
      type(integpnt_str) :: quadpnt_loc
      

      if (.not. allocated(gradientT)) allocate(gradientT(drutes_config%dimen))
      if (.not. allocated(gradient)) allocate(gradient(drutes_config%dimen))

      if (present(quadpnt) .and. (present(grad) .or. present(x))) then
        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        ERROR stop
      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from freeze_fnc::all_fluxes"
        ERROR stop
      end if
      
      if (present(quadpnt)) then
        quadpnt_loc = quadpnt
        quadpnt_loc%preproc=.true.
        call pde(wat)%getgrad(quadpnt, gradient)
        call pde(heat_proc)%getgrad(quadpnt, gradientT)
      else
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_fnc::all_fluxes"
          ERROR STOP
        end if
        h = x(1)
        allocate(gradient(ubound(grad,1)))
        gradient = grad
      end if
      
      D = drutes_config%dimen
      
      if(present(quadpnt)) then
        call pde(wat)%pde_fnc(wat)%dispersion(pde(wat), layer, quadpnt, tensor = Klh(1:D, 1:D))
        call pde(wat)%pde_fnc(heat_proc)%dispersion(pde(wat), layer, quadpnt, tensor = Klt(1:D, 1:D))
      end if
      
      vct(1:D) = matmul(-Klh(1:D,1:D), gradient(1:D))+matmul(-Klt(1:D,1:D), gradientT(1:D))
      
      ! freezing point depression by a solute: the liquid flux -K grad(h_l + z) contains -K dh_l/dc grad c
      if (frz_salt_ord > 0 .and. present(quadpnt)) then
      
        if (.not. allocated(gradientc)) allocate(gradientc(drutes_config%dimen))
        
        call pde(frz_salt_ord)%getgrad(quadpnt, gradientc)
        
        call diffhc(pde(wat), layer, quadpnt, tensor = Klc(1:D, 1:D))
        
        vct(1:D) = vct(1:D) + matmul(-Klc(1:D,1:D), gradientc(1:D))
        
      end if
      
      ! density dependent flow: the liquid flux -K (grad H + eta c e_z) contains w c, see freeze_fnc::frz_buoyancy
      if (frz_dens_ord > 0 .and. present(quadpnt)) then
      
        call frz_buoyancy(pde(wat), layer, quadpnt, vector_out = wbuoy(1:D))
        
        vct(1:D) = vct(1:D) + pde(frz_dens_ord)%getval(quadpnt)*wbuoy(1:D)
        
      end if

      if (present(flux_length)) then
        flux_length = norm2(vct(1:D))
      end if


      if (present(flux)) then
        flux(1:D) = vct(1:D)
      end if

    end subroutine all_fluxes
    
    subroutine heat_flux_freeze(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
      use debug_tools
      use heat_globals
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length
    

      real(kind=rkind), dimension(:), allocatable, save :: gradT, gradient
      real(kind=rkind), dimension(3,3) :: thermal_diff, K_Th
      integer(kind = ikind):: D
      
      
      if (present(quadpnt) .and. (present(grad) .or. present(x))) then
        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        print *, "exited from heat_fnc::heat_flux"
        ERROR stop
      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from heat_fnc::heat_flux"
        ERROR stop
      end if   

      if (.not. allocated(gradT)) allocate(gradT(drutes_config%dimen))

      if (present(quadpnt)) then
        call pde(heat_proc)%getgrad(quadpnt, gradT)
        call pde(wat)%getgrad(quadpnt, gradient)
      else
        gradT = grad
      end if
      D = drutes_config%dimen


      call diffTT(pde(heat_proc), layer, quadpnt, tensor = thermal_diff)

      if (present(flux)) then
        flux = -matmul(thermal_diff(1:D, 1:D), gradT)
      end if
      
      if (present(flux_length)) then
        flux_length = norm2(flux(1:D))
      end if
    end subroutine heat_flux_freeze
  
    subroutine infiltration_bc(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use debug_tools
      use geom_tools

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      !> unused for this model (implementation for Robin boundary)
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
     
      real(kind=rkind), dimension(3,3)  :: Klh
      integer(kind=ikind) :: i, edge_id, j
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, h, theta_l
      !> temperature of the node at the previous time level [deg C]
      real(kind=rkind) :: tprev
      real(kind = rkind), save :: cumfilt
      integer :: i1, D
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      !> saturation switch of each node: .true. after the node reached h >= 0 (the condition is then the prescribed
      !! pressure head, code 4) until the conductivity exceeds the infiltration flux again (code 2), the state is kept
      !! per node, a single shared switch flipped the condition of all the boundary nodes at once; the switch is decided
      !! from the previous time level (column 1), so the type of the condition stays fixed within the nonlinear
      !! iterations of a time step; a frozen node (T <= 0 at the previous time level) keeps the flux condition: the
      !! conductivity of the frozen soil is below the melt flux, the switch would replace the perched water (h > 0) by
      !! h = 0 in one step and the coupled water, heat and ice iteration diverges
      logical, dimension(:), allocatable, save :: switch
      !> node of the boundary condition
      integer(kind=ikind) :: nd
      real(kind=rkind), dimension(3) :: xyz
      !> elevation of the boundary node [m]
      real(kind=rkind) :: elev
      !> node point for the elevation (total head and pressure head)
      type(integpnt_str) :: quadpnt_el
      !> node point at the previous time level (column 1) for the switch decision
      type(integpnt_str) :: quadpnt_prev
      D = drutes_config%dimen

      if (.not. allocated(switch)) then
        allocate(switch(nodes%kolik))
        switch = .false.
      end if

      nd = elements%data(el_id, node_order)



      if (present(value)) then
        quadpnt%type_pnt = ndpt
        quadpnt%column = 2 ! otherwise column is random integer number
        quadpnt%order = elements%data(el_id,node_order)
        ! elevation of the node: H - h_w at the node (consistent with getval_retotfr, incl. the 1D inclination)
        quadpnt_el = quadpnt
        quadpnt_el%preproc = .false.
        elev = pde(wat)%getval(quadpnt_el)
        quadpnt_el%preproc = .true.
        elev = elev - pde(wat)%getval(quadpnt_el)
        quadpnt%preproc=.true.
        quadpnt_prev = quadpnt
        quadpnt_prev%column = 1
        h = pde(wat)%getval(quadpnt_prev)
        tprev = pde(heat_proc)%getval(quadpnt_prev)
        if(h .GE. epsilon(h) .and. .not. switch(nd)) then
          switch(nd) = .true.
        end if

        if (tprev <= 0.0_rkind) then
          switch(nd) = .false.
        end if
        edge_id = nodes%edge(elements%data(el_id, node_order))
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          if(switch(nd)) then
            layer = elements%material(el_id)
            call  diffhh(pde_loc, layer, quadpnt_prev, tensor = Klh(1:D,1:D))
            if(Klh(1,1) >   pde_loc%bc(edge_id)%series(j,2)) then
              bcval = pde_loc%bc(edge_id)%series(j,2)
              switch(nd) = .false.
            else
              select case (frz_model)
                case(frz_lte)
                  bcval = elev
                case(frz_icene)
                  theta_l = thetas(pde(wat), layer, quadpnt)
                  theta_l = theta_l - pde(ice)%getval(quadpnt)
                  bcval = inverse_vangen_fr(pde(wat), layer, x = (/theta_l/)) + elev
              end select
            end if
          else
            bcval = pde_loc%bc(edge_id)%series(j,2)
          end if
          value = bcval
        else

          if(switch(nd)) then
            layer = elements%material(el_id)
            call  diffhh(pde_loc, layer, quadpnt_prev, tensor = Klh(1:D,1:D))
            if(Klh(1,1) >   pde_loc%bc(edge_id)%value) then
              bcval = pde_loc%bc(edge_id)%value
              switch(nd) = .false.
            else
              select case (frz_model)
                case(frz_lte)
                  bcval = elev
                case(frz_icene)
                  theta_l = thetas(pde(wat), layer, quadpnt)
                  theta_l = theta_l - pde(ice)%getval(quadpnt)
                  bcval = inverse_vangen_fr(pde(wat), layer, x = (/theta_l/)) + elev
              end select
            end if
          else
            bcval = pde_loc%bc(edge_id)%value
          end if
          value = bcval
        end if
      end if
      
      if (present(code)) then
        if (switch(nd)) then
          code = 4
        else
          code = 2
        end if
      end if

    end subroutine infiltration_bc
    
    subroutine infiltration_bc_icerate(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use debug_tools
      use geom_tools

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      !> unused for this model (implementation for Robin boundary)
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts

     
      real(kind=rkind), dimension(3,3)  :: Klh
      integer(kind=ikind) :: i, edge_id, j
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, h, theta_l
      real(kind = rkind), save :: cumfilt
      integer :: i1, D
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      integer(kind = ikind) :: code_tmp = 2
      logical, save:: switch = .false.
      real(kind=rkind), dimension(3) :: xyz
      !> elevation of the boundary node [m]
      real(kind=rkind) :: elev
      !> node point for the elevation (total head and pressure head)
      type(integpnt_str) :: quadpnt_el
      D = drutes_config%dimen


      if (present(value)) then
        quadpnt%type_pnt = ndpt
        quadpnt%column = 2 ! otherwise column is random integer number
        quadpnt%order = elements%data(el_id,node_order)
        ! elevation of the node: H - h_w at the node (consistent with getval_retotfr, incl. the 1D inclination)
        quadpnt_el = quadpnt
        quadpnt_el%preproc = .false.
        elev = pde(wat)%getval(quadpnt_el)
        quadpnt_el%preproc = .true.
        elev = elev - pde(wat)%getval(quadpnt_el)
        quadpnt%preproc=.true.
        h = hw_cl(pde(wat), layer, quadpnt)
        if(h .GE. epsilon(h) .and. .not. switch) then
          switch = .true.
        end if
        edge_id = nodes%edge(elements%data(el_id, node_order))
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          if(switch) then
            layer = elements%material(el_id)
            call  diffhh(pde_loc, layer, quadpnt, tensor = Klh(1:D,1:D))
            if(Klh(1,1) >   pde_loc%bc(edge_id)%series(j,2)) then
              bcval = pde_loc%bc(edge_id)%series(j,2)
              switch = .false.
              code_tmp = 2
            else
              theta_l = thetas(pde(wat), layer, quadpnt)
              theta_l = theta_l - pde(ice)%getval(quadpnt)
              bcval = inverse_vangen_fr(pde(wat), layer, x = (/theta_l/)) + elev
              code_tmp = 4
            end if
          else
            bcval = pde_loc%bc(edge_id)%series(j,2)
            code_tmp = 2
          end if
          value = bcval
        else

          if(switch) then
            layer = elements%material(el_id)
            call  diffhh(pde_loc, layer, quadpnt, tensor = Klh(1:D,1:D))
            if(Klh(1,1) >   pde_loc%bc(edge_id)%value) then
              bcval = pde_loc%bc(edge_id)%value
              switch = .false.
              code_tmp = 2
            else
              theta_l = thetas(pde(wat), layer, quadpnt)
              theta_l = theta_l - pde(ice)%getval(quadpnt)
              bcval = inverse_vangen_fr(pde(wat), layer, x = (/theta_l/)) + elev
              code_tmp = 4
            end if
          else
            bcval = pde_loc%bc(edge_id)%value
            code_tmp = 2
          end if
          value = bcval
        end if
      end if
      
      if (present(code)) then
        code = code_tmp
      end if

    end subroutine infiltration_bc_icerate
    
    subroutine infiltration_bc2(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use debug_tools
      use geom_tools

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      !> unused for this model (implementation for Robin boundary)
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts

     
      real(kind=rkind), dimension(3,3)  :: Klh
      integer(kind=ikind) :: i, edge_id, j
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, h
      real(kind = rkind), save :: cumfilt
      integer :: i1, D
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      integer(kind = ikind) :: code_tmp = 2
      logical, save:: switch = .false.
      real(kind=rkind), dimension(3) :: xyz
      D = drutes_config%dimen

      call getcoor(quadpnt, xyz(1:D))


      if (present(value)) then
        edge_id = nodes%edge(elements%data(el_id, node_order))
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          bcval = pde_loc%bc(edge_id)%series(j,2)
          value = bcval
        else
          quadpnt%type_pnt = ndpt
          quadpnt%column = 2 ! otherwise column is random integer number
          quadpnt%order = elements%data(el_id,node_order)
          quadpnt%preproc=.true.
          h = pde(wat)%getval(quadpnt)
          
          if(h .GE. hc_infilt) then
            switch = .true.
          else
            switch = .false.
          end if
          
          if(switch) then
            bcval = pde_loc%bc(edge_id)%value
            code_tmp = 2
          else
            bcval = 0
            code_tmp = 2
          end if
          value = bcval
        end if
      end if
      
      if (present(code)) then
        code = code_tmp
      end if

    end subroutine infiltration_bc2
    
    subroutine Dirichlet_mass_bc(pde_loc, el_id, node_order, value, code, array, bcpts  )
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use geom_tools
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      !> unused for this model (implementation for Robin boundary)
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts


      integer(kind=ikind) :: i, edge_id, j, D
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, gfluxval, flux_length, infilt
      real(kind = rkind), save :: cumfilt
      integer :: i1
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      real(kind=rkind), dimension(3) :: xyz
      !> elevation of the boundary node [m]
      real(kind=rkind) :: elev
      !> node point for the elevation (total head and pressure head)
      type(integpnt_str) :: quadpnt_el
      D = drutes_config%dimen


      if (present(value)) then
        edge_id = nodes%edge(elements%data(el_id, node_order))
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          bcval = pde_loc%bc(edge_id)%series(j,2)
          value = bcval
        else
          quadpnt%type_pnt = ndpt
          quadpnt%column = 2 ! otherwise column is random integer number
          quadpnt%order = elements%data(el_id,node_order)
          ! elevation of the node: H - h_w at the node (consistent with getval_retotfr, incl. the 1D inclination)
          quadpnt_el = quadpnt
          quadpnt_el%preproc = .false.
          elev = pde(wat)%getval(quadpnt_el)
          quadpnt_el%preproc = .true.
          elev = elev - pde(wat)%getval(quadpnt_el)
          if(time > 0_rkind) then
            layer = elements%material(el_id)
            call  all_fluxes(pde_loc, layer, quadpnt, flux_length = flux_length)
            !flux_length = 1e-3_rkind
          else
            flux_length = 0
            cumfilt = 0
          end if
          infilt = flux_length*time_step
          cumfilt = cumfilt + infilt
          bcval = pde_loc%bc(edge_id)%value-cumfilt
          if(bcval <(elev)) then
            bcval = elev
          end if
          value = bcval
        end if
      end if
      if (present(code)) then
        if(bcval .LE. 0) then
          code = 2
        else
          code = 4
        end if
      end if

    end subroutine Dirichlet_mass_bc
    
    subroutine Dirichlet_Neumann_switch_bc(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      !> unused for this model (implementation for Robin boundary)
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts


      integer(kind=ikind) :: i, edge_id, j
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, gfluxval, flux_length, infilt
      integer :: i1
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer, code_tmp
      
      if (.not. allocated(pde_common%xvect) ) then
        if (present(value)) value = 0
        if (present(code)) code = 2
        RETURN
      end if
     
      edge_id = nodes%edge(elements%data(el_id, node_order))
      if (pde_loc%bc(edge_id)%file) then
        if (present(value)) then
          edge_id = nodes%edge(elements%data(el_id, node_order))
          i = pde_loc%permut(elements%data(el_id, node_order))
          j = bc_series_record(pde_loc%bc(edge_id), time)

          bcval = pde_loc%bc(edge_id)%series(j,2)
          value = bcval
       end if
        if (present(code)) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          code_tmp = pde_loc%bc(edge_id)%series(j,3)
          code = code_tmp
        end if 
      else
      end if
    end subroutine Dirichlet_Neumann_switch_bc
    
   function capacityiceice (pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      
      val = 1
    end function capacityiceice 

 function zerordhice(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      !> freezing
      real(kind=rkind)                :: vf
      !> melting
      real(kind=rkind)                :: mf  
      real(kind=rkind)                :: temp_K, theta_l, theta_tot, ths
      
      val = -icerate(pde_loc, layer, quadpnt)*rho_ice/rho_wat(quadpnt)
      
    end function zerordhice
    
     function zerordTice(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      !> freezing
      real(kind=rkind)                :: vf
      !> melting
      real(kind=rkind)                :: mf  
      real(kind=rkind)                :: temp_K, theta_l, theta_tot, ths

      val = rho_ice*Lf
      val = val *icerate(pde_loc, layer, quadpnt)
      
    end function zerordTice 
    
    
    function reactTice(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      !> freezing
      real(kind=rkind)                :: vf
      !> melting
      real(kind=rkind)                :: mf  
      real(kind=rkind)                :: temp_K, theta_l, theta_tot, ths
      val = (freeze_par(layer)%Ci*rho_ice-freeze_par(layer)%Ca*rho_air)
      val = -val *icerate(pde_loc, layer, quadpnt)
      
    end function reactTice 
    
  function icerate(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      !> freezing
      real(kind=rkind)                :: vf
      !> melting 
      real(kind=rkind)                :: temp_K, theta_l, theta_tot, ths, mf
      real(kind=rkind)                :: thi, beta, temp_int, T_f
      T_f = T_fr(pde(wat), layer, quadpnt)
      theta_l = vangen_fr(pde(wat), layer, quadpnt)
      temp_K = temp_qp(quadpnt)
      if(temp_K < T_f) then
         temp_int = (T_f-temp_K)**0.33333333_rkind
      !  vf = beta_freeze*(Tfk-temp_K)**0.33333333_rkind
      !  vf = vf*(theta_l-theta_cl(pde(wat),layer, quadpnt))
        theta_tot = theta_l + thetai(pde(ice), layer, quadpnt)
        
        beta = beta_freeze
        select case (freeze_par(layer)%mat_id)
          case (mat_soil)
            temp_int = max(0.1, temp_int)
            beta = beta_freeze/temp_int
          case (mat_snow)
            beta = beta_freeze
        end select
        thi = thetai(pde(ice), layer, quadpnt)
        vf = (thetai_eq(pde(ice), layer, quadpnt)- thi)/beta
        ! For testing
        !vf = (thetai_eq(pde(ice), layer, quadpnt)- thi)/time_step

        if(thetas(pde(wat), layer, quadpnt) < freeze_par(layer)%Thr)then
          if(vf > epsilon(vf)) then
            vf = 0
           end if
        end if
      else
          beta = beta_melt
          thi = thetai(pde(ice), layer, quadpnt)
          vf = (thetai_eq(pde(ice), layer, quadpnt)- thi)/beta

          !if(thi < 1e+5*epsilon(thi)) then
          if(thi < thi*(-1.0_rkind)) then
            if(vf < epsilon(vf)) then
              vf = 0
            else
              beta = min(time_Step*5, beta)
              vf = (thetai_eq(pde(ice), layer, quadpnt)- thi)/time_step  
            end if
          end if
        
      end if
      if(abs(vf) < 1e+5*epsilon(vf)) then
        vf = 0
      end if
      
      val = vf
    end function icerate
    ! Thermal properties LTNE
    function thermal_p(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val 
      real(kind=rkind), dimension(3) :: flux
      real(kind = rkind) :: thl, thice, tk, F, ths
      integer(kind = ikind) :: D, i
      D = drutes_config%dimen
      ths = thetas(pde(wat), layer, quadpnt)
      thice = thetai(pde(wat), layer, quadpnt)
      thl = thetal(pde(wat), layer, quadpnt)
      if(air) then
        !thice*freeze_par(layer)%Li
        val = thl*freeze_par(layer)%Ll+(ths-thl)*freeze_par(layer)%La
        val = val + thice*freeze_par(layer)%Li
      else 
        val = (thl*freeze_par(layer)%Ll)+thice*freeze_par(layer)%Li
      end if
    end function thermal_p
    
        ! pde(heat_solid)
    function capacityTsTs(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs

      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      
      real(kind=rkind) :: temp, vol_soil, th_air, ths
      ths = thetas(pde(wat), layer, quadpnt)

      select case (freeze_par(layer)%mat_id)
        case (mat_soil)
          val = (1-ths)*freeze_par(layer)%Cs*rho_soil
        case (mat_snow)
          val = (1-ths)*freeze_par(layer)%Cs*rho_ice
      end select

    end function capacityTsTs
    
    subroutine diffTsTs(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      real(kind=rkind), dimension(3) :: thermal_conduct, ths
      integer(kind=ikind) :: D, i
      
     
      D = drutes_config%dimen
      ths = thetas(pde(wat), layer, quadpnt)
      if (present(tensor)) then
        tensor(1:D, 1:D) = 0.0_rkind
        do i= 1, D
          select case (freeze_par(layer)%mat_id)
            case (mat_soil)
              tensor(i,i) =  freeze_par(layer)%Ls * (1-ths(1))
            case(mat_snow)
              tensor(i,i) =  freeze_par(layer)%Ls * (1-ths(1))
          end select
        end do
      end if
      
      
    end subroutine diffTsTs
    
    subroutine heat_flux_s_LTNE(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
      use debug_tools
      use heat_globals
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length
    

      real(kind=rkind), dimension(:), allocatable, save :: gradT
      real(kind=rkind), dimension(3,3) :: thermal_diff
      integer(kind = ikind):: D
      
      
      if (present(quadpnt) .and. (present(grad) .or. present(x))) then
        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        print *, "exited from heat_fnc::heat_flux"
        ERROR stop
      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from heat_fnc::heat_flux"
        ERROR stop
      end if   

      if (.not. allocated(gradT)) allocate(gradT(drutes_config%dimen))

      if (present(quadpnt)) then
        call pde(heat_solid)%getgrad(quadpnt, gradT)
      else
        gradT = grad
      end if
      
      D = drutes_config%dimen
      
      call diffTsTs(pde(heat_solid), layer, quadpnt, tensor = thermal_diff)
            
      if (present(flux)) then
        flux = -matmul(thermal_diff(1:D, 1:D), gradT) 
      end if
      
      if (present(flux_length)) then
        flux_length = norm2(matmul(thermal_diff(1:D, 1:D), gradT))
      end if
    end subroutine heat_flux_s_LTNE
    
      
    function qsl_pos(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val, h, A, Re, Pr, thice, thl, Cp, up, densp, tp, flux_tmp, thair, thtot, ths
      real(kind=rkind), dimension(3) :: flux
      
      integer(kind=ikind) :: D

      D = drutes_config%dimen
      ths = thetas(pde(wat), layer, quadpnt)
      thice = thetai(pde(wat), layer, quadpnt)
      thl = thetal(pde(wat), layer, quadpnt)

      thair = ths-thl
      if(air) then
        Cp = thl*freeze_par(layer)%Cl
        Cp = Cp+thice*freeze_par(layer)%Ci
        Cp = Cp+thair*freeze_par(layer)%Ca
        up = ul!(thl*ul+thair*ua+thice*ui)/(ths) !+thice*ui
        densp = (thl*rho_wat(quadpnt)+thice*rho_ice + thair*rho_air)
        densp = densp/ths

      else
        thtot = thice+thl
        Cp = thl*freeze_par(layer)%Cl
        Cp = Cp+thice*freeze_par(layer)%Ci
        up = ul !+thice*ui
        densp = (thl*rho_wat(quadpnt)+thice*rho_ice)/ thtot
      end if 
      
      A = 6*(1-ths)/freeze_par(layer)%diameter
      tp = thermal_p(pde(heat_proc), layer, quadpnt)
      Pr = Cp*up/tp
      call all_fluxes(pde(wat), layer, quadpnt, flux_length = flux_tmp)
      Re = densp*abs(flux_tmp)*freeze_par(layer)%diameter/up
      h = tp/freeze_par(layer)%diameter*(2.4e-5+(285.6*Pr**2.7*Re**(0.33333333_rkind)))
      val = h * A

    end function qsl_pos
    
    function qsl_neg(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val, h, A, Re, Pr, thice, thl, Cp, up, densp
      real(kind=rkind), dimension(3) :: flux
      integer(kind=ikind) :: D

     val = - qsl_pos(pde_loc, layer, quadpnt)
    end function qsl_neg
    
    !> Mixture temperature
    function T_m(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val 
      real(kind = rkind):: thair, Thsol, thtot, ths
      real(kind=rkind), dimension(3) :: flux
      integer(kind=ikind) :: el_id
      ths = thetas(pde_loc, layer, quadpnt)

      if(air) then
        val = ths*temp_qp(quadpnt)+(1-ths)*temp_K(pde(heat_solid), quadpnt)     
      else
        thtot = vangen_fr(pde(wat), layer, quadpnt)
        thair = ths - thtot
        Thsol = (1-ths)
        if(quadpnt%element >75) then
          el_id = elements%kolik
        else
          el_id = quadpnt%element
        end if
        val = thtot*temp_qp(quadpnt)+thsol*temp_K(pde(heat_solid), quadpnt)+thair*T_air(el_id) 

      end if

    end function T_m


    !> water storage of the freeze model in the equivalent liquid water [-]: theta_l + rho_i/rho_l theta_i,
    !! the quantity whose time derivative is approximated by capacityhh and capacityhT
    function freeze_wat_storage(layer, quadpnt) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure, quadpnt%column selects the time level
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: water storage [-]
      real(kind=rkind) :: val
      
      val = thetal(pde(wat), layer, quadpnt) + thetai_wat_eq(pde(wat), layer, quadpnt)
      
    end function freeze_wat_storage
    
    
    !> heat content of the freeze model [J.m^-3]: C_p (T - T_ref) - L_f rho_i theta_i, C_p is the volumetric heat
    !! capacity of soil, liquid water, ice and air, the quantity whose time derivative is approximated by
    !! capacityTT and capacityTh
    function freeze_energy(layer, quadpnt) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure, quadpnt%column selects the time level
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: heat content [J.m^-3]
      real(kind=rkind) :: val
      
      real(kind=rkind) :: thice
      
      real(kind=rkind) :: theta
      
      real(kind=rkind) :: ths
      
      real(kind=rkind) :: th_air
      
      real(kind=rkind) :: c_p
      
      thice = thetai(pde(wat), layer, quadpnt)
      
      theta = thetal(pde(wat), layer, quadpnt)
      
      ths = thetas(pde(wat), layer, quadpnt)
      
      th_air = max(ths - thice - theta, 0.0_rkind)
      
      c_p = freeze_par(layer)%Cl*rho_wat(quadpnt)*theta + freeze_par(layer)%Ci*rho_ice*thice
      
      c_p = c_p + freeze_par(layer)%Ca*rho_air*th_air
      
      if (freeze_par(layer)%mat_id == mat_soil) then
      
        c_p = c_p + freeze_par(layer)%Cs*rho_soil*(1.0_rkind - ths)
        
      end if
      
      val = c_p*(temp_qp(quadpnt) - T_ref) - Lf*rho_ice*thice
      
    end function freeze_energy
    
    
    !> source term of the water flow equation that turns the capacity form into the mixed form
    !! (Celia et al., 1990): the assembled capacity term C_HH (H^{k+1} - H^n) + C_HT (T^{k+1} - T^n) becomes
    !! S(H^k, T^k) - S(H^n, T^n) + C_HH (H^{k+1} - H^k) + C_HT (T^{k+1} - T^k), k is the Picard iteration,
    !! n the previous time level; the storage change of a converged time step is exact (mass conservative)
    !! and the Picard iteration does not oscillate on the steep capacities of the freezing interval
    function zerord_mixed_wat(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use globals
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> pde object of the water flow equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return value: source [s^-1]
      real(kind=rkind) :: val
      
      type(integpnt_str) :: qpnt_new
      
      type(integpnt_str) :: qpnt_old
      
      real(kind=rkind) :: dh
      
      real(kind=rkind) :: dtemp
      
      real(kind=rkind) :: dc
      
      qpnt_new = quadpnt
      
      qpnt_new%column = 2
      
      qpnt_old = quadpnt
      
      qpnt_old%column = 1
      
      dh = pde(wat)%getval(qpnt_new) - pde(wat)%getval(qpnt_old)
      
      dtemp = temp_qp(qpnt_new) - temp_qp(qpnt_old)
      
      val = capacityhh(pde_loc, layer, qpnt_new)*dh + capacityhT(pde_loc, layer, qpnt_new)*dtemp
      
      if (frz_salt_ord > 0) then
      
        dc = pde(frz_salt_ord)%getval(qpnt_new) - pde(frz_salt_ord)%getval(qpnt_old)
        
        val = val + capacityhc(pde_loc, layer, qpnt_new)*dc
        
      end if
      
      val = val - (freeze_wat_storage(layer, qpnt_new) - freeze_wat_storage(layer, qpnt_old))
      
      val = val/time_step
      
    end function zerord_mixed_wat
    
    
    !> source term of the heat equation that turns the capacity form into the mixed form, see
    !! freeze_fnc::zerord_mixed_wat, with the heat content freeze_fnc::freeze_energy
    function zerord_mixed_heat(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use globals
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return value: source [W.m^-3]
      real(kind=rkind) :: val
      
      type(integpnt_str) :: qpnt_new
      
      type(integpnt_str) :: qpnt_old
      
      real(kind=rkind) :: dh
      
      real(kind=rkind) :: dtemp
      
      real(kind=rkind) :: dc
      
      qpnt_new = quadpnt
      
      qpnt_new%column = 2
      
      qpnt_old = quadpnt
      
      qpnt_old%column = 1
      
      dh = pde(wat)%getval(qpnt_new) - pde(wat)%getval(qpnt_old)
      
      dtemp = temp_qp(qpnt_new) - temp_qp(qpnt_old)
      
      val = capacityTT(pde_loc, layer, qpnt_new)*dtemp + capacityTh(pde_loc, layer, qpnt_new)*dh
      
      if (frz_salt_ord > 0) then
      
        dc = pde(frz_salt_ord)%getval(qpnt_new) - pde(frz_salt_ord)%getval(qpnt_old)
        
        val = val + capacityTc(pde_loc, layer, qpnt_new)*dc
        
      end if
      
      val = val - (freeze_energy(layer, qpnt_new) - freeze_energy(layer, qpnt_old))
      
      val = val/time_step
      
    end function zerord_mixed_heat


    !> derivative of the liquid water content with respect to the solute concentration dtheta_l/dc = C(h_l) dh_l/dc
    !! [1 / concentration unit] (freezing point depression by a solute)
    function dthetal_dc(layer, quadpnt) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      real(kind=rkind) :: val
      
      val = dhl_dc(layer, quadpnt)
      
      if (abs(val) > 0.0_rkind) then
      
        val = capacity_l(layer, quadpnt)*val
        
      end if
      
    end function dthetal_dc
    
    
    !> water flow: capacity with respect to the solute concentration, d/dc (theta_l + rho_i/rho_l theta_i)
    !! = (1 - rho_i/rho_l) dtheta_l/dc, the total water content theta(h_w) does not depend on c
    function capacityhc(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> pde object of the water flow equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return value [1 / concentration unit]
      real(kind=rkind) :: val
      
      val = (1.0_rkind - rho_ice/rho_wat(quadpnt))*dthetal_dc(layer, quadpnt)
      
    end function capacityhc
    
    
    !> heat: capacity with respect to the solute concentration, d/dc of freeze_fnc::freeze_energy:
    !! [(C_l rho_l - C_i rho_i)(T - T_ref) + L_f rho_i] dtheta_l/dc, the ice content changes by -dtheta_l/dc and the
    !! air content does not change
    function capacityTc(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return value [J.m^-3 / concentration unit]
      real(kind=rkind) :: val
      
      real(kind=rkind) :: dthl
      
      dthl = dthetal_dc(layer, quadpnt)
      
      val = (freeze_par(layer)%Cl*rho_wat(quadpnt) - freeze_par(layer)%Ci*rho_ice)*(temp_qp(quadpnt) - T_ref)
      
      val = (val + Lf*rho_ice)*dthl
      
    end function capacityTc
    
    
    !> water flow: conductivity with respect to the solute concentration K_lc = K_lh dh_l/dc, the liquid flux is
    !! -K_lh grad(h_l + z) and h_l depends on c through the freezing temperature T_f(c)
    subroutine diffhc(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      
      !> pde object of the water flow equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> not used
      real(kind=rkind), intent(out), optional :: scalar
      
      real(kind=rkind) :: dhc
      
      integer(kind=ikind) :: D
      
      D = drutes_config%dimen
      
      dhc = dhl_dc(layer, quadpnt)
      
      if (abs(dhc) > 0.0_rkind) then
      
        call diffhh(pde(wat), layer, quadpnt, tensor = tensor(1:D, 1:D))
        
        tensor(1:D, 1:D) = dhc*tensor(1:D, 1:D)
        
      else
      
        tensor(1:D, 1:D) = 0
        
      end if
      
    end subroutine diffhc
    
    
    !> heat: advection of the sensible heat by the part -K_lc grad c of the liquid flux, see freeze_fnc::diffTh
    subroutine diffTc(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use freeze_globs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> not used
      real(kind=rkind), intent(out), optional :: scalar
      
      integer(kind=ikind) :: D
      
      D = drutes_config%dimen
      
      call diffhc(pde(wat), layer, quadpnt, tensor = tensor(1:D, 1:D))
      
      tensor(1:D, 1:D) = tensor(1:D, 1:D)*(temp_qp(quadpnt) - T_ref)*freeze_par(layer)%Cl*rho_wat(quadpnt)
      
    end subroutine diffTc
    
    
    !> density dependent flow of the liquid water, rho = rho_0 (1 + eta c) (Boussinesq approximation): the liquid
    !! flux is -K_lh (grad H + eta c e_z) = -K_lh grad H + w c, the water flow equation gets the conservative
    !! convection term div(w c) of the solute concentration, w = -eta K_lh e_z [m.s^-1 / concentration unit]
    subroutine frz_buoyancy(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)
      use typy
      use global_objs
      use freeze_globs
      
      !> pde object of the water flow equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: vector_in
      !> output vector w
      real(kind=rkind), dimension(:), intent(out), optional :: vector_out
      !> length of w
      real(kind=rkind), intent(out), optional :: scalar
      
      real(kind=rkind), dimension(3,3) :: Klh
      
      real(kind=rkind), dimension(3) :: w
      
      real(kind=rkind) :: vcos
      
      integer(kind=ikind) :: D
      
      D = drutes_config%dimen
      
      call diffhh(pde(wat), layer, quadpnt, tensor = Klh(1:D, 1:D))
      
      ! the vertical axis is the last coordinate, in 1D inclined by the angle of anisotropy (as in getval_retotfr)
      if (D == 1) then
      
        vcos = cos(4*atan(1.0_rkind)/180*freeze_par(layer)%anisoangle(1))
        
      else
      
        vcos = 1.0_rkind
        
      end if
      
      w(1:D) = -frz_dens_eta*Klh(1:D, D)*vcos
      
      if (present(vector_out)) then
      
        vector_out(1:D) = w(1:D)
        
      end if
      
      if (present(scalar)) then
      
        scalar = norm2(w(1:D))
        
      end if
      
    end subroutine frz_buoyancy
    
    
    !> heat equation: advection of the sensible heat by the buoyancy part w c of the liquid flux,
    !! C_l rho_l (T - T_ref) w, see freeze_fnc::frz_buoyancy and freeze_fnc::diffTh
    subroutine frz_buoyancy_heat(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)
      use typy
      use global_objs
      use freeze_globs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional :: vector_in
      !> output vector
      real(kind=rkind), dimension(:), intent(out), optional :: vector_out
      !> length of the output vector
      real(kind=rkind), intent(out), optional :: scalar
      
      real(kind=rkind), dimension(3) :: w
      
      integer(kind=ikind) :: D
      
      D = drutes_config%dimen
      
      call frz_buoyancy(pde(wat), layer, quadpnt, vector_out = w(1:D))
      
      w(1:D) = w(1:D)*freeze_par(layer)%Cl*rho_wat(quadpnt)*(temp_qp(quadpnt) - T_ref)
      
      if (present(vector_out)) then
      
        vector_out(1:D) = w(1:D)
        
      end if
      
      if (present(scalar)) then
      
        scalar = norm2(w(1:D))
        
      end if
      
    end subroutine frz_buoyancy_heat


end module freeze_fnc

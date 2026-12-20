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

!> \file ADE_fnc.f90
!! \brief functions for advection-reaction-dispersion equation
!<

!> ADE is solved as follows
!! \f[ \begin{split}\sum_{i=1}^n \frac{(1-\theta^i_s) \partial c^i_s}{\partial t} + \frac{\partial \theta c_l}{\partial t} &= \nabla \cdot (D \theta \nabla c_l - \nabla \cdot ( \vec{q} c_l ) + \sum_{r=0}^{r_{max}} \lambda_r c_l^r \\\frac{\partial c^1_s}{\partial t} &= f_1(c^1_s, c_l) \\ & \vdots \\ \frac{\partial c^n_s}{\partial t} &= f_2(c^n_s, c_l) \\\end{split} \f] \n
!! where \f$ c^l\f$ is concentration in liquids, \f$ c^s \f$ is concentration in solids. In our concept the solid can be considered as a superposition of several different solids  with different sorption properties. Sorption at each sorbent can be described by different function. Currently we handle very standard approaches -- Langmuir and Freundlich.
!! Convection can be user defined or obtained from coupling with Richards equation.
!<




module ADE_fnc
  public :: ADEdispersion
  public :: ADE_convection
  public :: ADE_tder_coef, ADE_tder_cscl, ADE_tder_cscs
  public :: ADE_mass
  public :: ADE_reaction, ADE_zerorder, ADE_flux, ADE_icond, ADE_csbc
  public :: ADE_cscl_react, ADE_cscs_react
  public :: ADEcs_icond, ADEcs_mass
  public :: ADE_dirichlet, ADE_neumann, ADE_null_bc
  public :: ADE_robin, ADE_tder_cons, ade_waterflux
  public :: ade_theta, ADE_reaction_cons
  
  contains
    subroutine ADEdispersion(pde_loc, layer, quadpnt, x, tensor, scalar)
      use typy
      use global_objs
      use pde_objs
      use globals
      use ADE_globals
      use re_globals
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
      
      real(kind=rkind), dimension(3,3) :: identity
      real(kind=rkind), dimension(3) :: q_w
      real(kind=rkind) :: theta, q_abs
      integer(kind=ikind) :: D, i
      
     
      if (present(quadpnt) .and. present(x)) then
        print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
        print *, "exited from ADE_fnc::ADEdispersion"
        ERROR stop
      else if (.not. present(quadpnt) .and. .not. present(x)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from ADE_fnc::ADEdispersion"
        ERROR stop
      end if
     
      D = drutes_config%dimen
      identity = 0.0_rkind
      do i=1, D
        identity(i,i) = 1.0_rkind
      end do
      

      
      if (.not. use_richards) then

        q_w = ADEpar(layer)%convection
        theta = adepar(layer)%water_cont

      else

        theta = ade_theta(layer, quadpnt)
        call ade_waterflux(layer, quadpnt, q_w(1:D))

      end if
      

      q_abs = norm2(q_w(1:D))
      
      
      ! theta*D = dispersivity*|q| + theta*Dmol, q is the water flux (Darcy flux), the dispersivity tensor
      ! (contaminant.conf) has fixed axes
      if (present(tensor)) then

        tensor = adepar(layer)%diff*q_abs + theta*adepar(layer)%difmol*identity(1:D, 1:D)

      end if
 
    
    end subroutine ADEdispersion
    
    
    subroutine ADE_convection(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> input vector
      real(kind=rkind), dimension(:), intent(in), optional  :: vector_in
      !> output vector
      real(kind=rkind), dimension(:), intent(out), optional :: vector_out
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional               :: scalar
      
      real(kind=rkind), dimension(3) :: qtmp
      
      
      if (.not. use_richards) then
        if (present(vector_out)) then
          vector_out(1:drutes_config%dimen) = adepar(layer)%convection(1:drutes_config%dimen)
        end if
        
        
        if (present(scalar)) then
          scalar = norm2(adepar(layer)%convection(1:drutes_config%dimen))
        end if
      else
        if (present(vector_out)) then
          call ade_waterflux(layer, quadpnt, vector_out(1:drutes_config%dimen))
        end if
        
        if (present(scalar)) then
          call ade_waterflux(layer, quadpnt, qtmp(1:drutes_config%dimen))
          scalar = norm2(qtmp(1:drutes_config%dimen))
        end if
	
      end if
      
      
    end subroutine ADE_convection
    
    
    function ADE_tder_coef(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val, Rd
      
      real(kind=rkind) :: theta, n, kd, csmax, cl, bd
      integer(kind=ikind) :: i 
      
      
      if (use_richards) then

        theta = ade_theta(layer, quadpnt)

      else

        theta = adepar(layer)%water_cont

      end if
      
      ! equilibrium sorption: theta dc/dt + rho_b dS(c)/dt = (theta + rho_b dS/dc) dc/dt, rho_b = bulk density
      Rd = 0

      if (use_sorption .and. allocated(sorption)) then

        do i=1, ubound(sorption,2)

          if (.not. sorption(layer,i)%kinetic) then

            bd = sorption(layer,i)%bd

            kd = sorption(layer,i)%adsorb

            select case(sorption(layer,i)%name)

              case("freund")

                ! S = kd c^n
                n = sorption(layer,i)%third

                if (abs(1-n) < 10*epsilon(1.0_rkind)) then

                  Rd = Rd + bd*kd*sorption(layer,i)%ratio

                else

                  cl = max(pde_loc%getval(quadpnt), epsilon(cl))
                  Rd = Rd + bd*kd*n*cl**(n-1)*sorption(layer,i)%ratio

                end if
                
              case("langmu")

                ! S = csmax kd c/(1 + kd c)
                cl = max(pde_loc%getval(quadpnt), 0.0_rkind)
                csmax = sorption(layer,i)%third
                Rd = Rd + bd*kd*csmax/(kd*cl+1)**2*sorption(layer,i)%ratio
             
            end select

          end if

        end do

      end if
      
      val = Rd + theta
              
    
    
    end function ADE_tder_coef
    
    
    function ADE_tder_cscl(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      use re_globals
      use globals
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
      integer(kind=ikind) :: media_id
      
      real(kind=rkind) :: bd
      
      media_id = pde_block_column - pde_loc%order
      
      bd = sorption(layer, media_id)%bd
      
      ! theta dc/dt + rho_b ratio ds/dt, rho_b = bulk density, s = sorbed mass per mass of the solid
      val = bd*sorption(layer, media_id)%ratio
      
      
    end function ADE_tder_cscl
    
    
    function ADE_tder_cscs(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
      
      val = 1.0_rkind
    
    end function ADE_tder_cscs
    
    
    function ADE_mass(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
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
      real(kind=rkind)                :: theta
      
      if (.not. use_richards) then
        theta = adepar(layer)%water_cont
      else
        theta = ade_theta(layer, quadpnt)
      end if
      
      if (present(quadpnt)) then
        val = theta*pde_loc%getval(quadpnt)
      else
        val = theta * x(1)
      end if
    
      
    end function ADE_mass
    
    function ADE_reaction(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      
      integer(kind=ikind) :: n, i
      real(kind=rkind) :: theta, cl
      
     
      if (use_richards) then
        theta = ade_theta(layer, quadpnt)
      else
        theta = adepar(layer)%water_cont
      end if
      
      val = 0.0_rkind
      
      do i=1, ubound(adepar(layer)%orders,1)
        n = 10
        if (abs(adepar(layer)%orders(i) - 1.0_rkind) < 100*epsilon(1.0_rkind)) n = 1
        if (abs(adepar(layer)%orders(i)) < 100*epsilon(1.0_rkind)) n = 0
        select case(n)
          case(0)
            CONTINUE
          case(1)
            val = val + theta*adepar(layer)%lambda(i)
          case default
            cl = max(pde_loc%getval(quadpnt), 0.0_rkind)
            val = val + theta*adepar(layer)%lambda(i)*cl**(adepar(layer)%orders(i)-1)
        end select
      end do
 
      
    end function ADE_reaction
    
    function ADE_zerorder(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      
      integer(kind=ikind) :: n, i
      real(kind=rkind) :: theta
      
      if (use_richards) then
        theta = ade_theta(layer, quadpnt)
      else
        theta = adepar(layer)%water_cont
      end if
      
       val = 0.0_rkind
       do i=1, ubound(adepar(layer)%orders,1)
        if (abs(adepar(layer)%orders(i)) < 100*epsilon(1.0_rkind)) then
          val =  val + theta*adepar(layer)%lambda(i)
        end if
      end do
      
      
    end function ADE_zerorder
    
    subroutine ADE_dirichlet(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
      
      integer(kind=ikind) :: edge_id, i, j, proc
      real(kind=rkind) :: tempval
      
      edge_id = nodes%edge(elements%data(el_id, node_order))
      
      if (present(value)) then
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          tempval = pde_loc%bc(edge_id)%series(j,2)
        else
          tempval =  pde_loc%bc(edge_id)%value
        end if
        value = tempval 
      end if


      
      if (present(code)) then
        code = 1
      end if
      

    end subroutine ADE_dirichlet
    
    
    subroutine ADE_neumann(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts


      
      integer(kind=ikind) :: edge_id, i, j, proc
      real(kind=rkind) :: tempval
      
      edge_id = nodes%edge(elements%data(el_id, node_order))
      
      if (present(value)) then
        if (pde_loc%bc(edge_id)%file) then
          j = bc_series_record(pde_loc%bc(edge_id), time)

          tempval = pde_loc%bc(edge_id)%series(j,2)
        else
          tempval =  pde_loc%bc(edge_id)%value
        end if
        value = tempval 
      end if


      
      if (present(code)) then
        code = 2
      end if
      

    end subroutine ADE_neumann
    
    
    subroutine ADE_null_bc(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts


      if (present(value)) then
        value = 0.0_rkind
      end if

      if (present(code)) then
        code = 2
      end if
	
    end subroutine ADE_null_bc
    
    
    subroutine ADE_flux(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
      use debug_tools
      use ADE_globals
      use re_globals
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length
    
      real(kind=rkind), dimension(:,:), allocatable, save  :: Dhm
      real(kind=rkind), dimension(:), allocatable, save :: q_w, gradC
      real(kind=rkind), dimension(3) :: fluxloc
      real(kind=rkind) :: c, cmax
      integer(kind=ikind) :: D

      
      if (present(quadpnt) .and. (present(grad) .or. present(x))) then
        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        print *, "exited from ADE_fnc::ADE_flux"
        ERROR stop
      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from ADE_fnc::ADE_flux"
        ERROR stop
      end if
      
      
      if (.not. allocated(q_w)) allocate(q_w(drutes_config%dimen))

      if (.not. allocated(gradC)) allocate(gradC(drutes_config%dimen))
      
      if (.not. allocated(Dhm)) allocate(Dhm(drutes_config%dimen, drutes_config%dimen))
      
      D = drutes_config%dimen
      
      if (present(quadpnt)) then
        c = pde_loc%getval(quadpnt)
        call pde_loc%getgrad(quadpnt, gradC)
      else
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from ADE_fnc::ADE_flux"
          ERROR STOP
        end if
        c = x(1)
        gradC = grad
      end if
      
      call pde_loc%pde_fnc(pde_loc%order)%dispersion(pde_loc, layer, quadpnt, tensor=Dhm)
      
      if (use_richards) then

        call ade_waterflux(layer, quadpnt, q_w(1:D))

      else

        q_w(1:D) = adepar(layer)%convection(1:D)

      end if
      
      select case(adepar(layer)%icondtype)
        case("ca", "if")
          cmax = 1.0_rkind
         case("cr")
          cmax = adepar(layer)%cmax
      end select
      
      
      ! solute flux = -theta D grad c + q c (Dhm = theta D)
      fluxloc(1:D) = cmax*(-matmul(Dhm, gradC) + q_w*c)

      if (present(flux)) then

        flux(1:D) = fluxloc(1:D)

      end if

      
      if (present(flux_length)) then

        flux_length = norm2(fluxloc(1:D))

      end if
    

     
    end subroutine ADE_flux
    
    subroutine ADE_icond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use ADE_globals
      use core_tools
      use read_inputs

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value
      
      
      if (cut(adepar(1)%icondtype) == "if") then
        call read_icond(pde_loc, "drutes.conf/ADE/ADE_init.in")
        RETURN  
      end if
      
   
      D = drutes_config%dimen
      do i=1, elements%kolik
        layer = elements%material(i)
        do j=1, ubound(elements%data,2)
          k = elements%data(i,j)
          l = nodes%edge(k)
          m = pde_loc%permut(k)
          if (m == 0) then
            call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)
            pde_loc%solution(k) =  value 
          else
            select case (adepar(layer)%icondtype)
              case("ca")
                pde_loc%solution(k) = adepar(layer)%cinit
              case("cr")
                pde_loc%solution(k) = adepar(layer)%cinit * adepar(layer)%cmax
            end select
          end if
        end do   
      end do

    
    
    end subroutine ADE_icond
    
    function ADE_cscs_react(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      
      integer(kind=ikind) :: proc_cl, media_id
      real(kind=rkind) :: cs, cl
      
      
      ! the solid phase of medium media_id is the process adepos + media_id
      media_id = pde_loc%order - adepos

      proc_cl = adepos

      if (sorption(layer, media_id)%kinetic) then
        val = -sorption(layer, media_id)%desorb
      else
        select case(sorption(layer, media_id)%name)
          case ("langmu")
            cl = pde(proc_cl)%getval(quadpnt)
            val = (1+ sorption(layer, media_id)%adsorb*cl)/&
            ( sorption(layer, media_id)%adsorb * cl * sorption(layer, media_id)%third )
          case("freund")
            val = 1.0
        end select
      end if
    
      
  end function ADE_cscs_react
  
   function ADE_cscl_react(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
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
      
      integer(kind=ikind) :: proc_cl, media_id
      real(kind=rkind) :: cs, csmax, ad, cl
      
      ! pde_loc is the solid phase of medium media_id (process adepos + media_id), the liquid is adepos
      proc_cl = adepos
      media_id = pde_loc%order - adepos
      
      ! kinetic sorption ds/dt = val*c - k_desorb*s
      if (sorption(layer, media_id)%kinetic) then
        select case(sorption(layer, media_id)%name)
          case("langmu")
            ! ds/dt = k_adsorb c (csmax - s) - k_desorb s
            cs = pde_loc%getval(quadpnt)
            csmax = sorption(layer, media_id)%third
            ad = sorption(layer, media_id)%adsorb
            val = max(0.0_rkind, csmax - cs)*ad
          case("freund")
            ! ds/dt = k_adsorb c^n - k_desorb s, i.e. val = k_adsorb c^(n-1)
            if (abs(sorption(layer, media_id)%third - 1.0_rkind ) > 10*epsilon(1.0_rkind)) then
              cl = pde(proc_cl)%getval(quadpnt)

              if (cl > 0) then

                val = sorption(layer, media_id)%adsorb*cl**(sorption(layer, media_id)%third - 1)

              else

                val = 0

              end if

            else
              val = sorption(layer, media_id)%adsorb
            end if
        end select
      else
        select case(sorption(layer, media_id)%name)
          case ("freund")
            cl = pde(proc_cl)%getval(quadpnt)
            if (abs(1.0-sorption(layer, media_id)%third) < 10*epsilon(1.0_rkind)) then
              val = sorption(layer, media_id)%adsorb*cl
            else
              val = sorption(layer, media_id)%adsorb*cl**sorption(layer, media_id)%third 
            end if
          case("langmu")
            val = 1.0
        end select
      end if
      
   end function ADE_cscl_react
  
  
    subroutine ADE_csbc(pde_loc, el_id, node_order, value, code) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      
      integer(kind=ikind) :: edge_id, i, j, proc
      real(kind=rkind) :: tempval

     
      
      if (present(value)) then
        value = 0.0
      end if


      
      if (present(code)) then
        code = 0
      end if
      

    end subroutine ADE_csbc
    
    subroutine ADEcs_icond(pde_loc) 
      use typy
      use pde_objs
      use ade_globals
      use debug_tools

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, el_id, mat
      

      do i=1, ubound(pde_loc%solution,1)
        el_id = nodes%element(i)%data(1)
        mat = elements%material(el_id)
        pde_loc%solution(i) = sorption(mat, pde_loc%order-adepos)%csinit
      end do

    
    end subroutine ADEcs_icond
    
    
    function ADEcs_mass(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals
      use re_globals
      
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val 
      real(kind=rkind)                :: theta
      
      if (pde_loc%order == 2) then
        theta = adepar(layer)%water_cont
      else if (allocated(ade_ths)) then
        theta = ade_ths(layer)
      else 
        theta = vgset(layer)%ths
      end if
      
      if (present(quadpnt)) then
        val = pde_loc%getval(quadpnt)*(1-theta)
      else
        print *, "exited from ADE_fnc::ADEcs_mass"
        ERROR STOP
      end if
    
    end function ADEcs_mass
    

    !> Robin (Cauchy, third type) boundary condition of the solute in the liquid phase, it prescribes the total
    !! solute flux q c - theta D grad c through the boundary (outward normal n):
    !!   type 21 (ade_globals::ade_solflux_code): the total solute inflow is J = value whatever the direction of
    !!       the water flux, -(q c - theta D grad c).n = J; J = 0 is an impermeable boundary for the solute, e.g.
    !!       an evaporating surface where the salt accumulates. The advective form of the transport equation has
    !!       the dispersive flux as its natural boundary flux, theta D grad c . n = J + (q.n) c, i.e. the Robin
    !!       condition dispersive inflow = alpha (u_ext - c) + q_0 with alpha = -q.n, u_ext = 0, q_0 = J
    !!       (alpha < 0 on the outflow parts: the dispersive inflow balances the advective outflow).
    !!   type 22 (ade_globals::ade_cin_code): water inflowing with the concentration c_in = value, total solute
    !!       inflow q_in c_in, q_in = max(-q.n, 0); alpha = q_in, u_ext = c_in, q_0 = 0. Where the water flows out
    !!       alpha = 0: the solute leaves with the water (zero dispersive flux).
    !! The water flux q is the prescribed convection or the Darcy flux of the Richards equation (element average).
    subroutine ADE_robin(pde_loc, el_id, node_order, value, code, array, bcpts)
      use typy
      use globals
      use global_objs
      use pde_objs
      use ADE_globals

      !> pde structure of the solute in the liquid phase
      class(pde_str), intent(in) :: pde_loc
      !> element number
      integer(kind=ikind), intent(in)  :: el_id
      !> local number of the node in the element, its nodes%edge is the boundary ID
      integer(kind=ikind), intent(in)  :: node_order
      !> the prescribed value (J for type 21, c_in for type 22)
      real(kind=rkind), intent(out), optional    :: value
      !> boundary code for the assembly: 5 = Robin
      integer(kind=ikind), intent(out), optional :: code
      !> Robin values: alpha, u_ext, q_0
      real(kind=rkind), dimension(:), intent(out), optional :: array
      !> facet of the element (bcpts%extpt = local vertex opposite the facet)
      type(bcpts_str), intent(in), optional :: bcpts

      integer(kind=ikind) :: edge_id, j, kk, D, l, layer

      real(kind=rkind) :: bcval, qin, qn, nlen

      real(kind=rkind), dimension(3) :: q, ql, normal

      type(integpnt_str) :: quadpnt


      if (present(code)) then

        code = 5

      end if

      if (.not. (present(value) .or. present(array))) RETURN

      edge_id = nodes%edge(elements%data(el_id, node_order))

      if (pde_loc%bc(edge_id)%file) then

        j = bc_series_record(pde_loc%bc(edge_id), time)

        bcval = pde_loc%bc(edge_id)%series(j,2)

      else

        bcval = pde_loc%bc(edge_id)%value

      end if

      if (present(value)) then

        value = bcval

      end if

      if (.not. present(array)) RETURN

      D = drutes_config%dimen

      ! the facet: opposite vertex bcpts%extpt, without facet information (nodes of different IDs on the
      ! facet) the first boundary facet of the element that contains the node
      kk = 0

      if (present(bcpts)) then

        kk = bcpts%extpt

      end if

      if (kk < 1 .or. kk > D+1) then

        kk = 0

        if (allocated(elements%bfaceid)) then

          do l=1, D+1

            if (l == node_order) CYCLE

            if (elements%bfaceid(el_id, l) /= 0) then

              kk = l

              EXIT

            end if

          end do

        end if

      end if

      ! outward normal of the facet opposite vertex kk: the gradient of the basis function of vertex kk points
      ! from the facet to the vertex
      qin = 0.0_rkind

      qn = 0.0_rkind

      if (kk > 0) then

        normal(1:D) = -elements%ders(el_id, kk, 1:D)

        nlen = norm2(normal(1:D))

        normal(1:D) = normal(1:D)/nlen

        layer = elements%material(el_id)

        if (use_richards) then

          quadpnt%type_pnt = gqnd

          quadpnt%element = el_id

          quadpnt%column = 2

          q(1:D) = 0.0_rkind

          do l=1, ubound(gauss_points%weight,1)

            quadpnt%order = l

            call ade_waterflux(layer, quadpnt, ql(1:D))

            q(1:D) = q(1:D) + ql(1:D)*gauss_points%weight(l)

          end do

          q(1:D) = q(1:D)/sum(gauss_points%weight)

        else

          q(1:D) = adepar(layer)%convection(1:D)

        end if

        qn = dot_product(q(1:D), normal(1:D))

        qin = max(-qn, 0.0_rkind)

      end if

      array = 0.0_rkind

      select case(pde_loc%bc(edge_id)%code)

        case(ade_solflux_code)

          ! conservative form (natural condition = total flux): the total inflow is prescribed directly
          if (ade_conservative) then

            array(1) = 0.0_rkind

            array(2) = 0.0_rkind

            array(3) = bcval

            RETURN

          end if

          array(1) = -qn

          array(2) = 0.0_rkind

          array(3) = bcval

        case(ade_cin_code)

          ! conservative form: inflow -q.n c_in, at the outflow the advective outflow q.n c is the Robin term
          ! alpha (0 - c) with alpha = q.n
          if (ade_conservative) then

            if (qn < 0.0_rkind) then

              array(1) = 0.0_rkind

              array(2) = 0.0_rkind

              array(3) = -qn*bcval

            else

              array(1) = qn

              array(2) = 0.0_rkind

              array(3) = 0.0_rkind

            end if

            RETURN

          end if

          array(1) = qin

          array(2) = bcval

          array(3) = 0.0_rkind

      end select


    end subroutine ADE_robin



    !> water flux transporting the solute: the liquid flux of REevap (without the vapor flux), otherwise the flux
    !! of the Richards equation (process 1), which includes the buoyancy term for the density dependent flow
    subroutine ade_waterflux(layer, quadpnt, q)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals

      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> water flux [L.T^-1]
      real(kind=rkind), dimension(:), intent(out) :: q


      if (associated(ade_liqflux)) then

        call ade_liqflux(pde(1), layer, quadpnt, vector_out=q)

      else

        call pde(1)%flux(layer, quadpnt, vector_out=q)

      end if

    end subroutine ade_waterflux





    !> capacity of the conservative form of the transport equation (coupled with REevap): the water content of
    !! the previous time level theta^n and the sorption terms of ADE_tder_coef,
    !! \f[ \frac{\theta c - \theta^n c^n}{\Delta t} = \theta^n \frac{c - c^n}{\Delta t} + c \frac{\theta - \theta^n}{\Delta t} \f],
    !! the second term is ADE_coupling::ADE_cons_cap_ch and ADE_coupling::ADE_cons_zerord
    function ADE_tder_cons(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals

      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> capacity
      real(kind=rkind) :: val

      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: thnew, thold


      val = ADE_tder_coef(pde_loc, layer, quadpnt)

      quadpnt_loc = quadpnt

      quadpnt_loc%column = 2

      thnew = ade_theta(layer, quadpnt_loc)

      quadpnt_loc%column = 1

      thold = ade_theta(layer, quadpnt_loc)

      val = val - thnew + thold

    end function ADE_tder_cons


    !> volumetric content of the liquid water of the coupled flow model in quadpnt (the time level of
    !! quadpnt%column): ade_thetafnc (freeze: unfrozen water), otherwise pde(1)%mass(1) (RE, REevap)
    function ade_theta(layer, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      use ADE_globals

      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> liquid water content [-]
      real(kind=rkind) :: val


      if (associated(ade_thetafnc)) then

        val = ade_thetafnc(pde(ade_watpos), layer, quadpnt)

      else

        val = pde(1)%mass(1)%val(pde(1), layer, quadpnt)

      end if

    end function ade_theta


    !> reaction coefficient of the conservative form solved after the water flow (staged solution, the flow
    !! model is known at the new time level): ADE_reaction - (theta - theta^n)/dt, with the capacity
    !! theta^n of ADE_tder_cons the time term is exactly (theta c - theta^n c^n)/dt; the water that freezes
    !! (or evaporates) leaves the solute in the liquid
    function ADE_reaction_cons(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use globals
      use ADE_globals

      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> integration point
      type(integpnt_str), intent(in), optional :: quadpnt
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> reaction coefficient
      real(kind=rkind) :: val

      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: thnew, thold


      val = ADE_reaction(pde_loc, layer, quadpnt)

      quadpnt_loc = quadpnt

      quadpnt_loc%column = 2

      thnew = ade_theta(layer, quadpnt_loc)

      quadpnt_loc%column = 1

      thold = ade_theta(layer, quadpnt_loc)

      val = val - (thnew - thold)/time_step

    end function ADE_reaction_cons


end module ADE_fnc

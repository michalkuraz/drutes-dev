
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

!> \file re_total.f90
!! \brief Total hydraulic head for the Richards equation.
!<

!> The Richards equation can be solved either in pressure head form $\f h\f$ in in total hydraulic head \f$ H \f$. Total hydraulic head requires relinking of pde%getval function. However, total hydraulic head is more convenient. Symmetric operator, can handle non-uniform material properties (different soil layers).
!<

module re_total
  public :: getval_retot
  public :: darcy4totH
  public :: retot_dirichlet_bc, retot_dirichlet_height_bc, retot_neumann_bc, retot_freedrainage
  public :: retot_atmospheric
  public :: retot_initcond
  public :: iconddebouss
  public :: retot_seepage
  public :: retot_well
  
  contains
  
    !> specific function for Richards equation in H-form (total hydraulic head form), replaces pde_objs::getvalp1 in order to distinguish between H and h 
    function getval_retot(pde_loc, quadpnt) result(val)
      use typy
      use pde_objs
      use geom_tools
      use re_globals
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: val
      
      real(kind=rkind), dimension(3) :: xyz
      integer(kind=ikind) :: D, layer

          
      if (quadpnt%preproc) then

        D = drutes_config%dimen
             
        call getcoor(quadpnt, xyz(1:D))

        if (drutes_config%dimen>1) then
          val = getvalp1(pde_loc, quadpnt) - xyz(D)
        else
          layer = get_layer(quadpnt)
          val = getvalp1(pde_loc, quadpnt) - xyz(D)*cos(4*atan(1.0_rkind)/180*vgset(layer)%anisoangle(1))
        end if
        
        
      else
        val = getvalp1(pde_loc, quadpnt)
      end if
	
      
    end function getval_retot
    
    
    subroutine darcy4totH(pde_loc, layer, quadpnt, x, grad,  flux, flux_length)
      use typy
      use pde_objs
      use global_objs
      use debug_tools
      use re_globals
       
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)                          :: layer
      type(integpnt_str), intent(in), optional :: quadpnt    
      real(kind=rkind), intent(in), dimension(:), optional                   :: x
      !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
      real(kind=rkind), dimension(:), intent(in), optional     :: grad
      real(kind=rkind), dimension(:), intent(out), optional    :: flux
      real(kind=rkind), intent(out), optional                  :: flux_length

      real(kind=rkind), dimension(3,3)  :: K
      integer(kind=ikind)               :: D
      integer(kind=ikind)               :: i
      real(kind=rkind), dimension(:), allocatable, save  :: gradH
      real(kind=rkind), dimension(:), allocatable, save  :: vct
      real(kind=rkind) :: h
      type(integpnt_str) :: quadpnt_loc
      logical :: teststop = .false.
      
      D = drutes_config%dimen
      
      if (.not.(allocated(gradH))) then
        allocate(gradH(1:D))
        allocate(vct(1:D))
      end if

      if (present(quadpnt) .and. (present(grad) .or. present(x))) then
        print *, "ERROR: the function can be called either with integ point or x value definition and gradient, not both of them"
        print *, "exited from re_constitutive::darcy_law"
        ERROR stop
      else if ((.not. present(grad) .or. .not. present(x)) .and. .not. present(quadpnt)) then
        print *, "ERROR: you have not specified either integ point or x value"
              print *, "exited from re_constitutive::darcy_law"
        ERROR stop
      end if
      
      if (present(quadpnt)) then
        quadpnt_loc=quadpnt
        quadpnt_loc%preproc=.true.
        h = pde_loc%getval(quadpnt_loc)
        call pde_loc%getgrad(quadpnt_loc, gradH)

      else
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from re_constitutive::darcy_law"
          ERROR STOP
        end if
        h = x(1)
        gradH(1:D) = grad
      end if
      
      
      
      call pde_loc%pde_fnc(pde_loc%order)%dispersion(pde_loc, layer, x=(/h/), tensor=K(1:D, 1:D))
      

      
      

      
      vct(1:D) = matmul(-K(1:D,1:D), gradH(1:D))
      

      if (present(flux_length)) then
        select case(D)
          case(1)
                flux_length = vct(1)
          case(2)
                flux_length = sqrt(vct(1)*vct(1) + vct(2)*vct(2))
          case(3)
                flux_length = sqrt(vct(1)*vct(1) + vct(2)*vct(2) + vct(3)*vct(3))
        end select
      end if


      if (present(flux)) then
        flux(1:D) = vct(1:D)
      end if

    end subroutine darcy4totH
    
    subroutine retot_dirichlet_bc(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use geom_tools
      use re_globals

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional   :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
      integer(kind=ikind) :: edge_id, i, j, D
      type(integpnt_str) :: quadpnt
      real(kind=rkind), dimension(3) :: xyz

      
      
      edge_id = nodes%edge(elements%data(el_id, node_order))

      quadpnt%type_pnt = "ndpt"
      quadpnt%order = elements%data(el_id, node_order)
      D = drutes_config%dimen
      call getcoor(quadpnt, xyz(1:D))
      
      
      if (present(value)) then
        if (pde_loc%bc(edge_id)%file) then
          do i=1, ubound(pde_loc%bc(edge_id)%series,1)
            if (pde_loc%bc(edge_id)%series(i,1) > time) then
              if (i > 1) then
                j = i-1
              else
                j = i
              end if
              value = pde_loc%bc(edge_id)%series(j,2) + retot_elevation(el_id, node_order)
              EXIT
            end if
          end do
        else
          value = pde_loc%bc(edge_id)%value + retot_elevation(el_id, node_order)
        end if
      end if
      

      if (present(code)) then
        code = 1
      end if
      
      
    end subroutine retot_dirichlet_bc
    



    subroutine retot_dirichlet_height_bc(pde_loc, el_id, node_order, value, code, array,bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use debug_tools
      use re_globals
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts

      
      integer(kind=ikind) :: edge_id, i, j
      real(kind=rkind) :: tempval, node_height
      
      
      edge_id = nodes%edge(elements%data(el_id, node_order))
      node_height = nodes%data(elements%data(el_id, node_order), drutes_config%dimen)

      if (present(value)) then
        if (pde_loc%bc(edge_id)%file) then
          do i=1, ubound(pde_loc%bc(edge_id)%series,1)
            if (pde_loc%bc(edge_id)%series(i,1) > time) then
              if (i > 1) then
                j = i-1
              else
                j = i
              end if
              tempval = pde_loc%bc(edge_id)%series(j,2)
              EXIT
            end if
          end do
        else
          tempval =  pde_loc%bc(edge_id)%value
        end if
        value = tempval 
      end if


      
      if (present(code)) then
        code = 1
      end if
      
    end subroutine retot_dirichlet_height_bc
    
    subroutine retot_well(pde_loc, el_id, node_order, value, code, array,bcpts)
      use typy
      use globals
      use global_objs
      use pde_objs
      use geom_tools
      use re_globals

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional   :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts

      integer(kind=ikind) :: edge_id, i, j, D
      type(integpnt_str) :: quadpnt
      real(kind=rkind), dimension(3) :: xyz

      
      
      edge_id = nodes%edge(elements%data(el_id, node_order))
      

      quadpnt%type_pnt = "ndpt"
      quadpnt%order = elements%data(el_id, node_order)
      D = drutes_config%dimen
      call getcoor(quadpnt, xyz(1:D))
      
      
      if ( retot_elevation(el_id, node_order) <= pde_loc%bc(edge_id)%value ) then
      
        if (present(value)) then
          value = pde_loc%bc(edge_id)%value 
        end if
        

        if (present(code)) then
          code = 1
        end if
      
      else
        if (present(value)) then
          value = 0
        end if
        

        if (present(code)) then
          code = 2
        end if
      end if
      
      
    end subroutine retot_well
    
    !> Elevation of node node_order of element el_id as used by the total-head formulation (H = h + elevation):
    !! the vertical coordinate for 2D/3D, and in 1D the column coordinate times cos(angle between the column
    !! axis and the vertical) of the element's material, consistent with getval_retot.
    function retot_elevation(el_id, node_order) result(z)
      use typy
      use globals
      use global_objs
      use re_globals
      integer(kind=ikind), intent(in) :: el_id, node_order
      real(kind=rkind) :: z
      integer(kind=ikind) :: D

      D = drutes_config%dimen
      if (D > 1) then
        z = nodes%data(elements%data(el_id, node_order), D)
      else
        z = nodes%data(elements%data(el_id, node_order), 1)* &
            cos(4*atan(1.0_rkind)/180.0_rkind*vgset(elements%material(el_id))%anisoangle(1))
      end if

    end function retot_elevation


    !> Seepage face, any dimension. Each node of the face is either seeping, i.e. a Dirichlet node with h = 0
    !! (H = elevation, code 4), or a no-flux node (code 2, value 0). The state follows from the previous time
    !! level (column 1), where a seeping node has h = 0 exactly:
    !!  - h = 0 (node was seeping): it keeps seeping while the Darcy flux points out of the domain,
    !!    -(K grad H).n_out >= 0, with n_out the measure-weighted outward normal of the node's seepage facets;
    !!  - otherwise (node was closed): it opens once its pressure head reaches the threshold given as the boundary
    !!    value (usually 0, h >= value). On a closed node the normal flux is zero by construction, so the flux
    !!    direction is not tested there.
    subroutine retot_seepage(pde_loc, el_id, node_order, value, code, array,bcpts)
      use typy
      use globals
      use global_objs
      use pde_objs
      use debug_tools
      use re_globals
      use geom_tools
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
      real(kind=rkind) :: hpres, z, qn
      real(kind=rkind), dimension(:), allocatable, save :: solgrad
      real(kind=rkind), dimension(3) :: nsum
      real(kind=rkind), dimension(3,3) :: K
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: nd, edge_id, D, ie, el, kk, j
      integer(kind=ikind), dimension(3) :: fl
      logical :: seeping

      D = drutes_config%dimen
      nd = elements%data(el_id, node_order)
      edge_id = nodes%edge(nd)
      z = retot_elevation(el_id, node_order)

      seeping = .false.

      if (allocated(pde_common%xvect)) then
        quadpnt%type_pnt = "ndpt"
        quadpnt%order = nd
        quadpnt%column = 1
        ! with preproc the total-head getval returns the pressure head h = H - elevation
        quadpnt%preproc = .true.
        hpres = pde_loc%getval(quadpnt)
        quadpnt%preproc = .false.

        if (abs(hpres) <= 1e-8_rkind*max(1.0_rkind, abs(z))) then
          ! node was seeping (h = 0): keep it only while water flows out
          seeping = .true.

          ! outward normal of the seepage face at the node
          nsum = 0
          if (allocated(elements%bfaceid)) then
            do ie=1, nodes%element(nd)%pos
              el = nodes%element(nd)%data(ie)
              do kk=1, D+1
                if (elements%bfaceid(el,kk) /= edge_id .and. elements%bfaceid(el,kk) /= -1) cycle
                if (elements%data(el,kk) == nd) cycle
                fl = facet_local(kk, D)
                if (all(elements%data(el, fl(1:D)) /= nd)) cycle
                nsum = nsum + facet_measure(el,kk)*facet_normal(el,kk)
              end do
            end do
          end if

          if (any(nsum /= 0.0_rkind)) then
            call pde_loc%getgrad(quadpnt, solgrad)
            quadpnt%column = 1
            call pde_loc%pde_fnc(pde_loc%order)%dispersion(pde_loc, elements%material(el_id), quadpnt, tensor=K(1:D,1:D))
            ! outward Darcy flux through the face, q.n = -(K grad H).n
            qn = 0
            do j=1, D
              qn = qn - dot_product(K(j,1:D), solgrad(1:D))*nsum(j)
            end do
            if (qn < 0) seeping = .false.
          end if
        else if (hpres >= pde_loc%bc(edge_id)%value) then
          ! closed node reached the threshold: it starts seeping
          seeping = .true.
        end if
      end if

      if (seeping) then
        if (present(code)) code = 4
        if (present(value)) value = z
      else
        if (present(code)) code = 2
        if (present(value)) value = 0
      end if

    end subroutine retot_seepage
    




    subroutine retot_neumann_bc(pde_loc, el_id, node_order, value, code, array,bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use debug_tools

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
     

      integer(kind=ikind) :: i, edge_id, j
      real(kind=rkind), dimension(3) :: gravflux, bcflux
      real(kind=rkind) :: bcval, gfluxval
      integer :: i1
      
      

      if (present(value)) then
      
        edge_id = nodes%edge(elements%data(el_id, node_order))
        i = pde_loc%permut(elements%data(el_id, node_order))
        
        if (pde_loc%bc(edge_id)%file) then
          do i=1, ubound(pde_loc%bc(edge_id)%series,1)
            if (pde_loc%bc(edge_id)%series(i,1) > time) then
              if (i > 1) then
                j = i-1
              else
                j = i
              end if
              bcval = pde_loc%bc(edge_id)%series(j,2)
              EXIT
            end if
          end do
        else
          bcval = pde_loc%bc(edge_id)%value
        end if
    
        value = bcval

      end if
      
      if (present(code)) then
        code = 2
      end if


    end subroutine retot_neumann_bc
    
    subroutine retot_atmospheric(pde_loc, el_id, node_order, value, code, array,bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
      
      
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      real(kind=rkind) :: theta, rain, evap, h
      integer(kind=ikind) :: i, edge_id, j
      
      
      
      if (present(code)) then
        code = 2
      end if
      
      if (present(value)) then
        edge_id = nodes%edge(elements%data(el_id, node_order))

        i = pde_loc%permut(elements%data(el_id, node_order))

        if (pde_loc%bc(edge_id)%file) then
          do i=1, ubound(pde_loc%bc(edge_id)%series,1)
            if (pde_loc%bc(edge_id)%series(i,1) > time) then
              if (i > 1) then
                j = i-1
              else
                j = i
              end if
              rain = pde_loc%bc(edge_id)%series(j,2)
              evap = pde_loc%bc(edge_id)%series(j,3)
              EXIT
            end if
          end do
        else
          print *, "atmospheric boundary must be time dependent, check record for the boundary", edge_id
          ERROR STOP
        end if
	
	
        quadpnt%type_pnt = "ndpt"
        quadpnt%order = elements%data(el_id,node_order)
        quadpnt%column = 3
        layer = elements%material(el_id)
        theta =  pde_loc%mass(1)%val(pde_loc,layer, quadpnt)
        quadpnt%preproc = .true.
        quadpnt%column = 1
        h = pde_loc%getval(quadpnt)
        if ( h < h_crit_low .OR. theta < theta_crit ) evap = 0
        if ( h >= h_crit_high) rain = 0
        
        value = rain + evap

      end if
      
      
    end subroutine retot_atmospheric
    
    
    !> if h > 0 it becomes Dirichlet condition h=0, similar to seepage face
    !! solution for VUMOP runoff simulator
    !! the state when rain finishes and it starts to evaporate again is not implemented here
    !! use with a caution
    !<
    subroutine retot_atmosphericv2(pde_loc, el_id, node_order, value, code, array,bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in)  :: el_id, node_order
      real(kind=rkind), intent(out), optional    :: value
      integer(kind=ikind), intent(out), optional :: code
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      logical, save :: turned_on = .true.
      
      
      
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer
      real(kind=rkind) :: theta, rain, evap, h
      integer(kind=ikind) :: i, edge_id, j
      
      
      if (present(code)) code = 2



      if (.not. turned_on) then
        if (present(value)) value = 0
        if (present(code)) code = 4
        
        RETURN
      end if

!      print *, present(value)

      if (present(value) .and. turned_on) then
        quadpnt%preproc = .true.
        quadpnt%column = 1
        quadpnt%type_pnt = "ndpt"
        quadpnt%order = elements%data(el_id,node_order)
        h = pde_loc%getval(quadpnt)

        if ( h >= h_crit_high) then
          value = 0
          if (present(code)) code = 4
          turned_on = .false.
          RETURN
        end if

        if ( h < h_crit_low ) evap = 0
        
        
        edge_id = nodes%edge(elements%data(el_id, node_order))

        i = pde_loc%permut(elements%data(el_id, node_order))

        if (pde_loc%bc(edge_id)%file) then
          do i=1, ubound(pde_loc%bc(edge_id)%series,1)
            if (pde_loc%bc(edge_id)%series(i,1) > time) then
              if (i > 1) then
                j = i-1
              else
                j = i
              end if
              rain = pde_loc%bc(edge_id)%series(j,2)
              evap = pde_loc%bc(edge_id)%series(j,3)
              EXIT
            end if
          end do
        else
          print *, "atmospheric boundary must be time dependent, check record for the boundary", edge_id
          ERROR STOP
        end if
	
	
        quadpnt%type_pnt = "ndpt"
        quadpnt%order = elements%data(el_id,node_order)
        quadpnt%column = 3
        layer = elements%material(el_id)
!        theta =  pde_loc%mass(1)%val(pde_loc,layer, quadpnt)
        quadpnt%preproc = .false.
        quadpnt%column = 1
 
                
        value = rain + evap

      end if
      
      
    end subroutine retot_atmosphericv2
    
    !> Free drainage (unit hydraulic gradient), see geom_tools::freedrainage_flux:
    !! value = (K e_z).n_out, positive = inflow, i.e. -K_zz (outflow) at a bottom boundary
    subroutine retot_freedrainage(pde_loc, el_id, node_order, value, code, array,bcpts) 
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
      real(kind=rkind), dimension(:), intent(out), optional :: array
      type(bcpts_str), intent(in), optional :: bcpts
      
      real(kind=rkind), dimension(3,3) :: K
      type(integpnt_str) :: quadpnt
      integer(kind=ikind) :: layer, D

      if (present(value)) then
        quadpnt%type_pnt = "ndpt"
        quadpnt%column = 2
        quadpnt%order = elements%data(el_id, node_order)
        layer = elements%material(el_id)
        D = drutes_config%dimen
        call pde_loc%pde_fnc(pde_loc%order)%dispersion(pde_loc, layer, quadpnt, tensor=K(1:D,1:D))
        ! in 1D the vertical component of the column axis is cos(angle) of the element's material
        value = freedrainage_flux(K(1:D,1:D), el_id, node_order, bcpts, &
                cos1D=cos(4*atan(1.0_rkind)/180.0_rkind*vgset(elements%material(el_id))%anisoangle(1)))
      end if
      
      if (present(code)) then
        code = 2
      end if

    end subroutine retot_freedrainage
    
    


    subroutine retot_initcond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use re_constitutive
      use geom_tools
      use core_tools
      use read_inputs

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value


      D = drutes_config%dimen
      if (cut(vgset(1_ikind)%icondtype) == "input") then
        call map1d2dJ(pde_loc,"drutes.conf/water.conf/hini.in", correct_h = .false.)
        RETURN  
      end if
      
      if (cut(vgset(1_ikind)%icondtype) == "ifile") then
        call read_icond(pde_loc, "drutes.conf/water.conf/RE_init.in")
        do i=1, nodes%kolik
          pde_loc%solution(i) = pde_loc%solution(i) + nodes%data(i,D)
        end do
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
            select case (vgset(layer)%icondtype)
              case("H_tot")
                pde_loc%solution(k) = vgset(layer)%initcond !+ nodes%data(k,1)
              case("hpres")
                pde_loc%solution(k) = vgset(layer)%initcond + nodes%data(k,D)
              case("theta")
                value = inverse_vangen(pde_loc, layer, x=(/vgset(layer)%initcond/))
                pde_loc%solution(k) = value + nodes%data(k,D)
            end select
          end if
        end do   
      end do
      
      
  

    end subroutine retot_initcond
    
    
    subroutine iconddebouss(pde_loc)
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use re_constitutive
      use core_tools
      use debug_tools
      
      class(pde_str), intent(in out) :: pde_loc
      
      real(kind=rkind), dimension(:,:), allocatable :: boussdata, slopesdata
      real(kind=rkind), dimension(:), allocatable :: ndheight
      
      integer(kind=ikind) :: i, counter, j
      
      integer, dimension(2) :: fileid
      real(kind=rkind) :: tmp, dx, slope
      integer :: ierr
      
           
      call find_unit(fileid(1), 200)
      open(unit=fileid(1), file="drutes.conf/boussinesq.conf/iconds/slopes.csv", action="read", status="old")
      
      call find_unit(fileid(2), 200)
      open(unit=fileid(2), file="drutes.conf/boussinesq.conf/iconds/bouss_water_table-1.dat", action="read", status="old")
      
      counter=0
      do 
        read(unit=fileid(1), fmt=*, iostat=ierr) tmp
        if (ierr == 0) then
          counter = counter+1
        else
          exit
        end if
      end do
      
      allocate(slopesdata(counter,3))
      
      close(fileid(1))
      open(unit=fileid(1), file="drutes.conf/boussinesq.conf/iconds/slopes.csv", action="read", status="old")
      
      
      do i=1, ubound(slopesdata,1)
        read(fileid(1), fmt=*) slopesdata(i,:)
      end do
      
      counter=0
      do 
        read(unit=fileid(2), fmt=*, iostat=ierr) tmp
        if (ierr == 0) then
          counter = counter+1
        else
          exit
        end if
      end do
      
      allocate(boussdata(counter,2))
      
      close(fileid(2))
      open(unit=fileid(2), file="drutes.conf/boussinesq.conf/iconds/bouss_water_table-1.dat", action="read", status="old")
      
      do i=1, ubound(boussdata,1)
        read(fileid(2), fmt=*) boussdata(i,:)
      end do
      boussdata(:,1) = 560 - boussdata(:,1)
      

      allocate(ndheight(nodes%kolik))
      do i=1, nodes%kolik
        do j=1, ubound(slopesdata,1) -1
          if (nodes%data(i,1) >=slopesdata(j,1) .and. nodes%data(i,1) < slopesdata(j+1,1))  then
            slope = slopesdata(j,2)
            dx = nodes%data(i,1) - slopesdata(j,1)
            ndheight(i) = dx*slope + slopesdata(j,3)
            EXIT
          end if
        end do
      end do
      

      
      do i=1, nodes%kolik
        do j=1, ubound(boussdata,1) - 1
          if (nodes%data(i,1) >=boussdata(j+1,1) .and. nodes%data(i,1) < boussdata(j,1) ) then!.or. &
          !j==ubound(boussdata,1) -1) then
            slope = (boussdata(j+1,2) - boussdata(j,2))/  (boussdata(j+1,1) - boussdata(j,1))
            pde_loc%solution(i) = boussdata(j+1,2) + (nodes%data(i,1)-boussdata(j+1,1))*slope + ndheight(i)
            EXIT
          end if
        end do
        if (nodes%data(i,1) > boussdata(1,1)) then
          print *, maxval(nodes%data(:,1)), maxval(boussdata(:,1))
          STOP
        end if
      end do
	  
    
    end subroutine iconddebouss

end module re_total

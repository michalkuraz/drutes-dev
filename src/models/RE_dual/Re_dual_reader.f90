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

!> \file Re_dual_reader.f90
!! \brief This module contains subroutines that read input information from config files and additional input files
!<

module Re_dual_reader
  public :: Re_dual_readm,Re_dual_readf, Re_dual_var
  
  contains
    subroutine Re_dual_var()
     use typy
     use globals
     use global_objs
     use core_tools
     use dual_globals
     use readtools
     use pde_objs
     use debug_tools
     
      integer :: i_err, i, j, file_dual
      integer(kind=ikind) :: layers
      real(kind=rkind)::inicond
      character(len=4096) :: msg	
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !input pars
      
      ! all materials in dual.conf
      call find_unit(file_dual, 300)
      open(unit=file_dual, file="drutes.conf/REdual/dual.conf", action="read", status="old", iostat=i_err)
      if (i_err /= 0) then
        print *, "missing dual.conf file in drutes.conf/REdual"
        ERROR STOP
      end if 
      
      write(msg, *) "define method of evaluation of constitutive functions for the Richards equation", new_line("a"), &
      "   0 - direct evaluation (not recommended, extremely resources consuming due to complicated exponential functions)", &
      new_line("a"), &
      "   1 - function values are precalculated in program initialization and values between are linearly approximated"

      
      call fileread(drutes_config%fnc_method, file_dual, ranges=(/0_ikind,1_ikind/),errmsg=msg)
      
      call fileread(maxpress, file_dual, ranges=(/-huge(0.0_rkind), huge(0.0_rkind)/), &
      errmsg="set some positive nonzero limit for maximal suction pressure (think in absolute values) ")
      maxpress = abs(maxpress)
      
      call fileread(drutes_config%fnc_discr_length, file_dual, ranges=(/tiny(0.0_rkind), maxpress/),  &
      errmsg="the discretization step for precalculating constitutive functions must be positive and smaller &
      then the bc")

      call fileread(disttozero,file_dual,ranges=(/-huge(0.0_rkind), huge(0.0_rkind)/)&
      , errmsg="specify distance to origin 0. This can be negative or positive")
      
      !number of materials, must be equal to the number of materials of the mesh
      write(msg, fmt=*) "ERROR!! incorrect number of materials in drutes.conf/REdual/dual.conf  &
        the mesh defines", maxval(elements%material), "materials."
        
      call fileread(layers, file_dual, ranges=(/1_ikind*maxval(elements%material),1_ikind*maxval(elements%material)/), &
        errmsg=trim(msg))
      

      ! now that we know the number of layers/materials, let's allocate van genuchten matrices 
      ! vgmatrix, vgexchange and vgfracture all come from dual_globals, exchange contains specific exchange parameters
      
      if (.not. allocated(vgmatrix)) then
        allocate (vgmatrix(layers))
        do i=1, layers
            allocate(vgmatrix(i)%Ks_local(drutes_config%dimen))
            allocate(vgmatrix(i)%Ks(drutes_config%dimen, drutes_config%dimen))	  
            if(drutes_config%dimen>1) then
                j = max(1,drutes_config%dimen-1)
                allocate(vgmatrix(i)%anisoangle(j))	
            else
                allocate(vgmatrix(i)%anisoangle(1))
            end if		
        end do
      end if
      
      if (.not. allocated(vgexchange)) then
        allocate (vgexchange(layers))
        do i=1, layers
            allocate(vgexchange(i)%Ks_local(drutes_config%dimen))
            allocate(vgexchange(i)%Ks(drutes_config%dimen, drutes_config%dimen))	  
            if(drutes_config%dimen>1) then
                j = max(1,drutes_config%dimen-1)
                allocate(vgexchange(i)%anisoangle(j))	
            else
                allocate(vgexchange(i)%anisoangle(1))
            end if			
        end do
      end if
      
      if (.not. allocated(exchange)) then
	    allocate(exchange(layers))
      end if
      
      if (.not. allocated(vgfracture)) then
        allocate (vgfracture(layers))
        do i=1, layers
            allocate(vgfracture(i)%Ks_local(drutes_config%dimen))
            allocate(vgfracture(i)%Ks(drutes_config%dimen, drutes_config%dimen))	  
            if(drutes_config%dimen>1) then
                j = max(1,drutes_config%dimen-1)
                allocate(vgfracture(i)%anisoangle(j))	
            else
                allocate(vgfracture(i)%anisoangle(1))
            end if			
        end do
      end if
      
     
      ! Matrix
      do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgmatrix(i)%alpha, vgmatrix(i)%n, &
                            vgmatrix(i)%Ths, vgmatrix(i)%Thr, vgmatrix(i)%Ss
        vgmatrix(i)%m=1.0_rkind-1.0/vgmatrix(i)%n
        if (i_err /= 0) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "HINT: You don't seem to have defined a sufficient number of van Genuchten &
           parameters for all >> matrix << layers!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
      end do
      
    
      do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgmatrix(i)%anisoangle, vgmatrix(i)%Ks_local(:)
        if (i_err /= 0) then
          print *, "HINT: specify the anisotropy angle(s) and the saturated conductivities (D values) of the &
          >> matrix << layers"
          call file_error(file_dual)
        end if
        
        if(drutes_config%dimen>1) then
            call set_tensor(vgmatrix(i)%Ks_local(:), vgmatrix(i)%anisoangle(:),  vgmatrix(i)%Ks)
	  	 
        else
            vgmatrix(i)%Ks(1,1)=vgmatrix(i)%Ks_local(1)
        end if	  
      end do


      ! Fracture
      do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgfracture(i)%alpha, vgfracture(i)%n,  &
                            vgfracture(i)%Ths, vgfracture(i)%Thr, vgfracture(i)%Ss
        vgfracture(i)%m=1.0_rkind-1.0/vgfracture(i)%n
        if (i_err /= 0) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "HINT: You don't seem to have defined a sufficient number of van Genuchten &
           parameters for all >> fracture << layers!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
      end do
      
      do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgfracture(i)%anisoangle, vgfracture(i)%Ks_local(:)
        if (i_err /= 0) then
          print *, "HINT: specify the anisotropy angle(s) and the saturated conductivities (D values) of the &
          >> fracture << layers"
          call file_error(file_dual)
        end if
        if(drutes_config%dimen>1) then
            call set_tensor(vgfracture(i)%Ks_local(:), vgfracture(i)%anisoangle(:),  vgfracture(i)%Ks)
        else
            vgfracture(i)%Ks(1,1)=vgfracture(i)%Ks_local(1)
        end if	  
      end do
      
      ! exchange
      call fileread(coup_model, file_dual, ranges=(/1_ikind, 5_ikind/), &
      errmsg="Select model for exchange term, valid selections are (integer): 1,2,3,4,5 ")
    
      do i=1,layers
        call comment(file_dual)
        ! order as documented in dual.conf: a, gamma, beta, fracture weight
        read(unit=file_dual, fmt= *, iostat=i_err) exchange(i)%a, exchange(i)%gam_par,&
        exchange(i)%beta, exchange(i)%weightf
	    exchange(i)%weightm=1.0_rkind-exchange(i)%weightf
        if (i_err /= 0) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "HINT: You don't seem to have defined a sufficient number of Exchange &
           parameters for all >> exchange << layers!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
        if(exchange(i)%weightf>1.0_rkind) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "The fracture weight cannot be greater than 1!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
        if(exchange(i)%weightf<0.0_rkind) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "The fracture weight cannot be negative!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
        if(exchange(i)%a <= 0.0_rkind) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "The distance a from the fracture to the center of the matrix block must be positive!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
      end do
      


    if(coup_model<4) then

     do i=1,layers
        call comment(file_dual)
        ! a single value Kas (only the first component is used by the coupling terms)
        read(unit=file_dual, fmt= *, iostat=i_err) vgexchange(i)%Ks_local(1)
        vgexchange(i)%Ks_local(:) = vgexchange(i)%Ks_local(1)
        vgexchange(i)%anisoangle=0.0_rkind
        if(drutes_config%dimen>1) then
            call set_tensor(vgexchange(i)%Ks_local(:), vgexchange(i)%anisoangle(:),  vgexchange(i)%Ks)
        else
            vgexchange(i)%Ks(1,1)=vgexchange(i)%Ks_local(1)
        end if

        if (i_err /= 0) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "HINT: You don't seem to have defined a sufficient number of van Genuchten &
           parameters for all >> exchange << layers!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
      end do
    else
    ! assigning dummy variables
      do i=1,layers
        vgexchange(i)%Ks_local(:)=1.0_rkind
        vgexchange(i)%anisoangle=0.0_rkind
        if(drutes_config%dimen>1) then
            call set_tensor(vgexchange(i)%Ks_local(:), vgexchange(i)%anisoangle(:),  vgexchange(i)%Ks)
        else
            vgexchange(i)%Ks(1,1)=vgexchange(i)%Ks_local(1)
        end if
      end do
    end if
    
    if(coup_model<3) then
     do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgexchange(i)%alpha, vgexchange(i)%n
        vgexchange(i)%m=1.0_rkind-1.0_rkind/vgexchange(i)%n
        if (i_err /= 0) then
          print *, "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"
          print *, "HINT: You don't seem to have defined a sufficient number of van Genuchten &
           parameters for all >> exchange << layers!"
          print *, "----------------------------------------"
          call file_error(file_dual)
        end if
      end do
     else
    
    ! assigning dummy variables
      do i=1,layers
        vgexchange(i)%alpha=1.0_rkind
        vgexchange(i)%n=1.0_rkind
        vgexchange(i)%m=1.0_rkind-1.0_rkind/vgexchange(i)%n
      end do
    end if

            
      ! initial conditions
      
      do i=1,layers
        call comment(file_dual)
        read(unit=file_dual, fmt= *, iostat=i_err) vgmatrix(i)%initcond, vgmatrix(i)%icondtype
        vgfracture(i)%initcond= vgmatrix(i)%initcond
        vgfracture(i)%icondtype= vgmatrix(i)%icondtype
      end do
      
      close(file_dual)

    end subroutine Re_dual_var
    
    subroutine Re_dual_readm(pde_loc)
      use typy
      use globals
      use global_objs
      use core_tools
      use dual_globals
      use readtools
      use pde_objs
      class(pde_str), intent(in out) :: pde_loc
      integer :: i_err, file_bc
      integer(kind=ikind) :: dim_bc
      pde_loc%problem_name(1) = "Re_dual_totH_m"
      pde_loc%problem_name(2) = "Richards' equation"

      pde_loc%solution_name(1) = "pressure_head_m" !file output name
      pde_loc%solution_name(2) = "h  [L]" ! caption

      pde_loc%flux_name(1) = "flux_m"  
      pde_loc%flux_name(2) = "Darcian flow [L.T^{-1}]"

      allocate(pde_loc%mass_name(1,2))
      pde_loc%mass_name(1,1) = "theta_m"
      pde_loc%mass_name(1,2) = "theta [-]"
      pde_loc%mfswitch= "m"
      pde_loc%print_mass = .true.
    ! boundary values
    
            call find_unit(file_bc, 400)
      open(unit = file_bc,file = "drutes.conf/REdual/dual_bc.conf", action = "read", status = "old", iostat = i_err)
      if (i_err > 0) then
        print *, "something is wrong with your input"
      else if(i_err < 0) then
        print*, "end of file reached"
      end if 
      if (i_err /= 0) then
        print *, "missing boundary condition for dual permeability problem"
        ERROR STOP
      end if  
      call fileread(dim_bc, file_bc, ranges=(/1_ikind, huge(1_ikind)/), &
      errmsg="at least one boundary must be specified (and no negative values here)")
      call fileread(infweight, file_bc, ranges=(/0.0_rkind, 1.0_rkind/), &
      errmsg="missing or incorrect infiltration weight (0 <= weight <= 1). Needs to be there even if you're not &
      using boundary type 4 or 5")
      
      call readbcvals(picard_tol=pde_loc%picard_tol, unitW=file_bc,struct=pde_loc%bc,dimen=dim_bc,dirname = "drutes.conf/REdual/")

      close(file_bc)
      
    end subroutine Re_dual_readm		

    subroutine Re_dual_readf(pde_loc)
      use typy
      use globals
      use global_objs
      use core_tools
      use dual_globals
      use readtools
      use pde_objs
      class(pde_str), intent(in out) :: pde_loc
      integer :: i_err, file_bc
      integer(kind=ikind) :: dim_bc
      pde_loc%problem_name(1) = "Re_dual_totH_f"
      pde_loc%problem_name(2) = "Richards' equation"

      pde_loc%solution_name(1) = "pressure_head_f" !file output name
      pde_loc%solution_name(2) = "h  [L]" ! caption

      pde_loc%flux_name(1) = "flux_f"  
      pde_loc%flux_name(2) = "Darcian flow [L.T^{-1}]"

      allocate(pde_loc%mass_name(1,2))
      pde_loc%mass_name(1,1) = "theta_f"
      pde_loc%mass_name(1,2) = "theta [-]"
      pde_loc%mfswitch= "f"
      pde_loc%print_mass = .true.
    ! boundary values
      call find_unit(file_bc, 400)
      open(unit = file_bc,file = "drutes.conf/REdual/dual_bc.conf", action = "read", status = "old", iostat = i_err)
      if (i_err > 0) then
        print *, "something is wrong with your input"
      else if(i_err < 0) then
        print*, "end of file reached"
      end if 
      if (i_err /= 0) then
        print *, "missing boundary condition for dual permeability problem"
        ERROR STOP
      end if  
      call fileread(dim_bc, file_bc, ranges=(/1_ikind, huge(1_ikind)/), &
      errmsg="at least one boundary must be specified (and no negative values here)")
      call fileread(infweight, file_bc, ranges=(/0.0_rkind, 1.0_rkind/), &
      errmsg="missing or incorrect infiltration weight (0 <= weight <= 1). Needs to be there even if you're not &
      using boundary type 4 or 5")
      
      call readbcvals(picard_tol=pde_loc%picard_tol, unitW=file_bc,struct=pde_loc%bc,dimen=dim_bc,dirname = "drutes.conf/REdual/")

      close(file_bc)
      
      
    end subroutine Re_dual_readf
        
end module Re_dual_reader

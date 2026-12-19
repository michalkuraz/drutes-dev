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

!> \file read_inputs.f90
!! \brief Reader for input global and mesh files.
!<



module read_inputs
  public :: read_global
  public :: read_1dmesh_int, read_2dmesh_int, read_2dmesh_t3d, read_2dmesh_gmsh
  public :: read_scilab
  public :: read_ArcGIS
  public :: read_icond
  

  contains
  
    subroutine read_icond(pde_loc, filename)
      use typy
      use pde_objs
      use core_tools
      use global_objs
      use readtools
      use debug_tools
      
      class(pde_str), intent(in out) :: pde_loc
      character(len=*), intent(in) :: filename
      real(kind=rkind), dimension(:), allocatable :: line
      
      integer :: fileid, ierr
      character(len=4096) :: msg
      integer(kind=ikind) :: i,j
      
      open(newunit=fileid, file=cut(filename), status="old", action="read", iostat=ierr)
            
      if (ierr /= 0) then
        write(msg,*) "Unable to open file:", filename, new_line("a"), "File does not EXIST!!!"
        call file_error(fileid, msg)
      end if
      
      allocate(line(drutes_config%dimen+2))
      
      do i=1, nodes%kolik 
        call fileread(line, fileid, checklen=.true.)
        do j=1, drutes_config%dimen
          if (abs(line(j+1) - nodes%data(i,j)) > 100*epsilon(line(1)) ) then
            call file_error(fileid, "Your file with initial data doesn't match with your mesh file, exiting...")
          end if
        end do
        
        pde_loc%solution(i) = line(2+drutes_config%dimen)
      end do
      
    
    end subroutine read_icond
    

    subroutine read_global()
      use globals
      use globals1D
      use globals2D
      use typy
      use core_tools
      use readtools
      use pde_objs
      use objfnc

      integer(kind=ikind) :: i, j, n, ierr
      real(kind=rkind), dimension(3) :: tmp
      !> test whether the time units line holds a number (old global.conf with the Picard tolerance)
      integer :: ierr_tol
      !> line with the maximum number of iterations and the depth of the Anderson acceleration
      character(len=256) :: itline
      real(kind=rkind) :: tmp_tol
      character(len=4096) :: filename
      character(len=8192) :: msg
      character(len=256), dimension(13) :: probnames
      character(len=2) :: dimensions
      

      
       write(msg, *) "Incorrect option for problem type, the available options are:", new_line("a"),  new_line("a"), new_line("a"),&
        "   RE = Richards equation, primary solution is total hydraulic head H",&
        new_line("a"), new_line("a"),  &
        "   REstd = Richards equation, primary solution is pressure head h, DISABLED, use RE", &
        new_line("a"), new_line("a"),  &
        "   boussi = Boussinesq equation for sloping land (1877)", &
        new_line("a"),  new_line("a"), &
        "   ADE = advection dispersion reaction equation (transport of solutes)",   &
        new_line("a"),  new_line("a"), &
        "   Re_dual = Richards equation dual porosity with total hydraulic head", &
        new_line("a"),  new_line("a"), &
        "   heat = Heat conduction equation (Sophoclea, 1979)", &
        new_line("a"),  new_line("a"), &
        "   LTNE = Local Thermal Non-Equilibrium heat transport model (in development)", &
        new_line("a"),  new_line("a"), &
        "   freeze = Richards equation with freezing/thawing processes (in development)", &
        new_line("a"),  new_line("a"), &
        "   ICENE = Richards equation with non-equilibirum ice phase (in development)", &
        new_line("a"),  new_line("a"), &
        "   kinwave = Kinematic wave equation for 2D catchments", &
                new_line("a"),  new_line("a"), &
        "   REevap = Richards equation coupled with heat equation, phase changes due evaporation, vapour flow (in development)", &
        new_line("a"),  new_line("a"), &
        "   ADEnc = Advection dispersion equation with fluxes from netcdf (mHM simulation) (in development)", &
         new_line("a")
        
	

      probnames(1) = "REtest"
      probnames(2) = "RE"
      probnames(3) = "boussi"
      probnames(4) = "ADE"
      probnames(5) = "Re_dual" 
      probnames(6) = "heat"
      probnames(7) = "REstd" 
      probnames(8) = "LTNE"
      probnames(9) = "freeze"
      probnames(10) = "kinwave"
      probnames(11) = "REevap"
      probnames(12) = "ICENE"
      probnames(13) = "ADEnc"
      
	
      call fileread(drutes_config%name, file_global, trim(msg), options=probnames)

      ! the pressure head form of the Richards equation is disabled: its Neumann condition
      ! (re_constitutive::re_neumann_bc) does not deliver the prescribed flux, use RE (total hydraulic head form)
      if (cut(drutes_config%name) == "REstd") then

        call file_error(file_global, "The model REstd (Richards equation in pressure head form) is disabled, &
                        &its Neumann boundary condition does not deliver the prescribed flux. &
                        &Use RE (Richards equation in total hydraulic head form) instead.")

      end if

      call fileread(dimensions, file_global, options=(/"1 ","2 ","2r","3 "/))
      
      select case(cut(dimensions))
        case("1","2", "3")
          read(dimensions,'(I10)') drutes_config%dimen
        case("2r")
          drutes_config%dimen=2
          drutes_config%rotsym=.true.
      end select
      
      if (drutes_config%name == "boussi" .and. drutes_config%dimen > 1) then
        write(msg, fmt=*) "You have selected Boussinesq equation, Boussinesq equation originates from Dupuit &
		   approximation, and so it is assumed for 1D only!!!", new_line("a"), &
		   "    But your domain was specified for: ", drutes_config%dimen, "D"
        call file_error(file_global, msg)
      end if
      

      write(unit=msg, fmt=*) "INCORRECT mesh type definition", new_line("a"), &
       "the available options are: 1 - internal mesh generator" , new_line("a"), &
       "   (very simple uniform meshes, for debuging only", new_line("a"), &
       "                           2 - t3d mesh generator", new_line("a"), &
       "                           3 - gmsh mesh generator", new_line("a"), &
       "                           4 - ARCgis (use only for kinematic wave)"

      call fileread(drutes_config%mesh_type, file_global,msg,ranges=(/1_ikind,4_ikind/))
      
      if (drutes_config%mesh_type == 4 .and. cut(drutes_config%name) /= "kinwave") then
        write(msg, fmt=*) "Your mesh type is ArcGIS input, which is allowed only for &
                            kinematic wave equation (name = kinwave)"
        call file_error(file_global, msg)
      end if
      
      ! maximum number of iterations, optionally followed by the depth of the Anderson acceleration
      call fileread(itline, file_global)

      read(unit=itline, fmt=*, iostat=ierr_tol) max_itcount, aa_depth

      if (ierr_tol /= 0) then

        aa_depth = 0

        read(unit=itline, fmt=*, iostat=ierr_tol) max_itcount

      end if

      if (ierr_tol /= 0 .or. max_itcount < 1) then

        call file_error(file_global, "maximal number of iterations must be positive, greater than 1, &
          &and smaller than the maximal number your computer can handle :)")

      end if

      if (aa_depth < 0) then

        call file_error(file_global, "the depth of the Anderson acceleration (the second value after the maximum &
          &number of iterations) must be 0 (standard Picard method) or positive")

      end if
      
      call fileread(time_units, file_global)

      ! global.conf written before December 2026 has the tolerance of the Picard method on this line, the time
      ! units follow on the next one: a number here is that tolerance
      read(unit=time_units, fmt=*, iostat=ierr_tol) tmp_tol

      if (ierr_tol == 0) then

        call file_error(file_global, "this global.conf still defines the tolerance of the Picard method (the &
          &value reported above, after the maximum number of iterations), the time units were expected here. Since December &
          &2026 the tolerance is defined for each equation separately, as the largest change of its solution &
          &between two iterations (L-infinity norm, in the units of the solution), in the model configuration &
          &file, on the line just before the boundary conditions (e.g. drutes.conf/water.conf/matrix.conf, &
          &drutes.conf/heat/heat.conf, drutes.conf/ADE/contaminant.conf). Remove the tolerance from global.conf &
          &and add it to the configuration file(s) of your model, see the files shipped with DRUtES.")

      end if
      
      call fileread(init_dt, file_global, ranges=(/tiny(0.0_rkind), huge(0.0_rkind)/),&
      errmsg="initial time step must be positive, and smaller than the maximal number your computer can handle :)")
      
      call fileread(end_time, file_global, ranges=(/init_dt, huge(tmp(1))/), &
      errmsg="end time must be greater than the minimal time step, and smaller than the maximal number your computer can handle :)")
      
      
      call fileread(dtmin, file_global, ranges=(/0.0_rkind, init_dt/), &
      errmsg="minimal time step must be positive, and smaller than the initial time step")
      
      call fileread(dtmax, file_global, ranges=(/dtmin, huge(tmp(1))/), &
       errmsg="maximal time step must be greater than the minimal time step, &
		  and smaller than the maximal number your computer can handle :)")
      
      
      write(msg, fmt=*) "methods for observation time print could be only", new_line('a'), &
	     "	1 - adjust time stepping to observation time values",  new_line('a'), &
	     "	2 - linearly interpolate solution between two consecutive solutions (recommended)"
      
      call fileread(observe_info%method, file_global, ranges=(/1_ikind, 2_ikind/), errmsg=msg)
      
      write(msg, fmt=*) "set correct name for the observation time outputs format", new_line('a'), &
      	"	scil - scilab output files",  new_line('a'), &
      	"	pure - just raw data with nodes IDs and FEM coefficients", new_line('a'), &  
      	" gmsh - gmsh output files", new_line('a'), &
        " csv - when csv enabled, then also outputs for observation points affected"
      
      call fileread(observe_info%fmt, file_global, options=(/"scil", "pure", "gmsh", "csv "/))
      
      if ((observe_info%fmt == "gmsh" .or. observe_info%fmt == "scil") .and. drutes_config%dimen<2) then
		write(msg, fmt=*) "incorrect format for observation files outputs, your problem dimension is 1D", &
		 new_line("a"), "the only supported output file format is pure, you defined:", observe_info%fmt
		 call file_error(file_global, msg)
	  end if
      
      
      call fileread(observe_info%anime, file_global)
      
      if (observe_info%anime) then
        call fileread(observe_info%nframes, file_global, ranges=(/1_ikind, huge(1_ikind)/), &
        errmsg="number of frames for animation must be greater than zero &
        and smaller than the maximal number your computer can handle :)")
      else
	     observe_info%nframes = 0
      end if
      
      call fileread(n, file_global)

      allocate(observe_time(n + observe_info%nframes))
      
      if (.not. observe_info%anime) then
	
        write(msg, *) "HINT 1: check number of the observation time values", new_line('a'), &
	       "HINT 2: You have selected [n] (not) to create animation frames, have you commented out the required number of frames?" , & 
	         new_line('a')
      else
        write(msg, *) "HINT: check number of the observation time values"
      end if
      
      
      do i=1, n
      	call fileread(observe_time(i)%value, file_global, errmsg=msg)
      end do
      

      ! reads the observation points number
      call fileread(n, file_global,ranges=(/0_ikind, huge(1_ikind)/), &
	     errmsg="number of observation times cannot be negative :)")
      
      allocate(observation_array(n))   
      
       if (.not. observe_info%anime) then
	
	        write(msg, *) "HINT 1: check number of the observation point values", new_line('a'), &
             "   HINT 2: check number of the observation points coordinates" , new_line('a'), &
             "   HINT 3: You have selected [n] (not) to create animation frames, have you commented out the &
                required number of frames?" , &
		          new_line('a')
      else
        write(msg, *)  "HINT 1: check number of the observation point values", new_line('a'), &
         "HINT 2: check number of the observation points coordinates" , new_line('a')
      end if     
      
      do i=1,n
      	allocate(observation_array(i)%xyz(drutes_config%dimen))
      end do
      
      
      do i=1,n
	     call fileread(observation_array(i)%xyz(:), file_global, errmsg=msg, checklen=.true.)
      end do  
      !----
      
      ! reads coordinates with measured points
      call fileread(n, file_global, errmsg="Incorrect number of points with measurement data.")

      allocate(measured_pts(n))
      do i=1, n
	       allocate(measured_pts(i)%xyz(drutes_config%dimen))
      end do
      
      do i=1, n
	       call fileread(measured_pts(i)%xyz(:), file_global, errmsg="HINT: check coordinates of the points with measurement data")
      end do  
      
      call fileread(solve_bcfluxes, file_global, errmsg="Set [y/n] to specify if you want to compute boundary fluxes")
      
      write(msg, *) "set correct value for the terminal outputs", new_line("a"), "     0 - standard output", &
    	new_line("a"),  "     1 - everything goes to out/screen.log", new_line("a"), &
  	"    -1 - everything goes to /dev/null (use only on Linux based systems (I have no idea what will happen in MAC OS X))"
      call fileread(print_level, file_global, ranges=(/-1_ikind, 1_ikind/), errmsg=msg)
      

      call fileread(i=drutes_config%it_method, fileid=file_global, ranges=(/0_ikind,3_ikind/),&
	       errmsg="you have selected an improper iteration method")
      
      write(msg, *) "Define method of time integration", new_line("a"), &
      "   0 - steady state problem", &
           new_line("a"), &
      "   1 - unsteady problem with lumped (diagonal) capacity matrix (recommended)", new_line("a"), &
      "   2 - unsteady problem with consistent capacity matrix"
      
      
      call fileread(pde_common%timeint_method, file_global, ranges=(/0_ikind,2_ikind/), errmsg=msg)
      
      call fileread(objval%compute, file_global, errmsg="Set correct value [y/n] for evaluating objective function")
      
      call fileread(drutes_config%check4mass, file_global, & 
        errmsg="Set correct value [y/n] for evaluating integral mass balance accuracy")
      
      call fileread(drutes_config%run_from_backup, file_global, errmsg="specify [y/n] if you want to relaunch your computation")
      
      
      if (drutes_config%run_from_backup) then
      	call fileread(backup_file, file_global, errmsg="backup file not specified")
      end if
      
      call fileread(integ_method, file_global)
      
      if (integ_method/10 < 1 .or. integ_method/10 > 12 .or. modulo(integ_method,10_ikind)/=0  &
          .or. integ_method == 100 .or. integ_method == 110) then
        write(msg, *)  "The recognized integration method code names are : & 
          10, 20, 30, 40, 50, 60, 70, 80, 90, 120", new_line("a") ,&
          "10 - for single Gauss quadrature node, 120 - for 12 points Gauss quadrature", new_line("a"), &
         "Your unrecognized setup was:", integ_method
        call file_error(file_global, msg)
      end if
      
!       call fileread(debugmode, global,"specify [y/n] for debugging (development option, not recommended)" )
        

    end subroutine read_global
    
  




    subroutine read_1dmesh_int()
      use typy
      use globals
      use globals1d
      use core_tools
      use simegen
      use readtools
      use debug_tools

      integer :: ierr
      integer :: n, i, j
      character(len=1) :: ch
      character(len=4096) :: msg

      call comment(file_mesh)
      read(unit=file_mesh, fmt = *, iostat = ierr) length_1D ; if (ierr /= 0) call file_error(file_mesh)



      call comment(file_mesh)
      read(unit=file_mesh, fmt = *, iostat = ierr) n; if (ierr /= 0) call file_error(file_mesh)


      allocate(deltax_1D(0:n, 3))

      do i=1, n
        call comment(file_mesh)
        read(unit=file_mesh, fmt=*, iostat = ierr) deltax_1D(i,1), deltax_1D(i,2), deltax_1D(i,3)
        if (ierr /= 0) call file_error(file_mesh)
      end do
      
      
      
     if (abs(length_1D-abs(deltax_1d(ubound(deltax_1d,1), 3)-deltax_1d(1,2))) > 10*epsilon(deltax_1d(1,2))) then
     
        write(unit=msg, fmt=*)"incorrect definition in either:" , new_line("a"),  &
        "                          - domain length definition" ,  new_line("a") ,&
       "    or" , new_line("a"),  &
        "                          - the mesh density description values" ,  new_line("a"), &
        " " ,  new_line("a") ,&
        "in file drutes.conf/mesh/drumesh1d.conf" ,  new_line("a") ,&
        " " , new_line("a") , &
       "the mesh density description must cover (and cannot overlap) the entire domain length",  new_line("a"), &
        "-----------------------------------------------------------------------------"
        call file_error(file_mesh, msg)
      end if
      
      call comment(file_mesh)

      read(unit=file_mesh, fmt=*, iostat=ierr) n ; if (ierr /= 0) call file_error(file_mesh)

      allocate(materials_1D(n,3))

      do i=1,n
       call comment(file_mesh)
       read(unit=file_mesh, fmt=* , iostat=ierr)  materials_1D(i,:) ; if (ierr /= 0) call file_error(file_mesh)
      end do
      

      do i=1, ubound(materials_1D,1)-1
        if (abs(materials_1D(i,3)-materials_1D(i+1,2)) > epsilon(materials_1D(i+1,1))) then
          write(msg,*) "ERROR! material description does not cover the entire domain, check material id:", int(materials_1D(i+1,1))
          call file_error(file_mesh, msg)
        end if
      end do
      
      
      if (maxval(abs(materials_1D)) < length_1D) then
        write(msg, fmt=*) "ERROR! material description does not cover the entire domain", new_line("a"), new_line("a"), &
        "1. Check 1D domain length value",  new_line("a"), &
        "2. Check your number of materials, maybe it's wrong"
        call file_error(file_mesh, msg)
      end if
      	
      call simegen1D()

    end subroutine read_1dmesh_int


    subroutine read_2dmesh_int()
      use typy
      use globals
      use globals2d
      use core_tools
      use simegen
      use readtools

      integer :: ierr
      real(kind=rkind) :: width, length, density
      integer(kind=ikind) :: edges, i, proc
      real(kind=rkind), dimension(:,:,:), allocatable :: xy
      real(kind=rkind), dimension(2) :: center_coor
      

      call comment(file_mesh)
      read(unit=file_mesh, fmt=*, iostat = ierr) width; if (ierr /= 0) call file_error(file_mesh)

      call comment(file_mesh)
      read(unit=file_mesh, fmt=*, iostat = ierr) length; if (ierr /= 0) call file_error(file_mesh)
      call comment(file_mesh)

      read(unit=file_mesh, fmt=*, iostat = ierr) density; if (ierr /= 0) call file_error(file_mesh)

      call comment(file_mesh)
      
      read(unit=file_mesh, fmt=*, iostat = ierr) center_coor; if (ierr /= 0) call file_error(file_mesh)    
      
      call comment(file_mesh)
            
      read(unit=file_mesh, fmt=*, iostat=ierr) edges; if(ierr /= 0) call file_error(file_mesh)

      allocate(xy(edges,2,2))
      
      

      do i=1, edges
        call comment(file_mesh)
        read(unit=file_mesh, fmt=*, iostat = ierr) xy(i,1,:); if(ierr /= 0) call file_error(file_mesh)
        read(unit=file_mesh, fmt=*, iostat = ierr) xy(i,2,:); if(ierr /= 0) call file_error(file_mesh)
      end do
	
      call simegen2d(width, length, density, xy, center_coor)


      deallocate(xy)
    end subroutine read_2dmesh_int

!> loads mesh data files from external mesh generator and allocate required mesh structures
    subroutine read_2dmesh_t3d()
      use typy
      use globals
      use globals2D
      use core_tools
      use readtools
      use debug_tools


      integer(kind=ikind) :: i, okro, l
      real :: ch

 
  
      call comment(file_mesh)
      read(unit=file_mesh, fmt=*) ch
      call comment(file_mesh)
      read(unit=file_mesh, fmt=*) nodes%kolik, ch, elements%kolik
      call comment(file_mesh) 

      call mesh_allocater()

      do i=1, nodes%kolik
        call comment(file_mesh)
        read(unit=file_mesh, fmt=*) nodes%id(i), nodes%data(i,:), ch, ch, ch, nodes%edge(i) 
        if (nodes%edge(i) > 100) then
          CONTINUE
        else
          nodes%edge(i) = 0
        end if
      end do
      
   
    
      do i=1, elements%kolik
        call comment(file_mesh)
        read(unit=file_mesh, fmt=*) elements%id(i), elements%data(i,:), ch, ch, elements%material(i)
        elements%material(i) = elements%material(i) ! - 10000
      end do
     

      close(file_mesh)

    end subroutine read_2dmesh_t3d
    
    
    subroutine read_ArcGIS()
      use typy
      use globals
      use readtools
      use core_tools
      use debug_tools
      
      integer :: file_nodes, file_watershed, file_elements, file_river, ierr
      
      integer(kind=ikind) :: tester, counter, i, maxcnt, ibefore, j, l, kk, ll, nd, nloc
      integer(kind=ikind), dimension(4) :: ndel
      integer(kind=ikind), dimension(:), allocatable :: nd_pmt
      type(smartarray_int) :: nd_watershed

      
      
      open(newunit=file_nodes, file="drutes.conf/mesh/nodes.arcgis", status="old", action="read", iostat=ierr)
      
      if (ierr /=0 ) then
        print *, "unable to open file drutes.conf/mesh/nodes.arcgis exiting..."
        ERROR STOP
      end if
      
      open(newunit=file_watershed, file="drutes.conf/mesh/nodes.watershed", status="old", action="read", iostat=ierr)
      
      if (ierr /=0 ) then
        print *, "unable to open file drutes.conf/mesh/nodes.watershed exiting..."
        ERROR STOP
      end if
    
      open(newunit=file_elements, file="drutes.conf/mesh/elements.arcgis", status="old", action="read", iostat=ierr)
      
      if (ierr /=0 ) then
        print *, "unable to open file drutes.conf/mesh/elements.arcgis exiting..."
        ERROR STOP
      end if
      
      open(newunit=file_river, file="drutes.conf/mesh/river.arcgis", status="old", action="read", iostat=ierr)
      
      if (ierr /=0 ) then
        print *, "unable to open file drutes.conf/mesh/river.arcgis exiting..."
        ERROR STOP
      end if
      
      do 
        call comment(file_river)
        read(unit=file_river, fmt=*, iostat=ierr) i
        if (ierr == 0) then
          call elements4arcgis%elinactive%fill(i)
        else
          EXIT
        end if
      end do
      
      counter = 0
      do 
        call comment(file_nodes)
        read(file_nodes, fmt=*, iostat=ierr) tester
        if (ierr == 0) then
          counter = counter + 1
        else
          EXIT
        end if
      end do
      
      
      close(file_nodes)
      open(newunit=file_nodes, file="drutes.conf/mesh/nodes.arcgis", status="old", action="read", iostat=ierr)
      
      allocate(nodes4arcgis%data(counter,3))
      allocate(nodes4arcgis%id(counter))
      
      nodes4arcgis%kolik = counter
      
      do i=1, nodes4arcgis%kolik
        call comment(file_nodes)
        read(unit=file_nodes, fmt=*) nodes4arcgis%id(i), nodes4arcgis%data(i,:)
      end do
      
      counter = 0
      maxcnt = 0
      
      call comment(file_elements)
      
      read(file_elements, fmt=*) ibefore
      
      backspace file_elements
      
      j=1
      do
        call comment(file_elements)
        j=j+1
        read(file_elements, fmt=*, iostat=ierr) i, kk
        if (ierr == 0) then
          if ( i /= ibefore .and. j == 5 ) then
             backspace file_elements
             ibefore = i
             j = 1
             counter = counter + 1
          else if (i /= ibefore .and. j /= 5) then
            backspace file_elements
          end if
          
          if (maxcnt < i) maxcnt=i
        else
          if (j == 5) counter = counter + 1
          EXIT
        end if
      end do
      
      
  

      allocate(elements4arcgis%elpermut(maxcnt))
      
      allocate(elements4arcgis%data(maxcnt,3))

      elements%kolik = counter - elements4arcgis%elinactive%pos 

      close(file_elements)

      open(newunit=file_elements, file="drutes.conf/mesh/elements.arcgis", status="old", action="read", iostat=ierr)

      elements4arcgis%elpermut = 0
      
      do i=1, elements4arcgis%elinactive%pos
        elements4arcgis%elpermut(elements4arcgis%elinactive%data(i)) = -1
      end do

      call comment(file_elements)
      
      read(file_elements, fmt=*) ibefore
      
      backspace file_elements
      
      j = 1
      counter = 0
      i = -1
      elements4arcgis%data = -1
      do 
        call comment(file_elements)
        read(file_elements, fmt=*, iostat=ierr) i
        if (elements4arcgis%elpermut(i) /= -1) then
          backspace file_elements
          read(file_elements, fmt=*, iostat=ierr) i, ndel(j)
        end if
        
        j = j+1
        
        if (ierr == 0) then
          if ( i /= ibefore .and. j == 5) then
!            print *, "v tom", i, ibefore ; call wait()
             backspace file_elements
             j = 1
             if (elements4arcgis%elpermut(ibefore) /= -1) then
               counter = counter + 1
               do kk=1,3
                 elements4arcgis%data(counter,kk) = ndel(kk)
               end do
               elements4arcgis%elpermut(ibefore) = counter
              end if
              ibefore = i
          else if (i /= ibefore .and. j /= 5) then
            backspace file_elements
            call write_log("WARNING!, element", int1=i, text2="is not described by three nodes")
            j=1
          end if
          
        else
          if (j == 5) then
            counter = counter + 1
            do kk=1,3
              elements4arcgis%data(counter,kk) = ndel(kk)
            end do
            elements4arcgis%elpermut(ibefore) = counter
          end if
          EXIT
        end if
      end do
    
      allocate(nodes4arcgis%permut4ArcGIS(maxval(nodes4arcgis%id)))
           
      allocate(nd_pmt(maxval(nodes4arcgis%id)))
      

      nd_pmt = 0

      do i=1, nodes4arcgis%kolik
        nd_pmt(nodes4arcgis%id(i)) = i
      end do
      
      nodes4arcgis%permut4ArcGIS = 0
      
      counter = 1
      
      do i=1, ubound(elements4arcgis%data,1)
        if (elements4arcgis%data(i,1) > 0) then
          do j=1,3
            if (nodes4arcgis%permut4ArcGIS(elements4arcgis%data(i,j)) == 0) then
              nodes4arcgis%permut4ArcGIS(elements4arcgis%data(i,j)) = counter
              counter = counter + 1
            end if
          end do
        end if
      end do
      

      
      nodes%kolik = counter - 1
      
      call mesh_allocater()
      
      do i=1, elements%kolik
        do j=1,3
          elements%data(i,j) = nodes4arcgis%permut4ArcGIS(elements4arcgis%data(i,j))
        end do
      end do
      
      nodes%data = huge(nodes%data(1,1))
      
      
      do i=1, ubound(nodes4arcgis%data,1)
        nloc = nodes4arcgis%id(i)
        if (nodes4arcgis%permut4ArcGIS(nloc) /= 0) then
          nd = nodes4arcgis%permut4ArcGIS(nloc) 
          nodes%data(nd,1) = nodes4arcgis%data(i,1)
          nodes%data(nd,2) = nodes4arcgis%data(i,2)
        end if
      end do
      
      elements%material = 1
      
      do 
        call comment(file_watershed)
        read(file_watershed, fmt=*, iostat=ierr) i
        if (ierr == 0) then
          call nd_watershed%fill(i)
        else
          EXIT
        end if
      end do
      
      nodes%edge = 0
      
      do i=1, nd_watershed%pos
        nd = nodes4arcgis%permut4ArcGIS(nd_watershed%data(i))
        
        if (nd /=0) then
          nodes%edge(nd) = 101
        end if
      end do
      

    end subroutine read_ArcGIS
    
    
    subroutine read_2dmesh_gmsh()
      use typy
      use globals
      use globals2D
      use core_tools
      use readtools
      use pde_objs
      use debug_tools
      use geom_tools
      
      character(len=256) :: ch
      character(len=11) :: msh
      real(kind=rkind) :: mshfmt
      integer(kind=ikind) :: i, itmp, jtmp, itmp2, edge, nd1, nd2, i_err, k, l, j, n, id, el
      integer(kind=ikind) :: nlin, ilin, nskipped
      integer(kind=ikind), dimension(:), allocatable :: tmp_array
      logical :: use_filemat=.false., update
      integer :: file_mat
      real(kind=rkind), dimension(:,:), allocatable :: domain, smalldom
      real(kind=rkind), dimension(2) :: point
      integer(kind=ikind), dimension(:), allocatable :: excl_ids
      
      
      read(unit=file_mesh, fmt=*, iostat=i_err) msh
     
      if (i_err /= 0 .or. msh /= "$MeshFormat") then
        print *, "ERROR: file drutes.conf/mesh/mesh.msh has strange (unsupported) syntax"
        print *, "exiting from read_inputs::read_2dmesh_gmsh"
        ERROR STOP
      end if
      
      read(unit=file_mesh, fmt=*, iostat=i_err) mshfmt
      
      
      if (i_err /= 0) then 
        print *, "ERROR: file drutes.conf/mesh/mesh.msh has strange (unsupported) syntax"
        print *, "exiting from read_inputs::read_2dmesh_gmsh"
        ERROR STOP
      end if
      
      if (int(mshfmt) /= 2) then
        print *, "DRUtES supports gmsh version 2 only,"
        print *,  "launch gmsh with option -format msh2. "
        ERROR STOP
      end if

      
      do
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Nodes") EXIT
      end do
      
      read(unit=file_mesh, fmt=*) nodes%kolik

      do 
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Elements") EXIT
      end do

      read(unit=file_mesh, fmt=*) itmp
      
      elements%kolik = 0
      nlin = 0
      
      do i=1, itmp
        read(unit=file_mesh, fmt=*) ch, itmp2
        if (itmp2 == 2) then
          elements%kolik = elements%kolik + 1
        else if (itmp2 == 1) then
          nlin = nlin + 1
        end if
      end do

      ! tagged boundary lines are kept as boundary facets (see feminittools::init_bfaces)
      if (allocated(bfaces)) deallocate(bfaces)
      allocate(bfaces(nlin, 3))
      ilin = 0
      nskipped = 0
      
      call mesh_allocater()

            
      do 
        itmp = ftell(file_mesh)
        backspace(unit=file_mesh, iostat=i_err)
        jtmp = ftell(file_mesh)
        if(itmp == jtmp) EXIT
      end do
  
  
      do
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Nodes") then
          read(unit=file_mesh, fmt=*) ch
          EXIT
        end if
      end do
      
      do i=1, nodes%kolik
        read(unit=file_mesh, fmt=*) itmp,  nodes%data(i,:)
      end do
      
      do 
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Elements") then
          read(unit=file_mesh, fmt=*) ch
          EXIT
        end if
      end do
      
      jtmp = 0
      
      nodes%edge = 0
      
      do 
        read(unit=file_mesh, fmt=*, iostat=i_err) ch, itmp
        if (ch == "$EndElements") then
          EXIT
        end if
        backspace(file_mesh, iostat = i_err)
        if (i_err /= 0) then
          print *, "Something wrong with your GMSH input file"
          print *, "called from read_inputs::read_2dmesh_gmsh"
          STOP
        end if

        
        select case(itmp)
          case(1)
            read(unit=file_mesh, fmt=*) k, l, i, edge, j,  nd1, nd2
            if (i > 2) then
              call write_log("number of tags for edge must be equal 1, in mesh file it equals", int1=i)
              call write_log("update your GMSH input file!")
              allocate(tmp_array(i-1))
              backspace(file_mesh)
              read(unit=file_mesh, fmt=*) k, l, i, edge,  tmp_array,  nd1, nd2
              ! edge already holds the first (physical) tag, tmp_array holds the remaining ones
              call write_log(text="tags with positions greater than 1 were ignored")
              deallocate(tmp_array)
            end if

            nodes%edge(nd1) = edge 
            nodes%edge(nd2) = edge 

            ilin = ilin + 1
            bfaces(ilin, :) = [nd1, nd2, edge]
            
          case(15)
            ! points (physical points, "save all" meshes) carry no information for a 2D mesh
            read(unit=file_mesh, fmt=*)
            nskipped = nskipped + 1

          case(2)
            jtmp = jtmp + 1
            read(unit=file_mesh, fmt=*) k, l, i,   elements%material(jtmp), j, elements%data(jtmp,:)
            if (i /= 2) then
              call write_log("number of tags for element must be equal 2")
              call write_log("update your GMSH input file!")
              if (i > pde_common%processes + 1) then
          
              call write_log("the number of tags is greater than the number of solution components")
              
              if (allocated(tmp_array)) deallocate(tmp_array)
              
                allocate(tmp_array(i-1))
                
                backspace(file_mesh)
                read(unit=file_mesh, fmt=*) k, l, i, tmp_array, elements%material(jtmp),  elements%data(jtmp,:)
                elements%material(jtmp) = tmp_array(1)
                call write_log(text="tags with position greater than 2 were ignored")
                deallocate(tmp_array)
              else
                call write_log("the number of tags is lower than the number of solution components, I don't know what to do :(")
                      print *, "called from read_inputs::read_2dmesh_gmsh"
                error STOP
              end if
              end if
                  
            case default
              print *, "your GMSH input file contains unsupported element type:", itmp
              print *, "a 2D mesh may contain only triangles (2), lines (1) and points (15), use linear elements"
              print *, "called from read_inputs::read_2dmesh_gmsh"
              ERROR STOP
         end select
      end do

      if (nskipped > 0) then
        call write_log("gmsh point elements ignored in the 2D mesh:", int1=nskipped)
      end if

 
    end subroutine read_2dmesh_gmsh
    
    
    
    subroutine read_3dmesh_gmsh()
      use typy
      use globals
      use globals2D
      use core_tools
      use readtools
      use pde_objs
      use debug_tools
      use geom_tools
      
      character(len=256) :: ch
      character(len=11) :: msh
      real(kind=rkind) :: mshfmt
      integer(kind=ikind) :: i, itmp, jtmp, itmp2, edge, nd1, nd2, nd3, i_err, k, l, j, n, id, el
      integer(kind=ikind), dimension(:), allocatable :: tmp_array
      logical :: use_filemat=.false., update
      integer :: file_mat
      real(kind=rkind), dimension(:,:), allocatable :: domain, smalldom
      real(kind=rkind), dimension(2) :: point
      integer(kind=ikind), dimension(:), allocatable :: excl_ids
      integer(kind=ikind) :: ntri, itri, nskipped

      
      read(unit=file_mesh, fmt=*, iostat=i_err) msh
     
      if (i_err /= 0 .or. msh /= "$MeshFormat") then
        print *, "ERROR: file drutes.conf/mesh/mesh3D.msh has strange (unsupported) syntax"
        print *, "exiting from read_inputs::read_2dmesh_gmsh"
        ERROR STOP
      end if
      
      read(unit=file_mesh, fmt=*, iostat=i_err) mshfmt
      
      
      if (i_err /= 0) then 
        print *, "ERROR: file drutes.conf/mesh/mesh3D.msh has strange (unsupported) syntax"
        print *, "exiting from read_inputs::read_2dmesh_gmsh"
        ERROR STOP
      end if
      
      if (int(mshfmt) /= 2) then
        print *, "DRUtES supports gmsh version 2 only,"
        print *,  "launch gmsh with option -format msh2. "
        ERROR STOP
      end if

      
      do
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Nodes") EXIT
      end do
      
      read(unit=file_mesh, fmt=*) nodes%kolik

      do 
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Elements") EXIT
      end do

      read(unit=file_mesh, fmt=*) itmp
      
      elements%kolik = 0
      ntri = 0
      
      do i=1, itmp
        read(unit=file_mesh, fmt=*) ch, itmp2
        if (itmp2 == 4) then
          elements%kolik = elements%kolik + 1
        else if (itmp2 == 2) then
          ntri = ntri + 1
        end if
      end do

      if (allocated(bfaces)) deallocate(bfaces)
      allocate(bfaces(ntri, 4))
      itri = 0
      
      call mesh_allocater()

            
      do 
        itmp = ftell(file_mesh)
        backspace(unit=file_mesh, iostat=i_err)
        jtmp = ftell(file_mesh)
        if(itmp == jtmp) EXIT
      end do
  
  
      do
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Nodes") then
          read(unit=file_mesh, fmt=*) ch
          EXIT
        end if
      end do
      
      do i=1, nodes%kolik
        read(unit=file_mesh, fmt=*) itmp,  nodes%data(i,:)
      end do
      
      do 
        read(unit=file_mesh, fmt=*) ch
        if (trim(ch) == "$Elements") then
          read(unit=file_mesh, fmt=*) ch
          EXIT
        end if
      end do
      
      jtmp = 0
      nskipped = 0
      
      nodes%edge = 0
      
      do 
        read(unit=file_mesh, fmt=*, iostat=i_err) ch, itmp
        if (ch == "$EndElements") then
          EXIT
        end if
        backspace(file_mesh, iostat = i_err)
        if (i_err /= 0) then
          print *, "Something wrong with your GMSH input file"
          print *, "called from read_inputs::read_dmesh_gmsh"
          STOP
        end if

        
        select case(itmp)
          case(2)
            read(unit=file_mesh, fmt=*) k, l, i, edge, j,  nd1, nd2, nd3
            if (i > 2) then
              call write_log("number of tags for edge must be equal 1, in mesh file it equals", int1=i)
              call write_log("update your GMSH input file!")
              allocate(tmp_array(i-1))
              backspace(file_mesh)
              read(unit=file_mesh, fmt=*) k, l, i, edge,  tmp_array,  nd1, nd2, nd3
              ! edge already holds the first (physical) tag, tmp_array holds the remaining ones
              call write_log(text="tags with positions greater than 1 were ignored")
              deallocate(tmp_array)
            end if

            nodes%edge(nd1) = edge 
            nodes%edge(nd2) = edge 
            nodes%edge(nd3) = edge

            itri = itri + 1
            bfaces(itri, :) = [nd1, nd2, nd3, edge]
            
          case(4)
            jtmp = jtmp + 1
            read(unit=file_mesh, fmt=*) k, l, i,   elements%material(jtmp), j, elements%data(jtmp,:)
            if (i /= 2) then
              call write_log("number of tags for element must be equal 2")
              call write_log("update your GMSH input file!")
              if (i > pde_common%processes + 1) then
          
                call write_log("the number of tags is greater than the number of solution components")
              
                if (allocated(tmp_array)) deallocate(tmp_array)
              
                allocate(tmp_array(i-1))
                
                backspace(file_mesh)
                read(unit=file_mesh, fmt=*) k, l, i, tmp_array, elements%material(jtmp),  elements%data(jtmp,:)
                elements%material(jtmp) = tmp_array(1)
                call write_log(text="tags with position greater than 2 were ignored")
                deallocate(tmp_array)
              else
                call write_log("the number of tags is lower than the number of solution components, I don't know what to do :(")
                      print *, "called from read_inputs::read_2dmesh_gmsh"
                error STOP
              end if
              end if
                  
          case(1, 15)
            ! 2-node lines and 1-node points (physical lines/points, or "save all" meshes) carry no
            ! information for a 3D tetrahedral mesh: skip them
            read(unit=file_mesh, fmt=*)
            nskipped = nskipped + 1

            case default
              print *, "your GMSH input file contains unsupported element type:", itmp
              print *, "a 3D mesh may contain only tetrahedra (4), triangles (2), lines (1) and points (15),"
              print *, "use linear elements (no second order) and no hexahedra, prisms or pyramids"
              print *, "called from read_inputs::read_3dmesh_gmsh"
              ERROR STOP
         end select
      end do

      if (nskipped > 0) then
        call write_log("gmsh line and point elements ignored in the 3D mesh:", int1=nskipped)
      end if

 
    end subroutine read_3dmesh_gmsh
    
    subroutine read_scilab(name, proc)
      use typy
      use globals
      use global_objs
      use pde_objs
      use core_tools
      use debug_tools
      
      character(len=*), intent(in)  :: name
      integer(kind=ikind), intent(in) :: proc
      integer :: fileid, ierr
      character(len=1) :: ch
      integer(kind=ikind) :: i,j,k,l
      real(kind=rkind) :: tmp
      real(kind=rkind), dimension(3,3) :: elloc
      integer(kind=ikind), dimension(3) :: pmt
      


      call find_unit(fileid,20)
      
      open(unit=fileid, file=trim(name), action="read", status="old", iostat=ierr)
      
      if (ierr /=0) then
        print *, "unable to open input file with scilab data, called from read_inputs::read_scilab"
        print *, "the specified location was:", trim(name)
        error stop
      end if
      
      read(unit=fileid, fmt=*) ch, time
      
      read(unit=fileid, fmt=*) ch, ch, i
      
      if (i/=elements%kolik) then
        print *, "the mesh in the scilab file has different number of elements then the mesh "
        print *, i, "/=", elements%kolik
        print *, "that is loaded or gerenerated from drutes config files"
        print *, "called from read_inputs::read_scilab"
        error stop
      end if
    
      
      read(unit=fileid, fmt=*) ch
      read(unit=fileid, fmt=*) ch
      read(unit=fileid, fmt=*) ch
      
      do i=1,elements%kolik
        do j=1,3
          read(unit=fileid, fmt=*) ch, ch, ch, ch, elloc(j,1)
        end do
        
        do j=1,3
          read(unit=fileid, fmt=*) ch, ch, ch, ch, elloc(j,2)
        end do
        
        do j=1,3
          read(unit=fileid, fmt=*) ch, ch, ch, ch, elloc(j,3)
        end do
        
        pmt = 0
        do j=1,3
          l=elements%data(i,j)
          do k=1,3
            if (norm2(nodes%data(l,:)-elloc(k,1:2)) < 10*epsilon(tmp) ) then
              pmt(k) = j
            end if
          end do
        end do
        
        if (minval(pmt) == 0) then
          print *, "the scilab file has a different mesh (probably boundary conditions)"
          print *, "than the one defined from drutes config files"
          print *, "called from read_inputs::read_scilab"
          ERROR STOP
        end if
	  
        pde(proc)%solution(elements%data(i,:)) = elloc(pmt,3)  
	  

      end do
      
      do i=1,4
        read(unit=fileid, fmt=*) ch
      end do


      close(fileid)    
      
    
    end subroutine read_scilab
    
    
    subroutine read_solverconfig()
      use typy
      use globals
      use readtools
      use global4solver
      use core_tools
      
      character(len=256), dimension(15) :: options
      integer :: ierr
      real(kind=rkind) :: tmpreal
      integer(kind=ikind) :: tmpint
      
      options(1) = "LDU"
      options(2) = "LDUbalanced"
      options(3) = "PCGdiag"
      options(4) = "PCGbalanced"
      options(5) = "BJLDU"
      options(6) = "LDUPCG"
      options(7) = "LDULDU"
      options(8) = "GMRES"
      options(9) = "PCGjacobi"
      options(10) = "PCGilu0"
      options(11) = "BiCGjacobi"
      options(12) = "BiCGilu0"
      options(13) = "KRYLOVauto"
      options(14) = "GMRESilu0"
      options(15) = "auto"

      call fileread(solver_name, file_solver, options=options)

      ! broken solvers: PCGdiag and PCGbalanced (CG on the normal equations, NaN in the first solve with
      ! diagonal scaling, the row balanced variant applies CG to a nonsymmetric matrix), BJLDU (undefined
      ! iteration count, fails on coupled problems)
      select case(cut(solver_name))

        case("PCGdiag", "PCGbalanced", "BJLDU")

          call file_error(file_solver, "the linear solver "//cut(solver_name)//" is disabled (unreliable), &
                          &use auto, KRYLOVauto, GMRESilu0, BiCGilu0 or PCGilu0 (symmetric matrices only)")

      end select

      
      
      call fileread(record_solver_time, file_solver)
      
      ! optional lines (older solver.conf files end here): linear tolerance and Krylov iteration limit
      call comment(file_solver)
      
      read(unit=file_solver, fmt=*, iostat=ierr) tmpreal
      
      if (ierr == 0) then
      
        if (tmpreal <= 0 .or. tmpreal >= 1) then
          call file_error(file_solver, "the relative residual tolerance of the linear solver must be in (0,1)")
        end if
        
        lin_relres_tol = tmpreal
        
        call comment(file_solver)
        
        read(unit=file_solver, fmt=*, iostat=ierr) tmpint
        
        if (ierr == 0) then
        
          if (tmpint < 1) then
            call file_error(file_solver, "the maximal number of linear iterations must be positive")
          end if
          
          lin_maxit = tmpint
          
        end if
        
      end if
      
      
      if (cut(solver_name) == "LDU" .or. cut(solver_name) == "LDUbalanced") then
        itersolver = .false.
      else
        itersolver = .true.
      end if
      
    
    end subroutine read_solverconfig




      

end module read_inputs


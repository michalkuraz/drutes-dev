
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



!> \file pde_objs.f90
!! \brief Definition for the PDE object.
!<

!> The PDE object is defined here -- fundamental object for this code.




module pde_objs

  use typy
  use sparsematrix 
  use global_objs
  use globals
!  use decomp_vars
  implicit none

  !> input type of the Robin (transfer) boundary condition, the same in all models;
  !! the inflow flux through the boundary is alpha*(u_ext - u), u is the solution, see dummy_procs::robin_bc;
  !! input line: ID  20  n  alpha  u_ext, or ID  20  y  0  0 with the file ID.bc: time  alpha  u_ext
  integer(kind=ikind), parameter, public :: robin_bc_code = 20
  
  
  type, public :: pde_fnc_str

    procedure(tensor_fnc), nopass, pointer           :: dispersion
    procedure(vector_fnc), nopass, pointer           :: convection
    procedure(vector_fnc), nopass, pointer           :: hidden_convect
    !> derivative of the convection function, because \f[ \nabla .(a u) = (\nabla . a) u + a (\nabla . u) \f]
    procedure(vector_fnc), nopass, pointer           :: der_convect
    !> conservative convection, the term \f[ -\nabla \cdot (\vec{w} u) \f] on the right-hand side, integrated by parts,
    !! the natural boundary condition of a process with this term is then the total flux (diffusive + convective),
    !! vector_out returns \f[ \vec{w} \f]
    procedure(vector_fnc), nopass, pointer           :: cons_convect
    !> reaction
    procedure(scalar_fnc), nopass, pointer           :: reaction
    !> zero order reaction
    procedure(scalar_fnc), nopass, pointer           :: zerord
    procedure(scalar_fnc), nopass, pointer           :: elasticity
    logical                                          :: coupling

  end type pde_fnc_str
  
  type, public :: mass_fnc_str

    procedure(scalar_fnc), nopass, pointer  :: val

  end type mass_fnc_str
  
  type, public :: fluxes_fnc_str

    character(len=128), dimension(2) :: name
    procedure(vector_fnc), nopass, pointer  :: val
    real(kind=rkind) :: cumval = 0

  end type fluxes_fnc_str
  

  type, public :: pde_common_str

    real(kind=rkind), dimension(:), allocatable :: bvect
    real(kind=rkind), dimension(:,:), allocatable :: xvect
    integer(kind=ikind), dimension(:), allocatable :: invpermut
    !> .false. for a problem linear in the unknowns: the time step is accepted after the first iteration
    !! (femmat::solve_picard), set by the model linker; a coupled problem is nonlinear
    logical :: nonlinear = .true.
    !> solution in stages for a one way coupling (femmat::solve_picard): stage(proc) is the number of the stage
    !! in which the process proc is solved, the stages are solved one after another within each time step and
    !! the processes of the other stages keep their current values (e.g. stage 1 = Richards equation, stage 2 =
    !! transport on the converged flow field); not allocated = all processes are solved together (default),
    !! set by the model linker
    integer(kind=ikind), dimension(:), allocatable   :: stage
    !> .false. for a stage linear in its unknowns: the stage is accepted after its first iteration
    logical, dimension(:), allocatable               :: stage_nonlinear
    !> .true. for the processes solved in the current stage, the equations of the other processes are replaced
    !! by identities u = current value; allocated only while a staged time step is being solved
    logical, dimension(:), allocatable               :: active
    procedure(timeint_fnc), nopass, pointer          :: time_integ
    integer :: timeint_method
    integer(kind=ikind)                              :: processes
    integer(kind=ikind)                              :: current_proc
    logical, dimension(:,:), allocatable             :: coupling
    !> id number of the current element (triangle), that is currently integrated
    integer(kind=ikind) :: current_el
    !> nonlinear solver method (standard Picard, Schwarz Picard, etc...)
    procedure(treat_pde_subrt), nopass, pointer       :: treat_pde

  end type pde_common_str
  
  !> data structure  to carry boundary value problem setup, allocation starts at 100

  type, public :: boundary_vals

    integer(kind=ikind) :: ID
    integer(kind=ikind) :: code
    logical             :: file
    real(kind=rkind)    :: value
    !> transfer coefficient alpha of the Robin condition (value = external value u_ext)
    real(kind=rkind)    :: alpha = 0
    !> .true. for a Robin condition (value_fnc returns code 5 and the Robin values in valarray), the facets with
    !! this boundary ID are then integrated with the facet mass matrix; set by readbcvals for the input type
    !! robin_bc_code, a model with its own Robin function sets it in its linker
    logical             :: robin = .false.
    !>  value of the boundary condition, typically this is a function 
    procedure(bc_fnc), nopass, pointer    :: value_fnc
    !> in case of the Neumann boundary condition the value that is supplied into the system of equations contains only diffusion flux, and thus the convective flux should be subtracted 
    real(kind=rkind)    :: convect_value
    !> if file == .true., then series contains unsteady data
    !! series(:,1) = time
    !! series(:,2) = values
    !<
    real(kind=rkind), dimension(:,:), allocatable :: series
    !> current position in series data
    integer(kind=ikind) :: series_pos
    integer(kind=ikind) :: xy_count

  end type boundary_vals

  !> settings of the residual-based stabilizations (femtools/stabilization.f90)
  type, public :: stabilization_str
    !> streamline upwind Petrov-Galerkin
    logical :: supg = .false.
    real(kind=rkind) :: supg_factor = 1.0_rkind
    !> residual-based shock capturing (crosswind artificial diffusion)
    logical :: shock = .false.
    real(kind=rkind) :: shock_factor = 1.0_rkind
    !> SUPG tau from the spatial scales only (advection, diffusion, reaction), without the time scale 2/dt;
    !! with the time scale tau vanishes for small time steps and the SUPG is effectively switched off
    logical :: steady_tau = .false.
  end type stabilization_str
  


  !> type definition for common quasilinear partial diferential equation in a format
  !! \f[  \begin{split} \sum_{i=1}^n C_{1,i} \frac{\partial p_i}{\partial t} &= \sum_{i=1}^n \left( \nabla \cdot \mathbf{D}_{1,i} \nabla p_i - \nabla  \cdot (\vec{q}_{1,i} p_i) -  \sum_{r=0}^{r_{max}} \lambda_{1,i}p_i^r \right)  \\ \\ & \vdots  \\  \sum_{i=1}^n C_{n,i} \frac{\partial p_i}{\partial t} &= \sum_{i=1}^n \left( \nabla \cdot \mathbf{D}_{n,i} \nabla p_i - \nabla  \cdot (\vec{q}_{n,i} p_i) -  \sum_{r=0}^{r_{max}} \lambda_{n,i}p_i^r \right) \end{split} \f]
  !<

  type, public :: PDE_str

    !> the first item is used for filename 
    !! the second item is printed inside the text files
    !>
    character(len=512), dimension(2)                 :: problem_name
    character(len=64), dimension(2)                  :: solution_name
    character(len=64), dimension(2)                  :: flux_name
    character(len=128), dimension(:,:), allocatable  :: mass_name
    character(len=1)                                 :: mfswitch          
    type(pde_fnc_str), dimension(:), allocatable     :: pde_fnc
    type(mass_fnc_str), dimension(:), allocatable    :: mass
    type(fluxes_fnc_str), dimension(:), allocatable  :: fluxes
    procedure(vector_fnc), pass(pde_loc), pointer    :: flux
    procedure(time_check), pass(pde_loc), pointer    :: dt_check
    procedure(icond_fnc), pass(pde_loc), pointer     :: initcond
    !> procedure to be called after process change
    procedure(basic_subrt), nopass, pointer          :: process_change
    procedure(basic_subrt), nopass, pointer          :: read_parameters
    ! Optional post-capacity local stabilization; unassociated for other models.
    procedure(element_stabilization_fnc), pass(pde_loc), pointer :: stabilize_element => null()
    ! Optional single-model step/history hooks; legacy models remain unchanged.
    procedure(step_begin_fnc), pass(pde_loc), pointer :: step_begin => null()
    procedure(step_end_fnc), pass(pde_loc), pointer :: step_end => null()
    procedure(boundary_history_fnc), pass(pde_loc), pointer :: boundary_history => null()
    !> stabilization settings, see femtools/stabilization.f90
    type(stabilization_str) :: stab
    !> optional model hook adjusting the pointwise coefficients used by the stabilization
    !! (e.g. a reconstructed velocity field or extra sources); unassociated for most models
    procedure(stab_point_fnc), pass(pde_loc), pointer :: stab_point => null()
    !> point sources (femtools/point_sources.f90): the configuration file, set by the model linker
    !! (empty = no point sources)
    character(len=256) :: psrc_file = ""
    !> total point-source load per element (source density = psrc_load/|element|), allocated only if
    !! point sources are defined; used by the stabilizations
    real(kind=rkind), dimension(:), allocatable :: psrc_load
    !> nodal right-hand-side loads of the point sources, psrc_node(element, local node) = int_el s phi_i,
    !! moved to the free nodes of the element if some of its nodes carry a Dirichlet condition;
    !! added to the right-hand side in stiffmat::build_bvect
    real(kind=rkind), dimension(:,:), allocatable :: psrc_node
    !> .false. if the model manages its boundary node IDs itself, then no boundary facets are built
    logical :: facet_bc = .true.
    !> tolerance of the Picard method for this equation: the largest change of the solution (in its units)
    !! between two iterations, max|x^{k+1} - x^k|, read from the model configuration file (the line before
    !! the boundary conditions, readtools::readbcvals), -1 = not set
    real(kind=rkind) :: picard_tol = -1
    ! Optional fixed active-element domain; absent for ordinary PDEs.
    logical, dimension(:), allocatable :: assembly_mask
    !> .true. for a transport equation in the advective form, C du/dt + q.grad(u) = div(D grad u), where q is
    !! pde_fnc(order)%convection: the natural boundary flux is then the dispersive flux only and the advective part
    !! q.n u is added to the boundary fluxes written into the .flux files (femmat::bcflux_conservative)
    logical :: advective_bcflux = .false.
    !> process of the water flow that carries this process (its boundary fluxes are used for the advective part above),
    !! 0 = no such process, q is prescribed
    integer(kind=ikind) :: carrier_proc = 0
    !> bc is allocated in read_inputs::readbcval
    type(boundary_vals), dimension(:), allocatable   :: bc
    integer(kind=ikind), dimension(:), allocatable   :: permut
    !> boundary ID of each Dirichlet node (permut = 0) at the numbering of the unknowns (feminittools::reorder), 0 for
    !! the other nodes; the value of a Dirichlet node is always taken from this condition, also while the assembly
    !! sets nodes%edge temporarily to the ID of a boundary facet with another condition (nodes shared by boundaries)
    integer(kind=ikind), dimension(:), allocatable   :: diredge
    real(kind=rkind), dimension(:), allocatable      :: solution
    !> contains units of files opened for particular observation points
    integer, dimension(:), allocatable               :: obspt_unit
    !>filename of the observation files
    character(len=256), dimension(:), allocatable    :: obspt_filename
    character(len=256), dimension(:), allocatable    :: bcflux_filename
    !> procnodes(1) = lower id of the process base function
    !! procnodes(2) = upper id of the process base function
    integer, dimension(2) :: procbase_fnc
    integer(kind=ikind) :: order
    !> for some problems mass property differs from the solution (e.g. Richards equation - solution is H or h, but the mass property is theta) and so it makes sense to print the mass property as well. For different problems, such as concentration of solutes, the solution and the mass property is identical.
    logical :: print_mass=.false.
    logical :: diffusion = .true.
    !> is operator symmetric or not -> for non-symmetric operators we use CG for normal equations \f[ \mathbf{A^TAx=A^tb} \f]
    !! for symmetric operators we can use conjugate gradient directly
    !! by default it is false (safe but not so efficient option)
    !<
    logical :: symmetric = .false.
    procedure(getval_str), pass(pde_loc), pointer :: getval

    contains 

      !> get vector of gradient of the solution
      procedure :: getgrad=>getgradp1

  end type PDE_str
  
  
  abstract interface

    function getval_str(pde_loc, quadpnt) result(value)

      use typy
      use global_objs
      import::pde_str
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: value

    end function getval_str

  end interface

  abstract interface

      subroutine matrix_solver(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                  ll1,ll2,cond1,opcnt1,errcode1)

        use mtx
        use sparsematrix
        use typy
        implicit none
        !> matice soustavy\n
        !! musi poskytovat getn, getm, mul (nasobeni vektorem)
        class(matrix), intent(in out), target :: A
        !> vektor prave strany
        real(kind=rkind), dimension(:), intent(in) :: b
        !> aproximace reseni, postupne menena
        real(kind=rkind), dimension(:), intent(in out) :: x
        !> maximalni povoleny pocet iteraci, default = n ( Rozmer matice)
        integer(kind=ikind), intent(in), optional :: itmax1
        !> pozadovana relativni zmena rezidua, default = 1e-6
        real(kind=rkind), intent(in), optional :: reps1
        !> informacni podrobnost\n
        !> - 0 ... pracuj tise
        !! - 1 ... minimalni informace
        !! - 10 ... maximalni ukecanost
        integer, intent(in), optional :: ilev1
        !> skutecne provedeny pocet iteraci
        integer(kind=ikind), intent(out), optional :: itfin1
        !> skutecne dosazena relativni zmena residua
        real(kind=rkind), intent(out), optional :: repsfin1
        !> odhad nejvetsiho vlastniho cisla
        real(kind=rkind), intent(out), optional :: ll1
        !> odhad nejmensiho vlastniho cisla
        real(kind=rkind), intent(out), optional :: ll2
        !> odhad cisla podminenosti : cond1 = ll1/ll2
        real(kind=rkind), intent(out), optional :: cond1
        !> celkovy pocet provedenych operaci a cas behu
        type(tcount), intent(out), optional :: opcnt1
        !> kod pripadnr chyby
        !! - 0 ... OK
        !! - 1 ... matice neni ctvercova
        !! - 2 ... nesouhlasi b
        !! - 3 ... nesouhasi x
        !! - 4 ... ani jeden z vektoru nesouhlasi
        !! - 5 ... vycerpan povoleny pocet iteraci
        !! - 6 ... prestalo klesat residuum i energie
        integer, intent(out), optional :: errcode1

    end subroutine matrix_solver

  end interface 


  type, public :: bcpts_str

    integer(kind=ikind), dimension(:), allocatable:: border
    integer(kind=ikind) :: extpt

  end type bcpts_str
  
  
 !> abstract interface for boundary value function

  abstract interface

    subroutine bc_fnc(pde_loc, element, node, value, code, valarray, bcpts) 

      use typy
      import :: pde_str
      import :: bcpts_str
      class(pde_str), intent(in) :: pde_loc
      !> element id
      integer(kind=ikind), intent(in)  :: element
      !> node id
      integer(kind=ikind), intent(in)  :: node
      !> return value, array if Robin boundary
      real(kind=rkind), intent(out), optional    :: value
      !> return type of boundary condition
      integer(kind=ikind), intent(out), optional :: code
      !> values of the Robin boundary condition (returned code 5), the inflow flux through the boundary is
      !! \f[ q_{in} = \alpha (u_{ext} - u) + q_0, \f]
      !! valarray(1) = alpha (transfer coefficient), valarray(2) = u_ext (external value), valarray(3) = q_0;
      !! integrated per boundary facet in fem_tools::in2global (consistent facet mass matrix)
      !<
      real(kind=rkind), dimension(:), intent(out), optional :: valarray
      !> normal boundary vector
      type(bcpts_str), intent(in), optional :: bcpts

    end subroutine bc_fnc

  end interface 

  abstract interface

    subroutine step_begin_fnc(pde_loc, t, dt)

      import :: pde_str, rkind
      class(pde_str), intent(in) :: pde_loc
      real(kind=rkind), intent(in) :: t
      real(kind=rkind), intent(in out) :: dt

    end subroutine step_begin_fnc

    subroutine step_end_fnc(pde_loc, accepted)

      import :: pde_str
      class(pde_str), intent(in) :: pde_loc
      logical, intent(in) :: accepted

    end subroutine step_end_fnc

    function boundary_history_fnc(pde_loc, el, node, column) result(value)

      import :: pde_str, ikind, rkind
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: el, node, column
      real(kind=rkind) :: value

    end function

    !> model hook for femtools/stabilization.f90: on entry the coefficients evaluated from the
    !! pde_fnc pointers at the integration point gpt of element el_id, the model may adjust them;
    !! divq and divtensor (divergence of the velocity and of the diffusion tensor) enter as zeros;
    !! if has_old is .true., cap_old is the capacity of the previous time level (conservative form)
    subroutine stab_point_fnc(pde_loc, el_id, gpt, point, q, capacity, source, divq, divtensor, cap_old, has_old)

      import :: pde_str, ikind, rkind, integpnt_str
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: el_id, gpt
      type(integpnt_str), intent(in) :: point
      real(kind=rkind), dimension(:), intent(in out) :: q
      real(kind=rkind), intent(in out) :: capacity, source, divq
      real(kind=rkind), dimension(:), intent(in out) :: divtensor
      real(kind=rkind), intent(out) :: cap_old
      logical, intent(out) :: has_old

    end subroutine stab_point_fnc

  end interface

  abstract interface

    subroutine element_stabilization_fnc(pde_loc, el_id, dt, quadpnt_in)

      use typy
      use global_objs
      import :: pde_str
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: el_id
      real(kind=rkind), intent(in) :: dt
      type(integpnt_str), intent(in), optional :: quadpnt_in

    end subroutine element_stabilization_fnc

  end interface

  !> abstract interface for scalar function

  abstract interface

    function scalar_fnc(pde_loc, layer, quadpnt, x) result(val)

      use typy
      use global_objs
      import :: pde_str
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val

    end function scalar_fnc

  end interface 

  !> abstract interface for vector function

  abstract interface

    subroutine vector_fnc(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)

      use typy
      use global_objs
      import :: pde_str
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

    end subroutine vector_fnc

  end interface 



  !> abstract interface for vector function

  abstract interface

    subroutine tensor_fnc(pde_loc, layer, quadpnt, x, tensor, scalar)

      use typy
      use global_objs
      import :: pde_str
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

    end subroutine tensor_fnc 

  end interface


  abstract interface

    subroutine timeint_fnc(el_id, domain_id, quadpnt_in)

      use typy
      use global_objs
      integer(kind=ikind), intent(in) :: el_id
      !>subdomain number (inserted only if domain decomposition used and if only local data needed)
      integer(kind=ikind), intent(in), optional :: domain_id
      type(integpnt_str), intent(in out), optional :: quadpnt_in

    end subroutine timeint_fnc

  end interface

  abstract interface

    function logical_fnc() result(valid)

      logical :: valid

    end function logical_fnc

  end interface
  
  abstract interface

    function time_check(pde_loc) result(ok)

      use typy
      import :: pde_str
      class(pde_str), intent(in) :: pde_loc
      logical :: ok

    end function time_check

  end interface


  abstract interface

    subroutine icond_fnc(pde_loc)

      use typy
      import :: pde_str
      class(PDE_str), intent(in out) :: pde_loc

    end subroutine icond_fnc

  end interface


  abstract interface

    subroutine basic_subrt()

    end subroutine basic_subrt

  end interface


  abstract interface

    subroutine treat_pde_subrt(ierr, success)

      use typy
      integer, intent(out) :: ierr
      logical, intent(out) :: success

    end subroutine treat_pde_subrt

  end interface
  
  public :: getgradp1, getvalp1, do_nothing, barycentric, bc_series_record, picard_tol_min
  private :: getvalp1loc
  
  !> .true. once the warning about the time past the last record of the boundary time series was written
  logical, private :: series_end_warned = .false.
  
  type(PDE_str), dimension(:), allocatable,  public :: PDE
  type(pde_common_str), public :: pde_common
  
  !> version of the solution vector pde_common%xvect, incremented by the core whenever xvect changes (linear solve,
  !! new iterate, accepted or rejected time step, initialization): models may keep values evaluated in the quadrature
  !! points (e.g. the freeze model) and reuse them while xvect_stamp and the time are unchanged
  integer(kind=ikind), public :: xvect_stamp = 0
  procedure(matrix_solver), pointer, public :: solve_matrix

  
  contains 
  

    !> returns solution gradient for p1 approximation

    subroutine getgradp1(pde_loc, quadpnt, grad)

      use typy
      use decomp_vars
      use core_tools
      use debug_tools

      
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      type(integpnt_str), dimension(:), allocatable, save :: quadpntloc
      real(kind=rkind), dimension(:), allocatable, intent(out) :: grad
      real(kind=rkind), dimension(3) :: gradloc
      integer(kind=ikind), dimension(:), allocatable, save :: pts
      real(kind=rkind), dimension(:), allocatable, save    :: a,b,c, d
      real(kind=rkind) :: dx
      integer(kind=ikind) :: i, el, top, j, k
      real(kind=rkind), dimension(:,:), allocatable, save :: domain

      
      
      if (.not. allocated(grad)) then

        allocate(grad(drutes_config%dimen))

      else if (ubound(grad,1) /= drutes_config%dimen ) then

        deallocate(grad)
        allocate(grad(drutes_config%dimen))

      end if
      
      if (.not. allocated(pts)) then

        allocate(pts(ubound(elements%data,2)))
        allocate(quadpntloc(ubound(elements%data,2)))

        if (drutes_config%dimen > 1) then

          allocate(a(drutes_config%dimen+1))
          allocate(b(drutes_config%dimen+1))
          allocate(c(drutes_config%dimen+1))
          if (drutes_config%dimen > 2) allocate(d(drutes_config%dimen + 1))

        end if

      end if
      
      
      select case(quadpnt%type_pnt)

        case(gqnd, obpt, xypt)

          top = 1

        case(ndpt)

          !in case of ndpt the gradient is assumed as an average value of gradients at neighbourhood points
          top = nodes%element(quadpnt%order)%pos

        case default

          print *, "RUNTIME ERROR: incorrect quadpnt type definition (value quadpnt%type_pnt)"
          print *, "the value specified in code was:", quadpnt%type_pnt
          print *, "exited from pde_objs::getgradp1"
          ERROR STOP

      end select
      
      if (top == 0) then

        print *, "something is wrong, exited from pde_objs::getgrad"
        print *, "contact developer michalkuraz@gmail.com"
        ERROR STOP

      end if
      
      
      gradloc = 0

      do i=1, top  

        select case(quadpnt%type_pnt)

          case(gqnd)

            el = quadpnt%element

          case(xypt)

            if (quadpnt%element > 0) then

              el = quadpnt%element

            else

              print *, "specify correct value for quadpnt%element"
              print *, "exited from pde_objs::getgradp1"
              ERROR STOP

            end if

          case(obpt)

            el = observation_array(quadpnt%order)%element

          case(ndpt)

            el = nodes%element(quadpnt%order)%data(i)

        end select
      
        pts = elements%data(el,:)
      
        quadpntloc(:) = quadpnt
        quadpntloc(:)%type_pnt = ndpt

        ! the P1 gradient on the element: sum of nodal values times the gradients of the basis functions
        ! (elements%ders, computed in feminittools::feminit), the same for any dimension
        do j=1, ubound(elements%data,2)
          quadpntloc(j)%order = pts(j)
          gradloc(1:drutes_config%dimen) = gradloc(1:drutes_config%dimen) + &
                getvalp1(pde_loc, quadpntloc(j))*elements%ders(el, j, 1:drutes_config%dimen)
        end do

      end do
      
      grad = gradloc(1:drutes_config%dimen)/top
    
    end subroutine getgradp1
    
    !> Barycentric coordinates (values of the P1 basis functions) of point x in element el, any dimension:
    !! lambda_i(x) = delta_i1 + grad(phi_i) . (x - P_1), with grad(phi_i) = elements%ders(el,i,:).
    !! Requires the element geometry from feminittools::feminit.
    function barycentric(el, x) result(lambda)
      use typy
      use globals
      use global_objs
      integer(kind=ikind), intent(in) :: el
      real(kind=rkind), dimension(:), intent(in) :: x
      real(kind=rkind), dimension(drutes_config%dimen+1) :: lambda
      integer(kind=ikind) :: i, D
      real(kind=rkind), dimension(3) :: r

      D = drutes_config%dimen
      r(1:D) = x(1:D) - nodes%data(elements%data(el,1),1:D)
      do i=1, D+1
        lambda(i) = dot_product(elements%ders(el,i,1:D), r(1:D))
      end do
      lambda(1) = lambda(1) + 1.0_rkind

    end function barycentric

    !> returns solution value for p1 approximation

    function getvalp1(pde_loc, quadpnt) result(val)

      use typy
      use decomp_vars
      
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: val
      real(kind=rkind) :: tmp
      
      type(integpnt_str) :: quadpntloc
      real(kind=rkind) :: valprev, timeprev, timeglob
      logical :: stopper=.false.
   
       val = getvalp1loc(pde_loc, quadpnt)


      if (quadpnt%globtime .or. quadpnt%column==1) then

        RETURN

      else

        quadpntloc = quadpnt
        quadpntloc%column = 4

      if (quadpnt%ddlocal) then

        timeglob = subdomain(quadpnt%subdom)%time
        timeprev = subdomain(quadpnt%subdom)%time - subdomain(quadpnt%subdom)%time_step

      else

        timeglob = time
        timeprev = time-time_step

      end if

        valprev = getvalp1loc(pde_loc, quadpntloc)
              tmp=val
        val = (val-valprev)/(timeglob-timeprev)*(quadpnt%time4eval-timeprev)+valprev

      end if
	
    end function getvalp1
    
    
    !> in case of asynchronyous temporal integration this function is separated from getvalp1, if standard temporal integration used, then this function is called from the first line of getvalp1

    function getvalp1loc(pde_loc, quadpnt, stopme) result(val)

      use typy
      use decomp_vars
      use core_tools

      
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      logical, intent(in), optional :: stopme
      real(kind=rkind) :: val
      
      integer(kind=ikind), dimension(:), allocatable, save :: pts, ppts
      real(kind=rkind), dimension(:), allocatable, save :: ndvals
      integer(kind=ikind) :: i, edge, el, j, order
      !> boundary ID of the node before the Dirichlet ID is set (restored after the evaluation)
      integer(kind=ikind) :: savededge
      real(kind=rkind) :: xder, yder
      real(kind=rkind), dimension(:,:), allocatable, save :: a
      real(kind=rkind), dimension(5) :: coeffs
      
      
 
      
      if (.not. allocated(a)) allocate(a(drutes_config%dimen+1, drutes_config%dimen+1))
      
       if (quadpnt%type_pnt==numb) then

         val = quadpnt%this_is_the_value
         RETURN

       end if
      
      if (.not. allocated(pde_common%xvect)) then

        print *, "runtime error, you are probably calling getval function too early, vector with solution is not yet allocated"
        print *, "contact Michal -> michalkuraz@gmail.com"
        ERROR STOP

      end if
      
      
      select case(quadpnt%type_pnt)

        case(gqnd, obpt, xypt)

          if (.not. allocated(pts) ) then

            allocate(pts(ubound(elements%data,2)))
            allocate(ppts(ubound(elements%data,2)))
            allocate(ndvals(ubound(elements%data,2)))

          end if
          
          
          select case(quadpnt%type_pnt)

            case(gqnd)

              el = quadpnt%element

            case(xypt)

              if (quadpnt%element > 0) then

                el = quadpnt%element

              else

                print *, "specify correct value for quadpnt%element"
                print *, "exited from pde_objs::getvalp1loc"
                ERROR STOP

              end if

            case(obpt)

              el = observation_array(quadpnt%order)%element

          end select
            
          pts = elements%data(el,:)
          ppts = pde_loc%permut(pts)
          
        
          if (quadpnt%ddlocal) then

            if (.not. quadpnt%extended) then

              where (ppts /= 0)
                ppts = subdomain(quadpnt%subdom)%invpermut(ppts)

              end where

            else 

              where (ppts /= 0)
                ppts = subdomain(quadpnt%subdom)%extinvpermut(ppts)

              end where

            end if

          end if


	    
          do i=1, ubound(elements%data,2)
      
            if (ppts(i) > 0) then

              if (.not. quadpnt%ddlocal) then

                ndvals(i) = pde_common%xvect(ppts(i), quadpnt%column)

              else

                if (.not. quadpnt%extended) then

                  ndvals(i) = subdomain(quadpnt%subdom)%xvect(ppts(i), quadpnt%column)

                else

                  ndvals(i) = subdomain(quadpnt%subdom)%extxvect(ppts(i), quadpnt%column)

                end if

              end if

            else

              savededge = nodes%edge(pts(i))

              if (allocated(pde_loc%diredge)) then

                if (pde_loc%diredge(pts(i)) > 0) then

                  nodes%edge(pts(i)) = pde_loc%diredge(pts(i))

                end if

              end if

              edge = nodes%edge(pts(i))

              if (associated(pde_loc%boundary_history)) then

                ndvals(i) = pde_loc%boundary_history(el, i, quadpnt%column)

              else

                call pde_loc%bc(edge)%value_fnc(pde_loc, el, i, ndvals(i))

              end if

              nodes%edge(pts(i)) = savededge
      
            end if

          end do


          select case(quadpnt%type_pnt)

            case(gqnd)

              ! P1 interpolation with the basis functions precomputed at the Gauss points (any dimension)
              val = sum(ndvals(1:drutes_config%dimen+1)*base_fnc(1:drutes_config%dimen+1, quadpnt%order))

            case(obpt)

              val = sum(ndvals(1:drutes_config%dimen+1)*barycentric(el, observation_array(quadpnt%order)%xyz))

            case(xypt)

              val = sum(ndvals(1:drutes_config%dimen+1)*barycentric(el, quadpnt%xy))

          end select
                  
        
        case(ndpt)

          i = pde_loc%permut(quadpnt%order)

          if (i > 0) then

            if (.not. quadpnt%ddlocal) then

              val = pde_common%xvect(i, quadpnt%column)

            else
            
              if (.not. quadpnt%extended) then

                i = subdomain(quadpnt%subdom)%invpermut(i)

                val = subdomain(quadpnt%subdom)%xvect(i, quadpnt%column)

              else

                i = subdomain(quadpnt%subdom)%extinvpermut(i)
                val = subdomain(quadpnt%subdom)%extxvect(i, quadpnt%column)

              end if

            end if

          else

            savededge = nodes%edge(quadpnt%order)

            if (allocated(pde_loc%diredge)) then

              if (pde_loc%diredge(quadpnt%order) > 0) then

                nodes%edge(quadpnt%order) = pde_loc%diredge(quadpnt%order)

              end if

            end if

            edge = nodes%edge(quadpnt%order)

            el = nodes%element(quadpnt%order)%data(1)

            do i=1, ubound(elements%data,2)

              if (elements%data(el,i) == quadpnt%order) then

                order = i
                EXIT

              end if

            end do

            if (associated(pde_loc%boundary_history)) then

              val = pde_loc%boundary_history(el, order, quadpnt%column)

            else

              call pde_loc%bc(edge)%value_fnc(pde_loc, el, order, val)

            end if

            nodes%edge(quadpnt%order) = savededge

          end if

        case default

          print *, "RUNTIME ERROR: incorrect quadpnt type definition (value quadpnt%type_pnt)"
          print *, "the value specified in code was:", quadpnt%type_pnt
          print *, "exited from pde_objs::getvalp1"
          ERROR STOP

      end select
	  

    end function getvalp1loc
    
      

    
    subroutine do_nothing()
    
    end subroutine do_nothing
    
    
    !> Record of the unsteady boundary data (bc%series) valid at time t: the last record with
    !! series(j,1) <= t, the values are piecewise constant; the first record before series(1,1).
    !! At and after the last record time the last record is held, with one warning in the log per run
    !! (readbcvals requires the last record time >= end time, the final time level reaches it).
    function bc_series_record(bc, t) result(j)
      use typy
      use core_tools, only: write_log

      !> boundary condition with the time series in bc%series
      type(boundary_vals), intent(in) :: bc
      !> time
      real(kind=rkind), intent(in) :: t
      !> index of the valid record in bc%series
      integer(kind=ikind) :: j

      integer(kind=ikind) :: i, n


      n = ubound(bc%series,1)

      do i=1, n

        if (bc%series(i,1) > t) then

          j = max(i-1, 1_ikind)

          RETURN

        end if

      end do

      j = n

      if (t > bc%series(n,1) .and. .not. series_end_warned) then

        series_end_warned = .true.

        call write_log("time is past the last record of an unsteady boundary condition file, &
                       &the last record is held, boundary ID:", int1=bc%ID)

      end if

    end function bc_series_record


    !> The smallest Picard tolerance of all equations times the global scale iter_criterion, an absolute
    !! criterion for the domain decomposition solvers (src/decompo), which compare single changes.
    function picard_tol_min() result(val)
      use typy
      use globals

      !> min(pde(:)%picard_tol)*iter_criterion
      real(kind=rkind) :: val


      val = minval(pde(:)%picard_tol)*iter_criterion

    end function picard_tol_min
    
end module pde_objs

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



!> \file femmat.f90
!! \brief Local FEM matrix assembler.
!<



module femmat

  public :: solve_picard
  public :: solve_anderson
  private :: results_extractor
  private :: results_eraser
  public :: assemble_mat
  public :: bcflux_conservative
  

  contains

  !>solves the problem using Picard method

    subroutine solve_picard(ierr, success)

      use typy
      use globals
      use global_objs
      use pde_objs
      use RE_constitutive
      use feminittools
      use fem_tools
      use linAlg
      use debug_tools
      use solvers
      use postpro
      use decomp_tools
      use decomp_vars
      use simplelinalg
      use debug_tools
      use mtxiotools
      use core_tools
      use solver_interfaces
      use global4solver

!       use decomposer


      integer, intent(out) :: ierr
      integer(kind=ikind) ::  fin, pcg_it
      logical, intent(out) :: success
      integer(kind=ikind) :: i, proc,j, m, l, k, top, bot
      real(kind=rkind) :: error, loc_error, reps_err, l1, l2
      logical :: dt_fine
      integer :: ierr_loc, ll
      real(kind=rkind), dimension(:), allocatable :: vcttmp
      real(kind=rkind) :: lambda_l, lambda_h, tmpxx=0, maxtime=0, solver_start, solver_end, picard_old
      !> Picard change of the first iteration
      real(kind=rkind) :: picard_first
      !> largest change of the solution of each equation in the current iteration (L-infinity norm)
      real(kind=rkind), dimension(ubound(pde,1)) :: linf
      !> number of consecutive iterations with a growing Picard change
      integer(kind=ikind) :: picard_grows
      !> current stage and number of stages of a staged solution (pde_common%stage)
      integer(kind=ikind) :: stage, nstages
      !> iteration count of the current stage and the largest one of all stages
      integer(kind=ikind) :: stage_itcount, stage_itmax
      !> the current stage is nonlinear
      logical :: stage_nonlinear
      
     
!      real(kind=rkind), dimension(2) :: printtimes
!      logical, dimension(2) :: printed = .false.
!      integer(kind=ikind) :: printpos = 1
!      character(len=124) :: mtxname
      
      integer, save :: pocitac=0
      character(len=100) :: soubor

      proc = ubound(pde,1)
      fin = maxval(pde(proc)%permut(:))
      itcount = 0
      allocate(vcttmp(ubound(pde_common%bvect,1)))

      ! one way couplings are solved in stages (pde_common%stage), otherwise all processes together
      if (allocated(pde_common%stage)) then

        nstages = maxval(pde_common%stage)

        if (.not. allocated(pde_common%active)) allocate(pde_common%active(ubound(pde,1)))

      else

        nstages = 1

      end if

      stage_itmax = 0
      
!      printtimes = [10.0_rkind, 200.0_rkind]

      stages: do stage = 1, nstages

        if (nstages > 1) then

          pde_common%active = (pde_common%stage == stage)

          stage_nonlinear = pde_common%stage_nonlinear(stage)

        else

          stage_nonlinear = pde_common%nonlinear

        end if

        stage_itcount = 0

        picard_old = huge(picard_old)

        picard_first = huge(picard_first)

        picard_grows = 0
      
        do

          itcount = itcount + 1

          stage_itcount = stage_itcount + 1

          stage_itmax = max(stage_itmax, stage_itcount)

    
          call assemble_mat(ierr)

          if (record_solver_time) call cpu_time(solver_start)
        
          solver_error = .false.
          call solve_matrix(spmatrix, pde_common%bvect(1:fin), pde_common%xvect(1:fin,3),  itmax1=fin, &
              reps1=1e-14_rkind, itfin1=pcg_it, repsfin1=reps_err)

          ! staged solution: the processes outside the current stage keep their values (their rows were
          ! identities with a zero right-hand side, see assemble_mat)
          call restore_inactive()
            
          xvect_stamp = xvect_stamp + 1
            
          if (solver_error) then

            ierr = 1
            success = .false.
            iter_succesfull = .false.
            call write_log("linear solver failed, time step rejected")
            ! restart the step from the previous time level, as for a failed Picard iteration
            call results_eraser()
            EXIT stages

          end if
        
        
          if (itersolver) then

            write(unit=file_itcg, fmt=*) time, pcg_it, reps_err
            call flush(file_itcg)

          end if
            
          if (record_solver_time) then

            call cpu_time(solver_end)
            write(unit=solver_time_file, fmt=*) time, solver_end - solver_start
            call flush(solver_time_file)

          end if
          
  
          ! a linear solver failure is reported by solver_error above (the former proxy pcg_it > 0.55*fin,
          ! which shortened the time step, only matched GMRES on small systems)
          ierr = 0
		  
    
          ! largest change of the solution of each equation (L-infinity norm, in the units of its solution)
          ! scaled by the tolerance of that equation; converged when error <= iter_criterion (1 by default),
          ! i.e. every equation is within its own tolerance (mixed units of coupled problems are not compared);
          ! in a staged solution only the equations of the current stage are tested
          error = 0

          linf = 0

          do proc=1, ubound(pde,1)

            if (.not. proc_active(proc)) CYCLE

            do i=1, ubound(pde(proc)%permut,1)

              k = pde(proc)%permut(i)

              if (k > 0) then

                linf(proc) = max(linf(proc), abs(pde_common%xvect(k,2) - pde_common%xvect(k,3)))

              end if

            end do

            error = max(error, linf(proc)/pde(proc)%picard_tol)

          end do
        
        
          write(unit=terminal, fmt=*) "Nonlinear solver convergence criterion (max change/tolerance):", error
        
          ! time, scaled criterion, largest change of each equation in its units
          write(unit=file_picard, fmt=*) time, error, linf
   
          if (stage_itcount == 1 .or. error <= iter_criterion) then

            do proc=1, ubound(pde,1)

              if (.not. proc_active(proc)) CYCLE

              top = pde(proc)%permut(1)
              bot = pde(proc)%permut(ubound(pde(proc)%permut,1))
              dt_fine = pde(proc)%dt_check()

            end do

          else

            dt_fine = .true.

          end if


          if (.not.(dt_fine)) then

            ierr = 2
            success = .false.
            EXIT stages

          end if
        
          ! divergence: the change grows in two consecutive iterations, or exceeds the change of the first
          ! iteration; a single rise is a common oscillation of the Picard iteration near the tolerance and is
          ! accepted (rejecting it halved the time step needlessly), stagnation is stopped by max_itcount
          if (stage_itcount == 1) picard_first = error

          if (stage_itcount >= 2 .and. error > picard_old) then

            picard_grows = picard_grows + 1

          else

            picard_grows = 0

          end if

          if (stage_itcount >= 3 .and. (picard_grows >= 2 .or. error > picard_first)) then

            ierr = 2
            success = .false.
            call results_eraser()
            EXIT stages

          end if

          picard_old = error
        
          if (isnan(error)) then

            ierr = 2
            success = .false.
            call results_eraser()
            EXIT stages

          end if
				

          ! a linear problem (stage) is solved exactly by the first iteration
          if (error <= iter_criterion .or. .not. stage_nonlinear) then

            ! the next stage is solved with the converged values of this stage
            pde_common%xvect(:,2) = pde_common%xvect(:,3)
          
            xvect_stamp = xvect_stamp + 1

            if (stage < nstages) CYCLE stages

            if (ierr /= -1) ierr = 0
          
            if (drutes_config%check4mass) then

              call make_print("separately")
              call do_masscheck()
            
            end if

            call results_extractor()

            success = .true.
            iter_succesfull = .true.

            EXIT stages

          else

            pde_common%xvect(:,2) = pde_common%xvect(:,3)
          
            xvect_stamp = xvect_stamp + 1

          end if

          if (stage_itcount >= max_itcount) then

            ierr = 1
            success = .false.
            iter_succesfull = .false.
            call results_eraser()
            EXIT stages

          end if

        end do

      end do stages

      ! the time step control (fem::evol_dt) compares the iteration count with max_itcount: the stages are
      ! separate Picard iterations, the largest count of a stage is reported
      itcount = stage_itmax

      if (allocated(pde_common%active)) deallocate(pde_common%active)


      contains


        !> .true. if the process is solved in the current stage (always for an unstaged solution)
        !> staged solution: xvect(:,3) = xvect(:,2) for the degrees of freedom of the processes outside the
        !! current stage
        subroutine restore_inactive()

          integer(kind=ikind) :: iproc, inode, kdof


          if (.not. allocated(pde_common%active)) RETURN

          do iproc=1, ubound(pde,1)

            if (pde_common%active(iproc)) CYCLE

            do inode=1, ubound(pde(iproc)%permut,1)

              kdof = pde(iproc)%permut(inode)

              if (kdof > 0) then

                pde_common%xvect(kdof,3) = pde_common%xvect(kdof,2)

              end if

            end do

          end do

        end subroutine restore_inactive


        function proc_active(iproc) result(act)

          !> process number
          integer(kind=ikind), intent(in) :: iproc

          logical :: act


          act = .true.

          if (allocated(pde_common%active)) act = pde_common%active(iproc)


        end function proc_active

    end subroutine solve_picard


  !> solves the problem using the Picard method with the Anderson acceleration (src/femtools/anderson.f90):
  !! the next iterate combines the last aa_depth + 1 Picard results instead of taking the last one, otherwise
  !! the same as solve_picard (iteration method 3 in global.conf)
    subroutine solve_anderson(ierr, success)

      use typy
      use globals
      use global_objs
      use pde_objs
      use RE_constitutive
      use feminittools
      use fem_tools
      use linAlg
      use debug_tools
      use solvers
      use postpro
      use decomp_tools
      use decomp_vars
      use simplelinalg
      use debug_tools
      use mtxiotools
      use core_tools
      use solver_interfaces
      use global4solver
      use anderson

!       use decomposer


      integer, intent(out) :: ierr
      integer(kind=ikind) ::  fin, pcg_it
      logical, intent(out) :: success
      integer(kind=ikind) :: i, proc,j, m, l, k, top, bot
      real(kind=rkind) :: error, loc_error, reps_err, l1, l2
      logical :: dt_fine
      integer :: ierr_loc, ll
      real(kind=rkind), dimension(:), allocatable :: vcttmp
      real(kind=rkind) :: lambda_l, lambda_h, tmpxx=0, maxtime=0, solver_start, solver_end, picard_old
      !> Picard change of the first iteration
      real(kind=rkind) :: picard_first
      !> largest change of the solution of each equation in the current iteration (L-infinity norm)
      real(kind=rkind), dimension(ubound(pde,1)) :: linf
      !> number of consecutive iterations with a growing Picard change
      integer(kind=ikind) :: picard_grows
      !> current stage and number of stages of a staged solution (pde_common%stage)
      integer(kind=ikind) :: stage, nstages
      !> iteration count of the current stage and the largest one of all stages
      integer(kind=ikind) :: stage_itcount, stage_itmax
      !> the current stage is nonlinear
      logical :: stage_nonlinear
      !> weights of the Anderson acceleration, 1/tolerance of the equation of each degree of freedom
      real(kind=rkind), dimension(:), allocatable :: aa_w
      !> number of consecutive iterations with a growing change that rejects the time step
      integer(kind=ikind), parameter :: aa_grow_max = 4
      
     
!      real(kind=rkind), dimension(2) :: printtimes
!      logical, dimension(2) :: printed = .false.
!      integer(kind=ikind) :: printpos = 1
!      character(len=124) :: mtxname
      
      integer, save :: pocitac=0
      character(len=100) :: soubor

      proc = ubound(pde,1)
      fin = maxval(pde(proc)%permut(:))
      itcount = 0
      allocate(vcttmp(ubound(pde_common%bvect,1)))

      ! one way couplings are solved in stages (pde_common%stage), otherwise all processes together
      if (allocated(pde_common%stage)) then

        nstages = maxval(pde_common%stage)

        if (.not. allocated(pde_common%active)) allocate(pde_common%active(ubound(pde,1)))

      else

        nstages = 1

      end if

      stage_itmax = 0

      if (aa_depth > 0) then

        allocate(aa_w(fin))

        aa_w = 0

        do proc=1, ubound(pde,1)

          do i=1, ubound(pde(proc)%permut,1)

            k = pde(proc)%permut(i)

            if (k > 0) aa_w(k) = 1.0_rkind/pde(proc)%picard_tol

          end do

        end do

      end if
      
!      printtimes = [10.0_rkind, 200.0_rkind]

      stages: do stage = 1, nstages

        if (nstages > 1) then

          pde_common%active = (pde_common%stage == stage)

          stage_nonlinear = pde_common%stage_nonlinear(stage)

        else

          stage_nonlinear = pde_common%nonlinear

        end if

        stage_itcount = 0

        picard_old = huge(picard_old)

        picard_first = huge(picard_first)

        picard_grows = 0

        call aa_reset()
      
        do

          itcount = itcount + 1

          stage_itcount = stage_itcount + 1

          stage_itmax = max(stage_itmax, stage_itcount)

    
          call assemble_mat(ierr)

          if (record_solver_time) call cpu_time(solver_start)
        
          solver_error = .false.
          call solve_matrix(spmatrix, pde_common%bvect(1:fin), pde_common%xvect(1:fin,3),  itmax1=fin, &
              reps1=1e-14_rkind, itfin1=pcg_it, repsfin1=reps_err)

          ! staged solution: the processes outside the current stage keep their values (their rows were
          ! identities with a zero right-hand side, see assemble_mat)
          call restore_inactive()
            
          xvect_stamp = xvect_stamp + 1
            
          if (solver_error) then

            ierr = 1
            success = .false.
            iter_succesfull = .false.
            call write_log("linear solver failed, time step rejected")
            ! restart the step from the previous time level, as for a failed Picard iteration
            call results_eraser()
            EXIT stages

          end if
        
        
          if (itersolver) then

            write(unit=file_itcg, fmt=*) time, pcg_it, reps_err
            call flush(file_itcg)

          end if
            
          if (record_solver_time) then

            call cpu_time(solver_end)
            write(unit=solver_time_file, fmt=*) time, solver_end - solver_start
            call flush(solver_time_file)

          end if
          
  
          ! a linear solver failure is reported by solver_error above (the former proxy pcg_it > 0.55*fin,
          ! which shortened the time step, only matched GMRES on small systems)
          ierr = 0
		  
    
          ! largest change of the solution of each equation (L-infinity norm, in the units of its solution)
          ! scaled by the tolerance of that equation; converged when error <= iter_criterion (1 by default),
          ! i.e. every equation is within its own tolerance (mixed units of coupled problems are not compared);
          ! in a staged solution only the equations of the current stage are tested
          error = 0

          linf = 0

          do proc=1, ubound(pde,1)

            if (.not. proc_active(proc)) CYCLE

            do i=1, ubound(pde(proc)%permut,1)

              k = pde(proc)%permut(i)

              if (k > 0) then

                linf(proc) = max(linf(proc), abs(pde_common%xvect(k,2) - pde_common%xvect(k,3)))

              end if

            end do

            error = max(error, linf(proc)/pde(proc)%picard_tol)

          end do
        
        
          write(unit=terminal, fmt=*) "Nonlinear solver convergence criterion (max change/tolerance):", error
        
          ! time, scaled criterion, largest change of each equation in its units
          write(unit=file_picard, fmt=*) time, error, linf
   
          if (stage_itcount == 1 .or. error <= iter_criterion) then

            do proc=1, ubound(pde,1)

              if (.not. proc_active(proc)) CYCLE

              top = pde(proc)%permut(1)
              bot = pde(proc)%permut(ubound(pde(proc)%permut,1))
              dt_fine = pde(proc)%dt_check()

            end do

          else

            dt_fine = .true.

          end if


          if (.not.(dt_fine)) then

            ierr = 2
            success = .false.
            EXIT stages

          end if
        
          ! the Anderson iterates are not monotone in the first iterations: a growing change restarts the
          ! acceleration (the history is cleared, the next iterate is the Picard result), the time step is
          ! rejected only if the change grows in aa_grow_max consecutive iterations, stagnation is stopped by
          ! max_itcount
          if (stage_itcount == 1) picard_first = error

          if (stage_itcount >= 2 .and. error > picard_old) then

            picard_grows = picard_grows + 1

            call aa_reset()

          else

            picard_grows = 0

          end if

          if (picard_grows >= aa_grow_max) then

            ierr = 2
            success = .false.
            call results_eraser()
            EXIT stages

          end if

          picard_old = error
        
          if (isnan(error)) then

            ierr = 2
            success = .false.
            call results_eraser()
            EXIT stages

          end if
				

          ! a linear problem (stage) is solved exactly by the first iteration
          if (error <= iter_criterion .or. .not. stage_nonlinear) then

            ! the next stage is solved with the converged values of this stage
            pde_common%xvect(:,2) = pde_common%xvect(:,3)
          
            xvect_stamp = xvect_stamp + 1

            if (stage < nstages) CYCLE stages

            if (ierr /= -1) ierr = 0
          
            if (drutes_config%check4mass) then

              call make_print("separately")
              call do_masscheck()
            
            end if

            call results_extractor()

            success = .true.
            iter_succesfull = .true.

            EXIT stages

          else

            if (aa_depth > 0) then

              ! Anderson acceleration: the next iterate combines the last Picard results
              call aa_mix(pde_common%xvect(1:fin,2), pde_common%xvect(1:fin,3), aa_w, fin)

            else

              pde_common%xvect(:,2) = pde_common%xvect(:,3)

            end if
          
            xvect_stamp = xvect_stamp + 1

          end if

          if (stage_itcount >= max_itcount) then

            ierr = 1
            success = .false.
            iter_succesfull = .false.
            call results_eraser()
            EXIT stages

          end if

        end do

      end do stages

      ! the time step control (fem::evol_dt) compares the iteration count with max_itcount: the stages are
      ! separate Picard iterations, the largest count of a stage is reported
      itcount = stage_itmax

      if (allocated(pde_common%active)) deallocate(pde_common%active)


      contains


        !> .true. if the process is solved in the current stage (always for an unstaged solution)
        !> staged solution: xvect(:,3) = xvect(:,2) for the degrees of freedom of the processes outside the
        !! current stage
        subroutine restore_inactive()

          integer(kind=ikind) :: iproc, inode, kdof


          if (.not. allocated(pde_common%active)) RETURN

          do iproc=1, ubound(pde,1)

            if (pde_common%active(iproc)) CYCLE

            do inode=1, ubound(pde(iproc)%permut,1)

              kdof = pde(iproc)%permut(inode)

              if (kdof > 0) then

                pde_common%xvect(kdof,3) = pde_common%xvect(kdof,2)

              end if

            end do

          end do

        end subroutine restore_inactive


        function proc_active(iproc) result(act)

          !> process number
          integer(kind=ikind), intent(in) :: iproc

          logical :: act


          act = .true.

          if (allocated(pde_common%active)) act = pde_common%active(iproc)


        end function proc_active

    end subroutine solve_anderson
    
    subroutine assemble_mat(ierr)

      use typy
      use globals
      use global_objs
      use pde_objs
      use capmat
      use stiffmat
      use feminittools
      use geom_tools
      use fem_tools
      use re_constitutive
      use linAlg
      use solver_interfaces
      use debug_tools

      integer, intent(out) :: ierr

      integer(kind=ikind) :: i,j,k,l, proc, ll, limits, ii,jj
            
      type(integpnt_str) :: quadpnt
      
      real(kind=rkind) :: value

      call null_problem(spmatrix, pde_common%bvect)
      
      limits = ubound(stiff_mat,1)/ubound(pde,1)

      do i=1, elements%kolik

        if (allocated(pde(1)%assembly_mask)) then

          if (.not. pde(1)%assembly_mask(i)) cycle

        end if

        pde_common%current_el = i

        processes: do proc=1, ubound(pde,1)

		    do j=1+(proc-1)*limits, ubound(elements%data,2) + (proc-1)*limits

		      ll = j - (proc-1)*ubound(stiff_mat,1)/ubound(pde,1)
		      k = pde(proc)%permut(elements%data(i,ll))

		      if (k > 0) then

            elnode_prev(j) = pde_common%xvect(k,1)

		      else

            k = nodes%edge(elements%data(i,ll))

            if (associated(pde(proc)%boundary_history)) then

              value = pde(proc)%boundary_history(i, ll, 1_ikind)

            else

              call pde(proc)%bc(k)%value_fnc(pde(proc), i, ll, value)

            end if

            elnode_prev(j) = value

		      end if

		    end do

        end do processes

        call build_bvect(i, time_step)

        call build_stiff_np(i, time_step)

        call pde_common%time_integ(i)

        call apply_element_stabilization(i, time_step)
 

        stiff_mat = stiff_mat + cap_mat 
        


        call in2global(i,spmatrix, pde_common%bvect)

      end do

      ! staged solution: the equations of the processes outside the current stage are identities with a zero
      ! right-hand side (in2global skips their rows and moves their known values xvect(:,2) to the right-hand
      ! side of the active rows), so the relative residual of an iterative solver is that of the active stage
      ! alone (a right-hand side u = current value made the pressure heads dominate |b| and left the transport
      ! rows of the 3D problems unconverged); solve_picard restores the values after the solve
      if (allocated(pde_common%active)) then

        do proc=1, ubound(pde,1)

          if (pde_common%active(proc)) CYCLE

          do i=1, ubound(pde(proc)%permut,1)

            k = pde(proc)%permut(i)

            if (k > 0) then

              call spmatrix%set(1.0_rkind, k, k)

              pde_common%bvect(k) = 0.0_rkind

            end if

          end do

        end do

      end if

      printedk=.false.

    end subroutine assemble_mat
    
    
    !> Conservative boundary fluxes for the time step that has just been accepted (any dimension).
    !!
    !! The element matrices are rebuilt at the converged solution, exactly as in assemble_mat, and the residual
    !! R_i = sum_e (A_e u_e - b_e)_i of the discrete equations is taken at the boundary nodes. R_i/dt is the
    !! flux the scheme exchanged through node i (negative = inflow, the sign used in the .flux files).
    !! The contributions of the flux facets (Neumann, free drainage, ...) are known per facet and go to the
    !! facet's boundary ID; what remains at a node (the Dirichlet or seepage reaction, plus the Picard residual)
    !! goes to the node's ID. The sum over all IDs therefore equals the change of storage in the scheme.
    !! The residual of a transport equation in the advective form (pde_str%advective_bcflux) contains the dispersive
    !! boundary flux only, its advective part is added: the water exchanged through the node i times u_i if the
    !! water flow is solved (pde_str%carrier_proc, add_bcflux), this closes the mass balance of the solute up to the time step error
    !! (sum_i u_i int q.grad(phi_i) = sum_i u_i (storage of water + outflow of water)_i) and gives no flux through
    !! a boundary without water flow; int_F q.n u dS for a prescribed q (bcflux_advective).
    !! Must be called after results_extractor (xvect(:,4) = previous time level, solution = new level)
    !! and after time was advanced by time_step.
    subroutine bcflux_conservative()
      use typy
      use globals
      use global_objs
      use pde_objs
      use capmat
      use stiffmat
      use geom_tools
      use facet_integrals, only: facet_mass_matrix, facet_load_vector

      integer(kind=ikind) :: i, j, k, ll, proc, limits, kk, kkk, nd, m, maxid, facecode, savededge, D, idf
      integer(kind=ikind), dimension(3) :: facend
      real(kind=rkind) :: value, facearea, faceval, savedtime
      real(kind=rkind), dimension(:), allocatable :: unew, rloc
      !> xvect(:,1) saved during the flux assembly
      real(kind=rkind), dimension(:), allocatable :: xprev
      real(kind=rkind), dimension(:,:), allocatable :: rnode, known
      real(kind=rkind), dimension(3) :: robin, coef
      real(kind=rkind), dimension(4,4) :: mrob
      real(kind=rkind), dimension(4) :: brob
      logical, dimension(:), allocatable :: bcelement
      integer(kind=ikind), dimension(:), allocatable :: bccode
      type(bcpts_str) :: bcpts

      if (.not. allocated(elements%bfaceid)) return

      D = drutes_config%dimen
      maxid = max(maxval(nodes%edge), maxval(elements%bfaceid), 101_ikind)

      if (allocated(bcid_flux)) then
        if (ubound(bcid_flux,1) /= maxid .or. ubound(bcid_flux,2) /= ubound(pde,1)) deallocate(bcid_flux)
      end if
      if (.not. allocated(bcid_flux)) allocate(bcid_flux(101:maxid, ubound(pde,1)))
      bcid_flux = 0

      limits = ubound(stiff_mat,1)/ubound(pde,1)
      allocate(unew(ubound(stiff_mat,1)), rloc(ubound(stiff_mat,1)), bccode(ubound(stiff_mat,1)))
      allocate(rnode(nodes%kolik, ubound(pde,1)), known(nodes%kolik, ubound(pde,1)))
      allocate(bcpts%border(D))
      rnode = 0
      known = 0

      ! elements that touch the boundary
      allocate(bcelement(elements%kolik))
      do i=1, elements%kolik
        bcelement(i) = any(nodes%edge(elements%data(i,:)) > 100)
      end do

      ! the solver evaluated the boundary values at the beginning of the step
      savedtime = time
      time = time - time_step

      ! the same for the previous time level: results_extractor has already moved the new solution to
      ! xvect(:,1), the coefficients that read the previous level from xvect(:,1) (the mixed form sources of
      ! Re_dual and freeze) need the level of the beginning of the step, which is in xvect(:,4)
      allocate(xprev(ubound(pde_common%xvect,1)))

      xprev = pde_common%xvect(:,1)

      pde_common%xvect(:,1) = pde_common%xvect(:,4)

      xvect_stamp = xvect_stamp + 1

      do i=1, elements%kolik

        if (.not. bcelement(i)) cycle

        if (allocated(pde(1)%assembly_mask)) then
          if (.not. pde(1)%assembly_mask(i)) cycle
        end if

        pde_common%current_el = i

        do proc=1, ubound(pde,1)
          do j=1+(proc-1)*limits, ubound(elements%data,2) + (proc-1)*limits
            ll = j - (proc-1)*limits
            nd = elements%data(i,ll)
            k = pde(proc)%permut(nd)
            if (k > 0) then
              elnode_prev(j) = pde_common%xvect(k,4)
            else
              if (associated(pde(proc)%boundary_history)) then
                value = pde(proc)%boundary_history(i, ll, 1_ikind)
              else
                call pde(proc)%bc(nodes%edge(nd))%value_fnc(pde(proc), i, ll, value)
              end if
              elnode_prev(j) = value
            end if
            unew(j) = pde(proc)%solution(nd)
            if (nodes%edge(nd) > 100) then
              call pde(proc)%bc(nodes%edge(nd))%value_fnc(pde(proc), i, ll, code=bccode(j))
            else
              bccode(j) = 0
            end if
          end do
        end do

        call build_bvect(i, time_step)
        call build_stiff_np(i, time_step)
        call pde_common%time_integ(i)
        call apply_element_stabilization(i, time_step)
        stiff_mat = stiff_mat + cap_mat

        rloc = matmul(stiff_mat, unew) - bside

        do proc=1, ubound(pde,1)
          do ll=1, ubound(elements%data,2)
            nd = elements%data(i,ll)
            rnode(nd, proc) = rnode(nd, proc) + rloc(ll + (proc-1)*limits)
          end do
        end do

        ! known contributions of the flux facets, the same integration as in fem_tools::in2global
        do proc=1, ubound(pde,1)
          do kk=1, D+1
            m = elements%bfaceid(i, kk)
            if (m == 0) cycle
            if (elements%bfacedup(i, kk)) cycle
            if (m > 0) then
              if (m < lbound(pde(proc)%bc,1) .or. m > ubound(pde(proc)%bc,1)) cycle
            end if
            facend = facet_local(kk, D)
            facearea = facet_measure(i, kk)
            bcpts%border = facend(1:D)
            bcpts%extpt = kk

            if (pde(proc)%advective_bcflux .and. pde(proc)%carrier_proc == 0) then

              ! facet ID, for a facet with mixed node IDs (m < 0) the parts of its nodes
              call bcflux_advective(i, kk, proc, unew((proc-1)*limits+1:(proc-1)*limits+D+1), brob(1:D+1))

              do ll=1, D+1

                idf = m

                if (m < 0) then

                  idf = nodes%edge(elements%data(i, ll))

                end if

                if (idf > 100) then

                  bcid_flux(idf, proc) = bcid_flux(idf, proc) + brob(ll)

                end if

              end do

            end if

            ! Robin facet: outflow int_F (alpha*u - alpha*u_ext - q_0) phi_i, the same integration as in2global
            if (m > 0) then
              if (pde(proc)%bc(m)%robin) then
                nd = elements%data(i, facend(1))
                savededge = nodes%edge(nd)
                nodes%edge(nd) = m
                call pde(proc)%bc(m)%value_fnc(pde(proc), i, facend(1), valarray=robin, bcpts=bcpts)
                nodes%edge(nd) = savededge
                coef(1:D) = robin(1)
                call facet_mass_matrix(i, kk, coef(1:D), mrob(1:D+1, 1:D+1))
                coef(1:D) = robin(1)*robin(2) + robin(3)
                call facet_load_vector(i, kk, coef(1:D), brob(1:D+1))
                brob(1:D+1) = matmul(mrob(1:D+1, 1:D+1), unew((proc-1)*limits+1:(proc-1)*limits+D+1)) - brob(1:D+1)
                do ll=1, D+1
                  nd = elements%data(i, ll)
                  call add_bcflux(m, proc, nd, brob(ll))
                  known(nd, proc) = known(nd, proc) + brob(ll)
                end do
                cycle
              end if
            end if
            do kkk=1, D
              ll = facend(kkk)
              if (bccode(ll + (proc-1)*limits) == 1 .or. bccode(ll + (proc-1)*limits) == 4) cycle
              nd = elements%data(i, ll)
              savededge = nodes%edge(nd)
              if (m > 0) then
                nodes%edge(nd) = m
              else if (savededge <= 100) then
                cycle
              end if
              idf = nodes%edge(nd)
              call pde(proc)%bc(idf)%value_fnc(pde(proc), i, ll, code=facecode)
              if (facecode == 2) then
                call pde(proc)%bc(idf)%value_fnc(pde(proc), element=i, node=ll, value=faceval, bcpts=bcpts)
                call add_bcflux(idf, proc, nd, -faceval*facearea/D)
                known(nd, proc) = known(nd, proc) - faceval*facearea/D
              else if (facecode == 5) then
                ! Robin node on a facet with mixed node IDs (lumped, as in in2global)
                call pde(proc)%bc(idf)%value_fnc(pde(proc), i, ll, valarray=robin)
                faceval = (robin(1)*(unew(ll + (proc-1)*limits) - robin(2)) - robin(3))*facearea/D
                call add_bcflux(idf, proc, nd, faceval)
                known(nd, proc) = known(nd, proc) + faceval
              end if
              nodes%edge(nd) = savededge
            end do
          end do
        end do

      end do

      time = savedtime

      pde_common%xvect(:,1) = xprev

      xvect_stamp = xvect_stamp + 1

      deallocate(xprev)

      ! remainder (Dirichlet or seepage reaction) goes to the node's boundary ID
      do proc=1, ubound(pde,1)
        do nd=1, nodes%kolik
          if (nodes%edge(nd) > 100) then
            call add_bcflux(nodes%edge(nd), proc, nd, rnode(nd, proc)/time_step - known(nd, proc))
          end if
        end do
      end do

    end subroutine bcflux_conservative


    !> Adds the outflow of a process through a boundary node to the flux of the boundary ID and, if the process is
    !! the water flow that carries a transport equation in the advective form, the solute leaving with this water.
    subroutine add_bcflux(id, proc, nd, outflow)
      use typy
      use globals
      use pde_objs

      !> boundary ID
      integer(kind=ikind), intent(in) :: id
      !> process number
      integer(kind=ikind), intent(in) :: proc
      !> node number
      integer(kind=ikind), intent(in) :: nd
      !> outflow through the node (positive = outflow)
      real(kind=rkind), intent(in) :: outflow

      integer(kind=ikind) :: p


      bcid_flux(id, proc) = bcid_flux(id, proc) + outflow

      do p=1, ubound(pde,1)

        if (pde(p)%advective_bcflux .and. pde(p)%carrier_proc == proc) then

          bcid_flux(id, p) = bcid_flux(id, p) + outflow*pde(p)%solution(nd)

        end if

      end do

    end subroutine add_bcflux


    !> Advective outflow int_F (q.n) u phi_i dS through a boundary facet, q is the convection vector of the process
    !! (element average over the Gauss points, the same as in ADE_fnc::ADE_robin), n the outward normal.
    subroutine bcflux_advective(el, facet, proc, u, outflow)
      use typy
      use globals
      use global_objs
      use pde_objs
      use geom_tools, only: facet_normal
      use facet_integrals, only: facet_mass_matrix

      !> element number
      integer(kind=ikind), intent(in) :: el
      !> local number of the vertex opposite the facet
      integer(kind=ikind), intent(in) :: facet
      !> process number
      integer(kind=ikind), intent(in) :: proc
      !> solution of the process at the nodes of the element
      real(kind=rkind), dimension(:), intent(in) :: u
      !> advective outflow assigned to the nodes of the element (positive = outflow)
      real(kind=rkind), dimension(:), intent(out) :: outflow

      integer(kind=ikind) :: l, D

      real(kind=rkind), dimension(3) :: q, ql, normal, coef

      real(kind=rkind), dimension(4,4) :: mloc

      type(integpnt_str) :: quadpnt


      D = drutes_config%dimen

      quadpnt%type_pnt = gqnd

      quadpnt%element = el

      quadpnt%column = 2

      q = 0.0_rkind

      do l=1, ubound(gauss_points%weight,1)

        quadpnt%order = l

        call pde(proc)%pde_fnc(proc)%convection(pde(proc), elements%material(el), quadpnt, vector_out=ql(1:D))

        q(1:D) = q(1:D) + ql(1:D)*gauss_points%weight(l)

      end do

      q(1:D) = q(1:D)/sum(gauss_points%weight)

      normal(1:D) = facet_normal(el, facet)

      coef(1:D) = dot_product(q(1:D), normal(1:D))

      call facet_mass_matrix(el, facet, coef(1:D), mloc(1:D+1, 1:D+1))

      outflow(1:D+1) = matmul(mloc(1:D+1, 1:D+1), u(1:D+1))

    end subroutine bcflux_advective


    subroutine results_extractor()

      use typy
      use globals
      use global_objs
      use pde_objs

      integer(kind=ikind) :: i, j, proc, nd, edge
      real(kind=rkind) :: value

      
      do proc=1, ubound(pde,1)

        do i=1, elements%kolik

          do j=1, ubound(elements%data,2)

            nd = elements%data(i,j)

            if (pde(proc)%permut(nd) > 0) then

              pde(proc)%solution(nd) = pde_common%xvect(pde(proc)%permut(nd),3)

            else

              edge = nodes%edge(nd)

              if (associated(pde(proc)%boundary_history)) then

                value = pde(proc)%boundary_history(i, j, 3_ikind)

              else

                call pde(proc)%bc(edge)%value_fnc(pde(proc), i, j, value)

              end if

              pde(proc)%solution(nd) = value

            end if

          end do

        end do

      end do

      pde_common%xvect(:,4) = pde_common%xvect(:,1)
      pde_common%xvect(:,1) = pde_common%xvect(:,3)
      pde_common%xvect(:,2) = pde_common%xvect(:,3)
      
      xvect_stamp = xvect_stamp + 1

    end subroutine results_extractor
    
    subroutine results_eraser()

      use pde_objs
    
      pde_common%xvect(:,2) = pde_common%xvect(:,1)
      pde_common%xvect(:,3) = 0
      
      xvect_stamp = xvect_stamp + 1
    
    end subroutine results_eraser
    


end module femmat

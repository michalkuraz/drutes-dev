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

!> \file solver_interfaces.f90
!! \brief interfaces for different solvers, so that can be linked to pde_objs::solve_matrix
!<



module solver_interfaces
  use mtx
  public :: LDU_face, LDU_face_mindg
  public :: LDU_uncoupled_face
  public :: CG_face
  public :: CG_normal_face
  public :: jacobi_face
  public :: null_problem
  public :: gmres_face
  public :: krylov_face

  
 contains
 
    subroutine geteigenvals(A, l1, l2)
      use typy
      use mtx
      use matmod
      
      class(matrix), intent(in), target :: A
      real(kind=rkind), intent(out) :: l1, l2
      
      class(matrix), pointer :: asp
      type(symmul) :: asym
      
      asp => A
      call asym%setdata(asp)
      call estimeigvalues(asym,l1,l2)
      
      print *, "max. min. eigenvalues:", l1, l2, "conditioning:", l1/l2
    
    end subroutine geteigenvals
    
    
    subroutine LDU_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use typy
      use sparsematrix
      use solvers
      use pde_objs
      use reorder
      use core_tools
      use global4solver
      use simplelinalg
      
      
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
      type(smtx) :: mtx2
      
      integer(kind=ikind), dimension(:), allocatable, save :: p1, p2
      real(kind=rkind), dimension(:), allocatable, save :: bpermut, bbalanced
      integer, save :: pivtype = -1
      !> working linked-list matrix for the in-place LDU decomposition of a matrix of another type
      type(smtx), save :: ldu_work
      integer(kind=ikind) :: i
      
  !! pivtype -- method of pivoting
  !! 0 ... no pivoting (not recommended)
  !! 1 ... full pivoting (use both permutation vector)
  !! 2 ... column pivoting (requires perm1 only)
  !! 3 ... row pivoting (requires perm2 only)
  !! 4 ... diagonal pivoting (symmetric matrix only)
  !! 5 ... diagonal pivoting with minimal degree 
  

      pivtype = 5


      if (.not. allocated(p1)) then
        allocate(p1(ubound(b,1)))
        allocate(p2(ubound(b,1)))
      end if


      if ( cut(solver_name) == "LDUbalanced") then
        if (.not. allocated(bbalanced)) allocate(bbalanced(ubound(b,1)))
        bbalanced = b
        call unify_rows(A, bbalanced)
      end if
                
      
  

      ! the LDU decomposition is computed in place with fill-in: a linked-list matrix (domain decomposition) is
      ! decomposed itself as before, any other matrix (the CSR matrix globals::spmatrix) is copied into the
      ! linked-list working matrix ldu_work, so that its pattern stays the pattern of the assembly
      select type (A)

        class is (smtx)

          call LDUd(A, pivtype=pivtype, ilev=0, perm1=p1, perm2=p2)

          if ( cut(solver_name) == "LDUbalanced") then
            call LDUback(A, bbalanced, x, p1=p1, p2=p2)
          else
            call LDUback(A, b, x, p1=p1, p2=p2)
          end if

        class default

          call copy2smtx(A, ldu_work)

          call LDUd(ldu_work, pivtype=pivtype, ilev=0, perm1=p1, perm2=p2)

          if ( cut(solver_name) == "LDUbalanced") then
            call LDUback(ldu_work, bbalanced, x, p1=p1, p2=p2)
          else
            call LDUback(ldu_work, b, x, p1=p1, p2=p2)
          end if

      end select

        
      if (present(itfin1)) then 
        itfin1 = 1
      end if
!      else
!!        call RCM(A,p1)
!!        call copyperm(source=A, dest=mtx2,permi=p1, permj=p1)
!!        call LDUd(mtx2)
!        call LDUd(A, pivtype=5, ilev=0, perm1=p1, perm2=p2)
!        if (.not. allocated(bpermut)) allocate(bpermut(ubound(b,1)))
        
!        if (cut(solver_name) == "LDUbalanced") then
!          bpermut = bbalanced(p1)
!        else
!          bpermut = b(p1)
!        end if
        
!        call LDUback(mtx2,bpermut,x)
!        x(p1) = x
!      end if
      
!      if (present(itfin1)) itfin1 = 1
        

    end subroutine LDU_face
    
    
    subroutine gmres_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
                
      use mtx
      use typy
      use sparsematrix
      use globals
      use global_objs
      use pde_objs
      use simplelinalg
      use gmres_solver
      use debug_tools
      use global4solver
      use core_tools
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
      
      
      integer(kind=ikind) :: nrestart, nit, itfin
      real(kind=rkind) :: gmres_reps, gmres_reps_abs, repsfin
      integer(kind=ikind) :: converge, fin
      real(kind=rkind) :: bnorm, relres



      nrestart = 45
      
      nit = nrestart * 10
      
      fin = spmatrix%getn()
      
      
!      call diag_precond(a=spmatrix, x=pde_common%xvect(1:fin,3), mode=1)
    call unify_rows(spmatrix, pde_common%bvect(1:fin))

      gmres_reps_abs=reps1
      

      
      call gmres(fin, x, b, nit, reps1, Ax4gmres, dummycond4gmres, nrestart, gmres_reps_abs, 0_ikind, itfin1, repsfin1, &
                  converge)

      repsfin1 = sqrt(repsfin1)

      ! The stopping test inside gmres (1e-14 relative AND absolute) is often not reached even for a good
      ! solution, so the iteration limit alone (converge /= 0) does not mean failure. Decide on the true
      ! relative residual of the (row-scaled) system instead: above lin_relres_tol the solution is not
      ! used and femmat rejects the step (solver_error).
      if (converge /= 0) then
      
        bnorm = norm2(b)
        
        relres = norm2(b - spmatrix%mul(x))
        
        if (bnorm > 0) relres = relres/bnorm
        
        if (relres > lin_relres_tol) then
          solver_error = .true.
          call write_log("GMRES not converged, true relative residual:", real1=relres)
        end if
        
      end if
                  
  !    call diag_precond(a=spmatrix, x=pde_common%xvect(1:fin,3), mode=-1)     

      
    end subroutine gmres_face
      
      
    
    subroutine LDU_face_mindg(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use typy
      use sparsematrix
      use solvers
      use pde_objs
      use reorder
      use core_tools
      use global4solver
      use simplelinalg
      
      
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
      
      
      integer(kind=ikind), dimension(:), allocatable, save :: p1, p2
      integer(kind=ikind) :: n
      !> working linked-list matrix for the in-place LDU decomposition of a matrix of another type
      type(smtx), save :: ldu_work
      
      
      n=A%getn()
      
      if (.not. allocated(p1)) then
        allocate(p1(n))
        allocate(p2(n))
      end if

      select type (A)

        class is (smtx)

          call LDUd(A, pivtype=5, ilev=0, perm1=p1, perm2=p2)

          call LDUback(A, b, x, p1=p1, p2=p2)

        class default

          call copy2smtx(A, ldu_work)

          call LDUd(ldu_work, pivtype=5, ilev=0, perm1=p1, perm2=p2)

          call LDUback(ldu_work, b, x, p1=p1, p2=p2)

      end select
      
      
      
    end subroutine LDU_face_mindg
    
    
    subroutine blockjacobi_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use sparsematrix
      use typy
      use sparsematrix
      use solvers
      use simplelinalg
      use pde_objs
      use debug_tools
      use readtools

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
      integer :: ilevel
      integer(kind=ikind), dimension(:,:), allocatable, save :: blindex
      integer(kind=ikind) :: i, start, iters, itmax, j
      character(len=4096) :: msg

      if (.not. present(ilev1) ) then
        ilevel = 0
      else
        ilevel = ilev1
      end if
  

      if (.not. allocated(blindex)) then
        allocate(blindex(ubound(pde,1),2))
        do i=1, ubound(pde,1)
          blindex(i,2) = maxval(pde(i)%permut)
        end do 
        
        do i=1, ubound(pde,1)
          blindex(i,1) = huge(blindex(1,1))
          do j=1, ubound(pde(i)%permut,1)
            if (pde(i)%permut(j) /=0 ) then
              if (pde(i)%permut(j) < blindex(i,1)) blindex(i,1) = pde(i)%permut(j)
            end if
          end do
        end do
      end if
      

      
      
!      itmax =  int(itfin1/10.0)+1
      itmax = itmax1
      
      if (ubound(pde,1) == 1) then
        write(msg, fmt=*) "incorrect solver setup from drutes.conf/solver.conf", new_line("a"), &
                           "this is not a coupled problem, don't use Block-Jacobi", new_line("a"), &
                           "correct solver is either PCG or LDU"
        call file_error(file_solver, msg)
      end if
      
      call block_jacobi(A, x, b, blindex, iters, reps1, itmax, .true.)
    
      
    end subroutine blockjacobi_face
    
    
     subroutine LDU_uncoupled_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use sparsematrix
      use typy
      use sparsematrix
      use solvers
      use simplelinalg
      use pde_objs
      use debug_tools
      use readtools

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
      integer :: ilevel
      integer(kind=ikind), dimension(:,:), allocatable, save :: blindex
      integer(kind=ikind) :: i, start, iters, itmax, j
      character(len=4096) :: msg

      if (.not. present(ilev1) ) then
        ilevel = 0
      else
        ilevel = ilev1
      end if


      if (.not. allocated(blindex)) then
        allocate(blindex(ubound(pde,1),2))
        do i=1, ubound(pde,1)
          blindex(i,2) = maxval(pde(i)%permut)
        end do 
        
        do i=1, ubound(pde,1)
          blindex(i,1) = huge(blindex(1,1))
          do j=1, ubound(pde(i)%permut,1)
            if (pde(i)%permut(j) /=0 ) then
              if (pde(i)%permut(j) < blindex(i,1)) blindex(i,1) = pde(i)%permut(j)
            end if
          end do
        end do
      end if
      

      
      if (ubound(pde,1) == 1) then
        write(msg, fmt=*) "incorrect solver setup from drutes.conf/solver.conf", new_line("a"), &
                           "this is not a coupled problem, don't use Block-Jacobi", new_line("a"), &
                           "correct solver is either PCG or LDU"
        call file_error(file_solver, msg)
      end if
      
      itmax = int(A%getn()/ubound(pde,1))
      
      call block_jacobi_uncoupled(A, x, b, blindex, itcnt=itfin1, repsexit=repsfin1, maxitcount=itmax)

      
    end subroutine LDU_uncoupled_face
    
    
   

    subroutine CG_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use typy
      use sparsematrix
      use solvers
      use globals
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
      integer :: ilevel

      if (.not. present(ilev1) ) then
        ilevel = 0
      else
        ilevel = ilev1
      end if


      call CG(A=A, b=b,x=x,ilev1=ilevel,itmax1=itmax1,reps1=reps1, itfin1=itfin1, repsfin1=repsfin1)
      write(unit=file_itcg, fmt = *) time, itfin1, repsfin1
      call flush(file_itcg)


    end subroutine CG_face



    subroutine CG_normal_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use typy
      use sparsematrix
      use solvers
      use global4solver
      use globals
      use core_tools
      use pde_objs
      use simplelinalg
      use debug_tools
      
      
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
      integer :: ilevel
      integer(kind=ikind) :: fin, proc

      if (.not. present(ilev1) ) then
        ilevel = 0
      else
        ilevel = ilev1
      end if
      
      proc = ubound(pde,1)
      fin = maxval(pde(proc)%permut(:))


      select case(cut(solver_name))
        case("PCGdiag")

          ! diag_precond needs the weights of the linked-list matrix extsmtx
          select type (A)
            class is (extsmtx)
              call diag_precond(a=A, x=pde_common%xvect(1:fin,3), mode=1)
              call CGnormal(A=A, b=b,x=x,ilev1=ilevel,itmax1=itmax1,reps1=reps1, itfin1=itfin1, repsfin1=repsfin1)
              call diag_precond(a=A, x=pde_common%xvect(1:fin,3), mode=-1)
            class default
              print *, "PCGdiag requires the linked-list matrix, called from solver_interfaces::CG_normal_face"
              ERROR STOP
          end select
        case("PCGbalanced")
  
          call unify_rows(spmatrix, pde_common%bvect(1:fin))
          call CG(A=A, b=b,x=x,ilev1=ilevel,itmax1=itmax1,reps1=reps1, itfin1=itfin1, repsfin1=repsfin1)
      end select

      write(unit=file_itcg, fmt = *) time, itfin1, repsfin1
      call flush(file_itcg)


    end subroutine CG_normal_face

    
    subroutine jacobi_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use sparsematrix
      use typy
      use solvers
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
      
      call jacobi(a,b,x,itmax1, reps1)

    end subroutine jacobi_face
    
    
  subroutine null_problem(A,b)
    use typy
    use globals
    use sparsematrix
    !> matrix, its values are set to zero (the CSR matrix keeps its pattern)
    class(matrix), intent(in out) :: A
    !> optional right-hand side, set to zero
    real(kind=rkind), dimension(:), intent(in out), optional :: b
    integer(kind=ikind) :: n_rows, m_rows

    
    n_rows = A%getn()
    m_rows = A%getm()
  
    call A%init(n_rows,m_rows)
    
    if (present(b)) then
      b = 0.0_rkind
    end if
    
    select type (A)
      class is (extsmtx)
        call A%rowsfilled%clear
    end select
    
  end subroutine null_problem
  
  !(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
  !      ll1,ll2,cond1,opcnt1,errcode1)
  subroutine Minres_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
      use mtx
      use typy
      use sparsematrix
      use solvers
      use simplelinalg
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
      integer :: ilevel
      real(kind = rkind), dimension(:), allocatable:: b_tmp
      
      allocate(b_tmp(size(b,1)))
      if (.not. present(ilev1) ) then
        ilevel = 0
      else
        ilevel = ilev1
      end if
      b_tmp = b
      call unify_rows(a = A, b = b_tmp)
      call MinRes(A=A, b=b_tmp,x=x,ilev1=ilevel,itmax1=itmax1,reps1=reps1)


    end subroutine Minres_face

    !> Preconditioned Krylov solvers on a CSR copy of the matrix (module krylov_precond).
    !! Names in drutes.conf/solver.conf:
    !! - PCGjacobi, PCGilu0 ... symmetric matrices only, stops with an error message otherwise
    !! - BiCGjacobi, BiCGilu0 ... any matrix
    !! - GMRESilu0 ... any matrix, right-preconditioned GMRES(30)
    !! - KRYLOVauto ... ILU(0), PCG if the matrix is symmetric (checked at every solve), otherwise BiCGstab,
    !!   and if BiCGstab breaks down or does not converge, GMRES(30) from the same initial guess
    !! Stops on the true relative residual lin_relres_tol (global4solver). Any failure sets solver_error,
    !! femmat then rejects the time step. If ILU(0) meets a zero pivot, Jacobi is used for that solve.
    subroutine krylov_face(A,b,x,itmax1,reps1,ilev1,itfin1,repsfin1,&
                ll1,ll2,cond1,opcnt1,errcode1)
                
      use typy
      use sparsematrix
      use global4solver
      use core_tools
      use globals
      use krylov_precond
      use csrmatrix
      
      !> matrix of the system
      class(matrix), intent(in out), target :: A
      !> right-hand side
      real(kind=rkind), dimension(:), intent(in) :: b
      !> initial guess on input, solution on output
      real(kind=rkind), dimension(:), intent(in out) :: x
      !> unused, the limit is lin_maxit from solver.conf
      integer(kind=ikind), intent(in), optional :: itmax1
      !> unused, the tolerance is lin_relres_tol from solver.conf
      real(kind=rkind), intent(in), optional :: reps1
      !> unused
      integer, intent(in), optional :: ilev1
      !> number of iterations done
      integer(kind=ikind), intent(out), optional :: itfin1
      !> true relative residual reached
      real(kind=rkind), intent(out), optional :: repsfin1
      !> unused
      real(kind=rkind), intent(out), optional :: ll1, ll2, cond1
      !> unused
      type(tcount), intent(out), optional :: opcnt1
      !> 0 = ok, otherwise failure
      integer, intent(out), optional :: errcode1
      
      !> CSR copy of A
      type(kcsr), save, target :: c
      !> 1 = PCG, 2 = BiCGstab, 3 = GMRES
      integer(kind=ikind) :: method
      !> preconditioner: 1 = Jacobi, 2 = ILU(0)
      integer(kind=ikind) :: ptype
      !> restart length of GMRES
      integer(kind=ikind), parameter :: gmres_restart = 30
      !> .true. for KRYLOVauto
      logical :: auto
      !> initial guess, kept for the GMRES fallback of KRYLOVauto
      real(kind=rkind), dimension(:), allocatable :: x0
      integer(kind=ikind) :: its, its2, ierr
      real(kind=rkind) :: relres


      its = 0
      
      relres = huge(relres)
      
      ! the CSR matrix is used directly, no copy; other matrix types are copied into the CSR storage of c
      select type (A)
        class is (csrmtx)
          call kcsr_from_csrmtx(A, c, ierr)
        class default
          call kcsr_from_smtx(A, c, ierr)
      end select
      
      if (ierr /= 0) then
        call fail("Krylov solver: zero or missing diagonal entry in the matrix")
        RETURN
      end if
      
      auto = .false.
      
      select case(cut(solver_name))
      
        case("GMRESilu0")
          method = 3
          ptype = 2
          
        case("PCGjacobi")
          method = 1
          ptype = 1
          call require_symmetric()
          
        case("PCGilu0")
          method = 1
          ptype = 2
          call require_symmetric()
          
        case("BiCGjacobi")
          method = 2
          ptype = 1
          
        case("BiCGilu0")
          method = 2
          ptype = 2
          
        case default
          ! KRYLOVauto
          auto = .true.
          ptype = 2
          
          if (kcsr_is_symmetric(c, 1e-12_rkind)) then
            method = 1
          else
            method = 2
          end if
          
      end select
      
      
      if (ptype == 2) then
      
        call kcsr_ilu0(c, ierr)
        
        if (ierr /= 0) then
          call write_log("Krylov solver: zero pivot in ILU(0), Jacobi preconditioner used for this solve")
          ptype = 1
        end if
        
      end if
      
      
      select case(method)
      
        case(1)
        
          call kcsr_pcg(c, ptype, b, x, lin_relres_tol, lin_maxit, its, relres, ierr)
          
        case(2)
        
          if (auto) x0 = x
          
          call kcsr_bicgstab(c, ptype, b, x, lin_relres_tol, lin_maxit, its, relres, ierr)
          
          if (auto .and. ierr /= 0) then
          
            call write_log("KRYLOVauto: BiCGstab failed, switching to GMRES, relative residual:", real1=relres)
            
            x = x0
            
            call kcsr_gmres(c, ptype, b, x, lin_relres_tol, lin_maxit, gmres_restart, its2, relres, ierr)
            
            its = its + its2
            
          end if
          
        case(3)
        
          call kcsr_gmres(c, ptype, b, x, lin_relres_tol, lin_maxit, gmres_restart, its, relres, ierr)
          
      end select
      
      
      if (ierr /= 0) call fail("Krylov solver not converged, true relative residual:")
      
      if (present(itfin1)) itfin1 = its
      
      if (present(repsfin1)) repsfin1 = relres
      
      if (present(errcode1)) errcode1 = int(ierr)
      
      
      contains
      
      
        !> PCG is defined only for symmetric matrices, stops with an error message otherwise
        subroutine require_symmetric()
        
        
          if (.not. kcsr_is_symmetric(c, 1e-12_rkind)) then
          
            call write_log("ERROR: the linear solver", text2=cut(solver_name), &
              text3="requires a symmetric matrix, but the matrix of this problem is not symmetric. " // &
              "Select BiCGilu0, GMRESilu0, KRYLOVauto or auto in drutes.conf/solver.conf")
              
            ERROR STOP
            
          end if
          
          
        end subroutine require_symmetric
        
        
        !> reports a failed solve, femmat then rejects the time step
        subroutine fail(text)
        
          !> message for the log
          character(len=*), intent(in) :: text
          
          
          solver_error = .true.
          
          if (relres < huge(relres)) then
            call write_log(text, real1=relres, text2="iterations:", int2=its)
          else
            call write_log(text)
          end if
          
          if (present(itfin1)) itfin1 = its
          
          if (present(repsfin1)) repsfin1 = relres
          
          if (present(errcode1)) errcode1 = 1
          
          
        end subroutine fail
        
      
    end subroutine krylov_face


    !> copies the nonzero entries of A into the linked-list matrix s (working matrix of the LDU decomposition)
    subroutine copy2smtx(A, s)
      use typy
      use mtx
      use sparsematrix

      !> source matrix
      class(matrix), intent(in) :: A
      !> linked-list copy
      type(smtx), intent(in out) :: s

      real(kind=rkind), dimension(:), allocatable, save :: v
      integer(kind=ikind), dimension(:), allocatable, save :: jj
      integer(kind=ikind) :: i, k, nelem


      call s%init(A%getn(), A%getm())

      do i=1, A%getn()

        call A%getrow(i=i, v=v, jj=jj, nelem=nelem)

        do k=1, nelem

          call s%set(v(k), i, jj(k))

        end do

      end do

    end subroutine copy2smtx

end module solver_interfaces

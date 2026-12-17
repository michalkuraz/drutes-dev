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
      class(smtx), intent(in out) :: A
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
                
      
  

      call LDUd(A, pivtype=pivtype, ilev=0, perm1=p1, perm2=p2)
      
      if ( cut(solver_name) == "LDUbalanced") then
        call LDUback(A, bbalanced, x, p1=p1, p2=p2)
      else
        call LDUback(A, b, x, p1=p1, p2=p2)
      end if
        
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
      class(smtx), intent(in out) :: A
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
      !> largest accepted true relative residual ||b - Ax||/||b|| of the row-scaled system
      real(kind=rkind), parameter :: gmres_fail_relres = 1e-10_rkind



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
      ! relative residual of the (row-scaled) system instead: above gmres_fail_relres the solution is not
      ! used and femmat rejects the step (solver_error).
      if (converge /= 0) then
        bnorm = norm2(b)
        relres = norm2(b - spmatrix%mul(x))
        if (bnorm > 0) relres = relres/bnorm
        if (relres > gmres_fail_relres) then
          solver_error = .true.
          write(unit=terminal, fmt=*) "GMRES not converged, true relative residual:", relres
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
      class(smtx), intent(in out) :: A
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
      
      
      n=A%getn()
      
      if (.not. allocated(p1)) then
        allocate(p1(n))
        allocate(p2(n))
      end if

      call LDUd(A, pivtype=5, ilev=0, perm1=p1, perm2=p2)
      call LDUback(A, b, x, p1=p1, p2=p2)
      
      
      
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
      class(smtx), intent(in out) :: A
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
      class(smtx), intent(in out) :: A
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
      class(smtx), intent(in out) :: A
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
      class(smtx), intent(in out) :: A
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

          call diag_precond(a=spmatrix, x=pde_common%xvect(1:fin,3), mode=1)
          call CGnormal(A=A, b=b,x=x,ilev1=ilevel,itmax1=itmax1,reps1=reps1, itfin1=itfin1, repsfin1=repsfin1)
          call diag_precond(a=spmatrix, x=pde_common%xvect(1:fin,3), mode=-1)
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
      class(smtx), intent(in out) :: A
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
    class(extsmtx), intent(in out) :: A
    real(kind=rkind), dimension(:), intent(in out), optional :: b
    integer(kind=ikind) :: n_rows, m_rows

    
    n_rows = A%getn()
    m_rows = A%getm()
  
    call A%init(n_rows,m_rows)
    
    if (present(b)) then
      b = 0.0_rkind
    end if
    
    call A%rowsfilled%clear
    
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
      class(smtx), intent(in out) :: A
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

end module solver_interfaces

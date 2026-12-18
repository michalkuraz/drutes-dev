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



!> \file krylov_precond.f90
!! \brief Preconditioned Krylov solvers working on the CSR arrays of the DRUtES sparse matrix (csrmatrix::csrmtx,
!! used directly without a copy; any other matrix type is copied into CSR storage first).
!! PCG (symmetric matrices only), right-preconditioned BiCGstab and right-preconditioned GMRES(m),
!! preconditioners Jacobi or ILU(0) (ILU(0) = IC(0) for a symmetric matrix).
!! All solvers stop on the true relative residual ||b - Ax||_2 <= rtol*||b||_2, a failure is always
!! reported in ierr, never silent.
!<



module krylov_precond

  use typy

  implicit none

  private

  public :: kcsr_from_smtx
  public :: kcsr_from_csrmtx
  public :: kcsr_is_symmetric
  public :: kcsr_ilu0
  public :: kcsr_pcg
  public :: kcsr_bicgstab
  public :: kcsr_gmres


  !> sparse matrix in the compressed sparse row format (rows sorted by column index) with its preconditioner;
  !! ia, ja and a point either to the arrays of a csrmatrix::csrmtx (no copy) or to own_ia, own_ja, own_a
  !! (a copy of another matrix type), a variable of this type must have the target attribute
  type, public :: kcsr
    !> matrix dimension
    integer(kind=ikind) :: n = 0
    !> ia(i) = position of the first entry of row i in ja and a, ia(n+1) = number of entries + 1
    integer(kind=ikind), dimension(:), pointer, contiguous :: ia => null()
    !> column indices
    integer(kind=ikind), dimension(:), pointer, contiguous :: ja => null()
    !> matrix values
    real(kind=rkind), dimension(:), pointer, contiguous :: a => null()
    !> storage of ia for a copied matrix
    integer(kind=ikind), dimension(:), allocatable :: own_ia
    !> storage of ja for a copied matrix
    integer(kind=ikind), dimension(:), allocatable :: own_ja
    !> storage of a for a copied matrix
    real(kind=rkind), dimension(:), allocatable :: own_a
    !> position of the diagonal entry of each row in ja and a
    integer(kind=ikind), dimension(:), allocatable :: dg
    !> incomplete LU factors on the pattern of a (unit lower triangle not stored)
    real(kind=rkind), dimension(:), allocatable :: lu
    !> inverse of the diagonal (Jacobi preconditioner)
    real(kind=rkind), dimension(:), allocatable :: dinv
  end type kcsr


  contains


    !> uses the arrays of the CSR matrix A directly (A is compressed first, no copy), locates the diagonal
    subroutine kcsr_from_csrmtx(A, c, ierr)
      use csrmatrix

      !> source matrix, the actual argument must have the target attribute
      class(csrmtx), intent(in out), target :: A
      !> CSR structure pointing to the arrays of A
      type(kcsr), intent(in out), target :: c
      !> 0 = ok, 1 = a diagonal entry is missing or zero
      integer(kind=ikind), intent(out) :: ierr


      call A%csr_pointers(c%ia, c%ja, c%a)

      c%n = A%getn()

      call kcsr_diagonal(c, ierr)

    end subroutine kcsr_from_csrmtx


    !> copies a DRUtES sparse matrix of another type into own CSR storage of c, one pass over the rows
    subroutine kcsr_from_smtx(A, c, ierr)
      use mtx

      !> source matrix
      class(matrix), intent(in) :: A
      !> CSR copy
      type(kcsr), intent(in out), target :: c
      !> 0 = ok, 1 = a diagonal entry is missing or zero
      integer(kind=ikind), intent(out) :: ierr

      real(kind=rkind), dimension(:), allocatable, save :: v
      integer(kind=ikind), dimension(:), allocatable, save :: jj
      real(kind=rkind), dimension(:), allocatable :: atmp
      integer(kind=ikind), dimension(:), allocatable :: jatmp
      integer(kind=ikind) :: i, n, nel, k, p, q, jt, nnz
      real(kind=rkind) :: vt


      n = A%getn()

      if (allocated(c%own_ia)) then

        if (size(c%own_ia) /= n+1) deallocate(c%own_ia)

      end if

      if (.not. allocated(c%own_ia)) allocate(c%own_ia(n+1))

      ! first guess of the storage, it grows below if needed
      nnz = max(A%nonzero(), n)

      if (.not. allocated(c%own_ja)) then

        allocate(c%own_ja(nnz))

        allocate(c%own_a(nnz))

      else if (size(c%own_ja) < nnz) then

        deallocate(c%own_ja)

        deallocate(c%own_a)

        allocate(c%own_ja(nnz))

        allocate(c%own_a(nnz))

      end if

      c%own_ia(1) = 1

      do i=1, n

        call A%getrow(i=i, v=v, jj=jj, nelem=nel)

        p = c%own_ia(i)

        if (p + nel - 1 > size(c%own_ja)) then

          allocate(jatmp(2*size(c%own_ja) + nel))

          allocate(atmp(2*size(c%own_ja) + nel))

          jatmp(1:p-1) = c%own_ja(1:p-1)

          atmp(1:p-1) = c%own_a(1:p-1)

          call move_alloc(jatmp, c%own_ja)

          call move_alloc(atmp, c%own_a)

        end if

        c%own_ja(p:p+nel-1) = jj(1:nel)

        c%own_a(p:p+nel-1) = v(1:nel)

        c%own_ia(i+1) = p + nel

        ! insertion sort of the (short) row by column index
        do k=p+1, p+nel-1

          jt = c%own_ja(k)

          vt = c%own_a(k)

          q = k - 1

          do while (q >= p)

            if (c%own_ja(q) <= jt) EXIT

            c%own_ja(q+1) = c%own_ja(q)

            c%own_a(q+1) = c%own_a(q)

            q = q - 1

          end do

          c%own_ja(q+1) = jt

          c%own_a(q+1) = vt

        end do

      end do

      c%ia => c%own_ia

      c%ja => c%own_ja(1:c%own_ia(n+1)-1)

      c%a => c%own_a(1:c%own_ia(n+1)-1)

      c%n = n

      call kcsr_diagonal(c, ierr)

    end subroutine kcsr_from_smtx


    !> locates the diagonal entries (c%dg) and computes the Jacobi preconditioner (c%dinv)
    subroutine kcsr_diagonal(c, ierr)

      !> CSR matrix
      type(kcsr), intent(in out) :: c
      !> 0 = ok, 1 = a diagonal entry is missing or zero
      integer(kind=ikind), intent(out) :: ierr

      integer(kind=ikind) :: i, k


      ierr = 0

      if (allocated(c%dg)) then

        if (size(c%dg) /= c%n) then

          deallocate(c%dg)

          deallocate(c%dinv)

        end if

      end if

      if (.not. allocated(c%dg)) then

        allocate(c%dg(c%n))

        allocate(c%dinv(c%n))

      end if

      do i=1, c%n

        c%dg(i) = 0

        do k=c%ia(i), c%ia(i+1)-1

          if (c%ja(k) == i) then

            c%dg(i) = k

            EXIT

          end if

        end do

        if (c%dg(i) == 0) then

          ierr = 1

          RETURN

        end if

        if (c%a(c%dg(i)) == 0) then

          ierr = 1

          RETURN

        end if

        c%dinv(i) = 1.0_rkind/c%a(c%dg(i))

      end do

    end subroutine kcsr_diagonal


    !> returns .true. if |a_ij - a_ji| <= tol*max(|a_ij|, |a_ji|) for all entries
    function kcsr_is_symmetric(c, tol) result(sym)

      !> CSR matrix
      type(kcsr), intent(in) :: c
      !> relative tolerance
      real(kind=rkind), intent(in) :: tol
      !> result
      logical :: sym

      integer(kind=ikind) :: i, k, j, lo, hi, mid
      real(kind=rkind) :: aji


      sym = .true.

      do i=1, c%n
        do k=c%ia(i), c%ia(i+1)-1

          j = c%ja(k)

          if (j <= i) CYCLE

          ! binary search of a_ji in row j
          lo = c%ia(j)
          hi = c%ia(j+1) - 1
          aji = 0

          do while (lo <= hi)

            mid = (lo + hi)/2

            if (c%ja(mid) == i) then
              aji = c%a(mid)
              EXIT
            else if (c%ja(mid) < i) then
              lo = mid + 1
            else
              hi = mid - 1
            end if

          end do

          if (abs(c%a(k) - aji) > tol*max(abs(c%a(k)), abs(aji))) then
            sym = .false.
            RETURN
          end if

        end do
      end do


    end function kcsr_is_symmetric


    !> ILU(0) on the pattern of A (Saad, Iterative methods for sparse linear systems, Alg. 10.4),
    !! the factors are stored in c%lu, L has a unit diagonal
    subroutine kcsr_ilu0(c, ierr)

      !> CSR matrix, on output with the factors in c%lu
      type(kcsr), intent(in out) :: c
      !> 0 = ok, 1 = zero pivot
      integer(kind=ikind), intent(out) :: ierr

      integer(kind=ikind), dimension(:), allocatable, save :: iw
      integer(kind=ikind) :: i, k, kk, j, jw
      real(kind=rkind) :: lik


      ierr = 0

      if (allocated(c%lu)) then
        if (size(c%lu) /= size(c%a)) deallocate(c%lu)
      end if

      if (.not. allocated(c%lu)) allocate(c%lu(size(c%a)))

      if (allocated(iw)) then
        if (size(iw) < c%n) deallocate(iw)
      end if

      if (.not. allocated(iw)) then
        allocate(iw(c%n))
        iw = 0
      end if

      c%lu = c%a

      do i=1, c%n

        ! iw(j) = position of entry (i,j) in row i, 0 if not in the pattern
        do k=c%ia(i), c%ia(i+1)-1
          iw(c%ja(k)) = k
        end do

        do k=c%ia(i), c%dg(i)-1

          j = c%ja(k)
          lik = c%lu(k)/c%lu(c%dg(j))
          c%lu(k) = lik

          do kk=c%dg(j)+1, c%ia(j+1)-1

            jw = iw(c%ja(kk))

            if (jw /= 0) c%lu(jw) = c%lu(jw) - lik*c%lu(kk)

          end do

        end do

        do k=c%ia(i), c%ia(i+1)-1
          iw(c%ja(k)) = 0
        end do

        if (c%lu(c%dg(i)) == 0) then
          ierr = 1
          RETURN
        end if

      end do


    end subroutine kcsr_ilu0


    !> y = A x
    subroutine matvec(c, x, y)

      !> CSR matrix
      type(kcsr), intent(in) :: c
      !> input vector
      real(kind=rkind), dimension(:), intent(in) :: x
      !> output vector
      real(kind=rkind), dimension(:), intent(out) :: y

      integer(kind=ikind) :: i, k
      real(kind=rkind) :: s


      do i=1, c%n

        s = 0

        do k=c%ia(i), c%ia(i+1)-1
          s = s + c%a(k)*x(c%ja(k))
        end do

        y(i) = s

      end do


    end subroutine matvec


    !> z = M^{-1} r
    subroutine prec(c, ptype, r, z)

      !> CSR matrix (with c%lu for ILU(0))
      type(kcsr), intent(in) :: c
      !> preconditioner: 1 = Jacobi, 2 = ILU(0), otherwise none
      integer(kind=ikind), intent(in) :: ptype
      !> input vector
      real(kind=rkind), dimension(:), intent(in) :: r
      !> output vector
      real(kind=rkind), dimension(:), intent(out) :: z

      integer(kind=ikind) :: i, k
      real(kind=rkind) :: s


      select case (ptype)

        case (1)

          z = c%dinv*r

        case (2)

          ! forward substitution with the unit lower triangle
          do i=1, c%n

            s = r(i)

            do k=c%ia(i), c%dg(i)-1
              s = s - c%lu(k)*z(c%ja(k))
            end do

            z(i) = s

          end do

          ! backward substitution with the upper triangle
          do i=c%n, 1, -1

            s = z(i)

            do k=c%dg(i)+1, c%ia(i+1)-1
              s = s - c%lu(k)*z(c%ja(k))
            end do

            z(i) = s/c%lu(c%dg(i))

          end do

        case default

          z = r

      end select


    end subroutine prec


    !> preconditioned conjugate gradients; A and M symmetric and definite with the same sign
    !! (it works for a negative definite A too)
    subroutine kcsr_pcg(c, ptype, b, x, rtol, maxit, its, relres, ierr)

      !> CSR matrix
      type(kcsr), intent(in) :: c
      !> preconditioner: 1 = Jacobi, 2 = ILU(0)
      integer(kind=ikind), intent(in) :: ptype
      !> right-hand side
      real(kind=rkind), dimension(:), intent(in) :: b
      !> initial guess on input, solution on output
      real(kind=rkind), dimension(:), intent(in out) :: x
      !> required true relative residual
      real(kind=rkind), intent(in) :: rtol
      !> maximal number of iterations
      integer(kind=ikind), intent(in) :: maxit
      !> number of iterations done
      integer(kind=ikind), intent(out) :: its
      !> true relative residual reached
      real(kind=rkind), intent(out) :: relres
      !> 0 = ok, 1 = maxit reached, 2 = breakdown (indefinite matrix or preconditioner)
      integer(kind=ikind), intent(out) :: ierr

      real(kind=rkind), dimension(:), allocatable :: r, z, p, q
      real(kind=rkind) :: bnorm, rz, rzold, pq, alpha, beta, tol
      integer(kind=ikind) :: rechk


      allocate(r(c%n), z(c%n), p(c%n), q(c%n))

      ierr = 0
      its = 0

      bnorm = norm2(b)

      if (bnorm == 0) then
        x = 0
        relres = 0
        RETURN
      end if

      tol = rtol*bnorm

      call matvec(c, x, q)
      r = b - q
      relres = norm2(r)/bnorm

      if (relres <= rtol) RETURN

      call prec(c, ptype, r, z)
      p = z
      rz = dot_product(r, z)

      ! at most 3 restarts from the true residual, if the recursive residual drifted away
      do rechk=1, 3

        do while (its < maxit)

          its = its + 1

          call matvec(c, p, q)

          pq = dot_product(p, q)

          if (pq == 0 .or. rz == 0 .or. sign(1.0_rkind, pq) /= sign(1.0_rkind, rz)) then
            ierr = 2
            EXIT
          end if

          alpha = rz/pq
          x = x + alpha*p
          r = r - alpha*q

          if (norm2(r) <= tol) EXIT

          call prec(c, ptype, r, z)

          rzold = rz
          rz = dot_product(r, z)
          beta = rz/rzold
          p = z + beta*p

        end do

        ! true residual
        call matvec(c, x, q)
        r = b - q
        relres = norm2(r)/bnorm

        if (relres <= rtol .or. its >= maxit .or. ierr /= 0) EXIT

        call prec(c, ptype, r, z)
        p = z
        rz = dot_product(r, z)

      end do

      if (ierr == 0 .and. relres > rtol) ierr = 1


    end subroutine kcsr_pcg


    !> right-preconditioned BiCGstab (van der Vorst 1992)
    subroutine kcsr_bicgstab(c, ptype, b, x, rtol, maxit, its, relres, ierr)

      !> CSR matrix
      type(kcsr), intent(in) :: c
      !> preconditioner: 1 = Jacobi, 2 = ILU(0)
      integer(kind=ikind), intent(in) :: ptype
      !> right-hand side
      real(kind=rkind), dimension(:), intent(in) :: b
      !> initial guess on input, solution on output
      real(kind=rkind), dimension(:), intent(in out) :: x
      !> required true relative residual
      real(kind=rkind), intent(in) :: rtol
      !> maximal number of iterations
      integer(kind=ikind), intent(in) :: maxit
      !> number of iterations done
      integer(kind=ikind), intent(out) :: its
      !> true relative residual reached
      real(kind=rkind), intent(out) :: relres
      !> 0 = ok, 1 = maxit reached, 2 = breakdown
      integer(kind=ikind), intent(out) :: ierr

      real(kind=rkind), dimension(:), allocatable :: r, rh, p, v, s, t, ph, sh
      real(kind=rkind) :: bnorm, rho, rhoold, alpha, omega, beta, tol, tt
      integer(kind=ikind) :: rechk


      allocate(r(c%n), rh(c%n), p(c%n), v(c%n), s(c%n), t(c%n), ph(c%n), sh(c%n))

      ierr = 0
      its = 0

      bnorm = norm2(b)

      if (bnorm == 0) then
        x = 0
        relres = 0
        RETURN
      end if

      tol = rtol*bnorm

      ! at most 3 restarts from the true residual
      do rechk=1, 3

        call matvec(c, x, t)
        r = b - t
        relres = norm2(r)/bnorm

        if (relres <= rtol .or. its >= maxit) EXIT

        rh = r
        rho = 1
        alpha = 1
        omega = 1
        v = 0
        p = 0

        do while (its < maxit)

          its = its + 1

          rhoold = rho
          rho = dot_product(rh, r)

          if (rho == 0) then
            ierr = 2
            EXIT
          end if

          beta = (rho/rhoold)*(alpha/omega)
          p = r + beta*(p - omega*v)

          call prec(c, ptype, p, ph)
          call matvec(c, ph, v)

          alpha = rho/dot_product(rh, v)
          s = r - alpha*v

          if (norm2(s) <= tol) then
            x = x + alpha*ph
            EXIT
          end if

          call prec(c, ptype, s, sh)
          call matvec(c, sh, t)

          tt = dot_product(t, t)

          if (tt == 0) then
            ierr = 2
            EXIT
          end if

          omega = dot_product(t, s)/tt
          x = x + alpha*ph + omega*sh
          r = s - omega*t

          if (norm2(r) <= tol) EXIT

          if (omega == 0) then
            ierr = 2
            EXIT
          end if

        end do

        if (ierr /= 0) EXIT

      end do

      ! true residual
      call matvec(c, x, t)
      r = b - t
      relres = norm2(r)/bnorm

      if (ierr == 0 .and. relres > rtol) ierr = 1


    end subroutine kcsr_bicgstab


    !> right-preconditioned restarted GMRES(m) (Saad, Alg. 9.5) with Givens rotations;
    !! the residual it minimises is the true one, it is recomputed at every restart
    subroutine kcsr_gmres(c, ptype, b, x, rtol, maxit, m, its, relres, ierr)

      !> CSR matrix
      type(kcsr), intent(in) :: c
      !> preconditioner: 1 = Jacobi, 2 = ILU(0)
      integer(kind=ikind), intent(in) :: ptype
      !> right-hand side
      real(kind=rkind), dimension(:), intent(in) :: b
      !> initial guess on input, solution on output
      real(kind=rkind), dimension(:), intent(in out) :: x
      !> required true relative residual
      real(kind=rkind), intent(in) :: rtol
      !> maximal number of iterations (all restarts together)
      integer(kind=ikind), intent(in) :: maxit
      !> restart length
      integer(kind=ikind), intent(in) :: m
      !> number of iterations done
      integer(kind=ikind), intent(out) :: its
      !> true relative residual reached
      real(kind=rkind), intent(out) :: relres
      !> 0 = ok, 1 = maxit reached, 2 = breakdown
      integer(kind=ikind), intent(out) :: ierr

      !> Krylov basis
      real(kind=rkind), dimension(:,:), allocatable :: v
      !> Hessenberg matrix, upper triangular after the rotations
      real(kind=rkind), dimension(:,:), allocatable :: hh
      real(kind=rkind), dimension(:), allocatable :: w, z, g, cs, sn, y
      real(kind=rkind) :: bnorm, beta, tol, tmp, hnorm
      integer(kind=ikind) :: i, j, k


      allocate(v(c%n, m+1), hh(m+1, m), w(c%n), z(c%n), g(m+1), cs(m), sn(m), y(m))

      ierr = 0
      its = 0

      bnorm = norm2(b)

      if (bnorm == 0) then
        x = 0
        relres = 0
        RETURN
      end if

      tol = rtol*bnorm

      ! restart cycles
      do

        call matvec(c, x, w)
        w = b - w
        beta = norm2(w)
        relres = beta/bnorm

        if (beta <= tol .or. its >= maxit) EXIT

        v(:,1) = w/beta
        g = 0
        g(1) = beta
        k = 0

        do j=1, m

          its = its + 1
          k = j

          call prec(c, ptype, v(:,j), z)
          call matvec(c, z, w)

          ! modified Gram-Schmidt
          do i=1, j
            hh(i,j) = dot_product(w, v(:,i))
            w = w - hh(i,j)*v(:,i)
          end do

          hnorm = norm2(w)
          hh(j+1,j) = hnorm

          ! previous rotations applied to the new column
          do i=1, j-1
            tmp = cs(i)*hh(i,j) + sn(i)*hh(i+1,j)
            hh(i+1,j) = -sn(i)*hh(i,j) + cs(i)*hh(i+1,j)
            hh(i,j) = tmp
          end do

          tmp = hypot(hh(j,j), hh(j+1,j))

          if (tmp == 0) then
            ierr = 2
            k = j - 1
            EXIT
          end if

          ! new rotation
          cs(j) = hh(j,j)/tmp
          sn(j) = hh(j+1,j)/tmp
          hh(j,j) = tmp
          hh(j+1,j) = 0
          g(j+1) = -sn(j)*g(j)
          g(j) = cs(j)*g(j)

          if (abs(g(j+1)) <= tol .or. its >= maxit) EXIT

          ! lucky breakdown: the solution is in the Krylov space
          if (hnorm == 0) EXIT

          v(:,j+1) = w/hnorm

        end do

        ! y = H^{-1} g, x = x + M^{-1} V y
        do i=k, 1, -1
          y(i) = (g(i) - dot_product(hh(i,i+1:k), y(i+1:k)))/hh(i,i)
        end do

        if (k > 0) then
          w = matmul(v(:,1:k), y(1:k))
          call prec(c, ptype, w, z)
          x = x + z
        end if

        if (ierr /= 0) EXIT

      end do

      ! true residual
      call matvec(c, x, w)
      w = b - w
      relres = norm2(w)/bnorm

      if (ierr == 0 .and. relres > rtol) ierr = 1

      if (ierr == 2 .and. relres <= rtol) ierr = 0


    end subroutine kcsr_gmres


end module krylov_precond

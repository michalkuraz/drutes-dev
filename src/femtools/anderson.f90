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

!> \file anderson.f90
!! \brief Anderson acceleration of the Picard method
!<

!> Anderson acceleration (Anderson mixing) of a fixed point iteration x = G(x), here the Picard method:
!! G(x^k) is the solution of the linear system assembled with the iterate x^k, f_k = G(x^k) - x^k.
!! The new iterate is a combination of the last m + 1 Picard results,
!!   gamma = argmin || W (f_k - dF gamma) ||_2,   x^{k+1} = G(x^k) - dG gamma,
!! dF, dG the differences of the consecutive residuals f and results G, W the weights (1/tolerance of the
!! equation, the same scaling as the convergence criterion). Walker, H. F., Ni, P. (2011): Anderson acceleration
!! for fixed-point iterations, SIAM J. Numer. Anal. 49, 1715-1735; for the Richards equation Lott, P. A.,
!! Walker, H. F., Woodward, C. S., Yang, U. M. (2012): An accelerated Picard method for nonlinear systems related
!! to variably saturated flow, Adv. Water Resour. 38, 92-101.
!! The least squares problem is solved by the modified Gram-Schmidt QR factorization of W dF, the oldest
!! differences are dropped while the factorization is ill conditioned.
module anderson

  use typy
  use globals

  implicit none

  private

  !> start a new sequence (a new time step, a new stage of a staged solution)
  public :: aa_reset
  !> replace the Picard result by the Anderson combination
  public :: aa_mix

  !> differences of the scaled residuals W f (columns, the newest last)
  real(kind=rkind), dimension(:,:), allocatable, save, private :: df
  !> differences of the Picard results G
  real(kind=rkind), dimension(:,:), allocatable, save, private :: dg
  !> scaled residual and Picard result of the previous iteration
  real(kind=rkind), dimension(:), allocatable, save, private :: fold, gold
  !> number of differences stored
  integer(kind=ikind), save, private :: nstored = 0
  !> the previous iteration is stored
  logical, save, private :: has_old = .false.

  !> largest accepted norm of the mixing coefficients, a larger one means a nearly singular least squares
  !! problem: the history is cleared and the Picard result is used
  real(kind=rkind), parameter, private :: gamma_max = 1e4_rkind

  !> relative size of the diagonal of R below which the oldest difference is dropped
  real(kind=rkind), parameter, private :: rcond_min = 1e-10_rkind

  contains


    !> start a new sequence of iterations
    subroutine aa_reset()


      nstored = 0

      has_old = .false.


    end subroutine aa_reset


    !> Anderson combination of the Picard iterations
    subroutine aa_mix(x, g, w, n)

      !> number of the degrees of freedom
      integer(kind=ikind), intent(in) :: n
      !> on input the current iterate x^k, on output the new iterate x^{k+1}
      real(kind=rkind), dimension(:), intent(inout) :: x
      !> Picard result G(x^k)
      real(kind=rkind), dimension(:), intent(in) :: g
      !> weights of the residual, 1/tolerance of the equation of the degree of freedom
      real(kind=rkind), dimension(:), intent(in) :: w

      real(kind=rkind), dimension(:), allocatable :: f, rhs, gam
      real(kind=rkind), dimension(:,:), allocatable :: q, r
      integer(kind=ikind) :: i, j, mk
      logical :: ok


      if (aa_depth < 1) then

        x(1:n) = g(1:n)

        RETURN

      end if

      call aa_alloc(n)

      allocate(f(n))

      f = w(1:n) * (g(1:n) - x(1:n))

      if (has_old) then

        if (nstored == aa_depth) then

          ! drop the oldest difference
          do j=1, nstored - 1

            df(:,j) = df(:,j+1)

            dg(:,j) = dg(:,j+1)

          end do

          nstored = nstored - 1

        end if

        nstored = nstored + 1

        df(:,nstored) = f - fold

        dg(:,nstored) = g(1:n) - gold

      end if

      fold = f

      gold = g(1:n)

      has_old = .true.

      if (nstored == 0) then

        x(1:n) = g(1:n)

        RETURN

      end if

      allocate(q(n, nstored))

      allocate(r(nstored, nstored))

      allocate(rhs(nstored))

      allocate(gam(nstored))

      ! QR of dF, the oldest columns are dropped until R is well conditioned
      do

        mk = nstored

        call mgs_qr(df(:,1:mk), q(:,1:mk), r(1:mk,1:mk), ok)

        if (ok .or. mk == 1) EXIT

        do j=1, nstored - 1

          df(:,j) = df(:,j+1)

          dg(:,j) = dg(:,j+1)

        end do

        nstored = nstored - 1

      end do

      if (.not. ok) then

        call aa_reset()

        x(1:n) = g(1:n)

        RETURN

      end if

      ! R gamma = Q^T f
      do i=1, mk

        rhs(i) = dot_product(q(:,i), f)

      end do

      do i=mk, 1, -1

        gam(i) = rhs(i)

        do j=i+1, mk

          gam(i) = gam(i) - r(i,j)*gam(j)

        end do

        gam(i) = gam(i)/r(i,i)

      end do

      if (any(gam(1:mk) /= gam(1:mk)) .or. maxval(abs(gam(1:mk))) > gamma_max) then

        call aa_reset()

        x(1:n) = g(1:n)

        RETURN

      end if

      x(1:n) = g(1:n)

      do j=1, mk

        x(1:n) = x(1:n) - gam(j)*dg(:,j)

      end do


    end subroutine aa_mix


    !> allocates the history for n degrees of freedom
    subroutine aa_alloc(n)

      !> number of the degrees of freedom
      integer(kind=ikind), intent(in) :: n


      if (allocated(df)) then

        if (ubound(df,1) == n .and. ubound(df,2) == aa_depth) RETURN

        deallocate(df)

        deallocate(dg)

        deallocate(fold)

        deallocate(gold)

        call aa_reset()

      end if

      allocate(df(n, aa_depth))

      allocate(dg(n, aa_depth))

      allocate(fold(n))

      allocate(gold(n))


    end subroutine aa_alloc


    !> modified Gram-Schmidt QR factorization a = q r
    subroutine mgs_qr(a, q, r, ok)

      !> matrix n x m
      real(kind=rkind), dimension(:,:), intent(in) :: a
      !> orthonormal columns
      real(kind=rkind), dimension(:,:), intent(out) :: q
      !> upper triangular m x m
      real(kind=rkind), dimension(:,:), intent(out) :: r
      !> .false. if a diagonal entry of r is negligible (the columns are nearly dependent)
      logical, intent(out) :: ok

      integer(kind=ikind) :: i, j
      real(kind=rkind) :: anorm


      ok = .true.

      r = 0

      q = a

      anorm = 0

      do j=1, ubound(a,2)

        anorm = max(anorm, sqrt(dot_product(a(:,j), a(:,j))))

      end do

      do j=1, ubound(a,2)

        do i=1, j-1

          r(i,j) = dot_product(q(:,i), q(:,j))

          q(:,j) = q(:,j) - r(i,j)*q(:,i)

        end do

        r(j,j) = sqrt(dot_product(q(:,j), q(:,j)))

        if (r(j,j) <= rcond_min*anorm .or. r(j,j) <= tiny(1.0_rkind)) then

          ok = .false.

          RETURN

        end if

        q(:,j) = q(:,j)/r(j,j)

      end do


    end subroutine mgs_qr


end module anderson

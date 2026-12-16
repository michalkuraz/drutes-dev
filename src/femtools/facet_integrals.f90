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

!> \file facet_integrals.f90
!! \brief Gauss quadrature on element facets (1D: point, 2D: edge, 3D: triangle) and the
!! boundary integrals of P1 basis functions over a facet:
!! facet_mass_matrix:  M_ij = int_F a(x) phi_i phi_j dS   (Robin / convective outflow type terms),
!! facet_load_vector:  b_i  = int_F g(x) phi_i dS          (flux type terms).
!! The coefficient values are supplied at the Gauss points returned by facet_gauss_points.
!! The facet is the facet opposite local vertex k of element el, its measure is taken from
!! the global facet table (geom_tools::init_facets).
!<
module facet_integrals

  use typy
  implicit none
  private
  public :: facet_gauss, facet_gauss_points, facet_mass_matrix, facet_load_vector

contains

  !> Gauss points on the reference facet as barycentric coordinates of the D facet nodes
  !! (in the order of geom_tools::facet_local), lambda(g, 1:D), and weights normalized to 1;
  !! D=1: 1 point; D=2: Gauss-Legendre with npt = 1, 2, 3 (exact for degree 2*npt-1);
  !! D=3: npt = 1 (degree 1) or 3 (degree 2)
  subroutine facet_gauss(D, npt, lambda, weight)
    integer(kind=ikind), intent(in) :: D, npt
    real(kind=rkind), dimension(:, :), intent(out) :: lambda
    real(kind=rkind), dimension(:), intent(out) :: weight
    real(kind=rkind) :: s
    integer(kind=ikind) :: g

    lambda = 0
    weight = 0

    select case(D)
      case(1)
        if (npt /= 1) error stop 'facet_gauss: a 1D facet (point) has a single quadrature point'
        lambda(1, 1) = 1
        weight(1) = 1
      case(2)
        select case(npt)
          case(1)
            lambda(1, :) = 0.5_rkind
            weight(1) = 1
          case(2)
            do g=1, 2
              s = (1 + (2*g - 3)/sqrt(3.0_rkind))/2
              lambda(g, 1) = 1 - s
              lambda(g, 2) = s
              weight(g) = 0.5_rkind
            end do
          case(3)
            do g=1, 3
              s = 0.5_rkind + (g - 2)*sqrt(15.0_rkind)/10
              lambda(g, 1) = 1 - s
              lambda(g, 2) = s
            end do
            weight = [5.0_rkind, 8.0_rkind, 5.0_rkind]/18
          case default
            error stop 'facet_gauss: edge quadrature with 1, 2 or 3 points only'
        end select
      case(3)
        select case(npt)
          case(1)
            lambda(1, :) = 1.0_rkind/3
            weight(1) = 1
          case(3)
            do g=1, 3
              lambda(g, :) = 1.0_rkind/6
              lambda(g, g) = 2.0_rkind/3
            end do
            weight = 1.0_rkind/3
          case default
            error stop 'facet_gauss: triangle quadrature with 1 or 3 points only'
        end select
    end select

  end subroutine facet_gauss


  !> coordinates of the npt Gauss points on the facet opposite local vertex k of element el, pts(npt, 1:D)
  subroutine facet_gauss_points(el, k, npt, pts)
    use globals, only: drutes_config, nodes, elements, facets
    use geom_tools, only: facet_local
    integer(kind=ikind), intent(in) :: el, k, npt
    real(kind=rkind), dimension(:, :), intent(out) :: pts
    real(kind=rkind), dimension(npt, 3) :: lambda
    real(kind=rkind), dimension(npt) :: weight
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: D, g, j

    D = drutes_config%dimen
    call facet_gauss(D, npt, lambda(:, 1:D), weight)
    fl = facet_local(k, D)
    pts = 0
    do g=1, npt
      do j=1, D
        pts(g, 1:D) = pts(g, 1:D) + lambda(g, j)*nodes%data(elements%data(el, fl(j)), 1:D)
      end do
    end do

  end subroutine facet_gauss_points


  !> M_ij = int_F coef phi_i phi_j dS on the facet opposite local vertex k of element el,
  !! coef(g) given at the size(coef) Gauss points of facet_gauss_points; matrix(D+1, D+1)
  subroutine facet_mass_matrix(el, k, coef, matrix)
    use globals, only: drutes_config, nodes, elements, facets
    use geom_tools, only: facet_local
    integer(kind=ikind), intent(in) :: el, k
    real(kind=rkind), dimension(:), intent(in) :: coef
    real(kind=rkind), dimension(:, :), intent(out) :: matrix
    real(kind=rkind), dimension(size(coef), 3) :: lambda
    real(kind=rkind), dimension(size(coef)) :: weight
    real(kind=rkind), dimension(4) :: basis
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: D, g, i, j, npt
    real(kind=rkind) :: m

    D = drutes_config%dimen
    npt = size(coef)
    call facet_gauss(D, npt, lambda(:, 1:D), weight)
    fl = facet_local(k, D)
    m = facets%measure(elements%facet(el, k))
    matrix = 0
    do g=1, npt
      basis = 0
      basis(fl(1:D)) = lambda(g, 1:D)
      do j=1, D+1
        do i=1, D+1
          matrix(i, j) = matrix(i, j) + weight(g)*m*coef(g)*basis(i)*basis(j)
        end do
      end do
    end do

  end subroutine facet_mass_matrix


  !> b_i = int_F coef phi_i dS on the facet opposite local vertex k of element el,
  !! coef(g) given at the size(coef) Gauss points of facet_gauss_points; vector(D+1)
  subroutine facet_load_vector(el, k, coef, vector)
    use globals, only: drutes_config, nodes, elements, facets
    use geom_tools, only: facet_local
    integer(kind=ikind), intent(in) :: el, k
    real(kind=rkind), dimension(:), intent(in) :: coef
    real(kind=rkind), dimension(:), intent(out) :: vector
    real(kind=rkind), dimension(size(coef), 3) :: lambda
    real(kind=rkind), dimension(size(coef)) :: weight
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: D, g, npt
    real(kind=rkind) :: m

    D = drutes_config%dimen
    npt = size(coef)
    call facet_gauss(D, npt, lambda(:, 1:D), weight)
    fl = facet_local(k, D)
    m = facets%measure(elements%facet(el, k))
    vector = 0
    do g=1, npt
      vector(fl(1:D)) = vector(fl(1:D)) + weight(g)*m*coef(g)*lambda(g, 1:D)
    end do

  end subroutine facet_load_vector

end module facet_integrals

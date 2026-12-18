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

!> \file geom_tools.f90
!! \brief Geometrical tools mainly for 2D.
!<




module geom_tools

  public :: init_transform
  public :: inside
  public :: inside_shoot
  public :: inside3D
  public :: freedrainage_flux
  public :: facet_local, facet_measure, facet_normal
  public :: init_facets, facet_outward_normal, inside_quad
  public :: triarea
  public :: tetravol
  public :: dist
  public :: angle
  public :: inline
  public :: solve_bisect
  public :: aboveline
  public :: najdi_bod
  public :: max_height
  public :: interpolate
  public :: get_nz
  public :: find_neighbours
  public :: getcoor
  private :: shoot
  public :: map1d2d,map1d2dJ !later modified by J due to laziness
  public :: getnormal
  public :: get_layer
  public :: isboundary
  public :: get_normals3D
  public :: project_inside
  public :: point_segment_distance
  public :: unit_vector

  
  contains
  
  function isboundary(quadpnt) result(answer)

    use typy
    use global_objs
    use globals
    
    type(integpnt_str), intent(in) :: quadpnt
    logical :: answer
    
    select case(quadpnt%type_pnt)

      case(obpt)

        if (observation_array(quadpnt%order)%boundary) then

          answer = .true.

        else

          answer = .false.

        end if

      case(ndpt)

        if (nodes%boundary(quadpnt%order)) then

          answer = .true.

        else

          answer = .false.

        end if

      case default

        answer = .false.

    end select
    
    answer = .false.
    
  end function isboundary 
  
  function get_layer(quadpnt) result(layer)

    use typy
    use globals
    use global_objs
    
    type(integpnt_str), intent(in) :: quadpnt
    integer(kind=ikind) :: layer
    integer(kind=ikind) :: el
    
    select case(quadpnt%type_pnt)

      case(ndpt)

        el = nodes%element(quadpnt%order)%data(1)
        layer=elements%material(el)

      case(obpt, gqnd,xypt, numb)

        el = quadpnt%element

        if (.not. (el >= 1 .and. el<=elements%kolik)) then

          print *, "error in quadpnt data", el, quadpnt%type_pnt
          print *, "called from geom_tools::get_layer"
          print *, "contact Michal -> michalkuraz@gmail.com"
          ERROR STOP

        end if

        layer = elements%material(el)

      case default

          print *, "err or in quadpnt data"
          print *, "called from geom_tools::get_layer"
          print *, "contact Michal -> michalkuraz@gmail.com"
          ERROR STOP

    end select
  
  end function get_layer
  
  
  !> coordinates of an integration point; Gauss points use the affine map of the reference simplex,
  !! x = sum_i phi_i(gauss point) P_i, the same for any dimension
  subroutine getcoor(quadpnt, array)

    use typy
    use pde_objs
    use globals
    use debug_tools
    
    type(integpnt_str), intent(in) :: quadpnt
    real(kind=rkind), dimension(:), intent(out) :: array
    integer(kind=ikind) :: el, i, D
     
    D = drutes_config%dimen
    
    select case(quadpnt%type_pnt)

      case(gqnd)

        el = quadpnt%element
        array(1:D) = 0
        do i=1, D+1
          array(1:D) = array(1:D) + base_fnc(i, quadpnt%order)*nodes%data(elements%data(el,i),1:D)
        end do

      case(obpt)

        array = observation_array(quadpnt%order)%xyz

      case(xypt)

        array = quadpnt%xy

      case(ndpt)

        array = nodes%data(quadpnt%order,:)

    end select

   end subroutine getcoor

  !> returns the solution values on gaussian nodes positions

  subroutine interpolate(vals, points)

    use typy
    use globals
    use global_objs
    use globals2D
    use core_tools

    real(kind=rkind), dimension(:), intent(in) :: vals
    real(kind=rkind), dimension(:), intent(out) :: points
    integer(kind=ikind) :: i 
    real(kind=rkind) :: xder, yder

    select case(drutes_config%dimen)

      case(1)

        do i=1, ubound(gauss_points%weight,1)

          points(i) = (vals(2) - vals(1))*gauss_points%point(i,1) + vals(1) 

        end do

      case(2)

        call plane_derivative((/0.0_rkind, 0.0_rkind, vals(1)/), (/1.0_rkind, 0.0_rkind, vals(2)/), (/0.0_rkind, &
                               1.0_rkind, vals(3)/), xder, yder)

        do i=1, ubound(gauss_points%weight,1)

          points(i) = vals(1) + xder*gauss_points%point(i,1) + yder*gauss_points%point(i,2)

        end do

    end select

  end subroutine interpolate



  !> procedure to create transformation matrix 
  !! \f[  \left( \begin{array}{c}  e \\ f \end{array} \right) + \left( \begin{array}{cc}   a & b \\ c & d  \end{array}\right) \left( \begin{array}{c}  x \\ y  \end{array} \right)  = \left( \begin{array}{c}  x^T \\ y^T \end{array} \right) \f]
  !! where (e,f) is the vector of move and the matrix \f[ \left( \begin{array}{cc}   a & b \\ c & d  \end{array}\right) \f] is the matrix of rotation
  !! each line represents the element id, the first column in row represents numbers e,f,a,b the second column reprerents numbers f,c,d
  !<

   subroutine init_transform(aT,bT,cT,matrix)

    use typy
    !> nodes of triangle
    real(kind=rkind), dimension(:), intent(in) :: aT
    real(kind=rkind), dimension(:), intent(in) :: bT
    real(kind=rkind), dimension(:), intent(in) :: cT
    !> to store the transformation matrix
    real(kind=rkind), dimension(:,:), intent(out) :: matrix
    real(kind=rkind) :: a,b,c,d,e,f
    integer(kind=ikind) :: i
    
    

    !shape of the unit triangle

! [0,1]
! |\
! |  \
! |     \
! |       \
! |         \
! |           \
! |               \ 
! |----7|---8|---9|--\ 
! |     |    |    |   \
! |----4|---5|---6|---  \
! |     |    |    |       \
! |----1|---2|---3|-----   -\       
! |     |    |    |           \ 
! |     |    |    |             \
! -----------------------------------------
! [0,0]                          [1,0]

    e = aT(1)
    f = aT(2)

    a = bT(1) - e
    c = bT(2) - f

    b = cT(1) - e 
    d = cT(2) - f 
      
    matrix(1,1) = e
    matrix(1,2) = f
    matrix(2,1) = a
    matrix(2,2) = c
    matrix(3,1) = b
    matrix(3,2) = d

  end subroutine  init_transform


  !> function that provides z coordinate of inner boundary normal vector, the boundary is defined by two points: bod1, bod2

  function get_nz(el_id, order1, order2) result(zcoord)

    use typy
    use globals
    use global_objs

    integer(kind=ikind), intent(in) :: el_id, order1, order2
    real(kind=rkind), dimension(2) :: bod1, bod2
    real(kind=rkind) :: zcoord

    real(kind=rkind) :: tg
    integer(kind=ikind) :: order3


    bod1 = nodes%data(elements%data(el_id,order1),:)
    bod2 = nodes%data(elements%data(el_id,order2),:)

    if (abs(bod1(1)-bod2(1)) > 100*epsilon(tg)) then

      tg = (abs(bod2(2)-bod1(2))/abs(bod1(1)-bod2(1)))
      zcoord = 1.0_rkind/sqrt(1+tg*tg)

    else

      zcoord = 0

    end if

    select case(order1+order2)

      case(3)

        order3=3

      case(4)

        order3=2

      case(5)

        order3=1

    end select

    if (.not. aboveline(bod1, bod2, nodes%data(elements%data(el_id, order3),:))) then

      zcoord = -zcoord

    end if

  end function get_nz
  
  !> returns normal vector coordinates of an inner normal boundary vector to tetrahedron surface

  function get_normals3D(a,b,c, d) result(nvect)

    use typy
    use debug_tools
    use core_tools
    
    
    real(kind=rkind), dimension(:), intent(in) :: a,b,c, d
    real(kind=rkind), dimension(3) :: nvect
    
    real(kind=rkind), dimension(3) :: T1, T2, AD, n
    real(kind=rkind) :: dopr
    
    T1 = B - A
    T2 = C - A
    n = [ T1(2)*T2(3) - T1(3)*T2(2), T1(3)*T2(1) - T1(1)*T2(3), T1(1)*T2(2) - T1(2)*T2(1) ]
    
    AD = D - A
    
    dopr = dot_product(AD, n)
    
    if (dopr > 0) then

      n = -n

    else

      CONTINUE

    end if
    
    nvect = n / (sqrt(n(1)*n(1) + n(2)*n(2) + n(3)*n(3)))
    
  
  end function get_normals3D
  
  
  function get_normals2D(a,b,c) result(nvect)

  	use typy
  	real(kind=rkind), dimension(:), intent(in):: a,b,c
  	real(kind=rkind), dimension(2) :: nvect
    
    real(kind=rkind), dimension(2) :: n1, n2, ac
  	real(kind=rkind) :: nlength, d1, d2
    
   
    !clockwise
    n1 = [a(2) - b(2), b(1) - a(1) ]
    !counterclockwise
    n2 = -n1
    
    ac = [c(1)-a(1), c(2)-a(2)] 
    
    d1 = dot_product(ac,n1)
    d2 = dot_product(ac,n2)
    
    nlength = sqrt(n1(1)*n1(1) + n1(2)*n1(2))
    
    if (d1 < 0) then

      nvect = n1/nlength

    else

      nvect = n2/nlength

    end if
  	
  
  
  end function get_normals2D
  
  !> Inward unit normal of the boundary facet bcpts of element el_id (pointing into the domain, towards
  !! the opposite vertex bcpts%extpt) in any dimension. get_normals2D and get_normals3D return the outward
  !! normal, so it is reversed here; before, 2D and 3D returned the outward normal while 1D returned the
  !! inward one, which reversed the boundary fluxes built from it (re_neumann_bc, REevap evaporation).
  subroutine get_normals(el_id, bcpts, nvect) 

    use typy
    use pde_objs
    integer(kind=ikind), intent(in) :: el_id
    type(bcpts_str), intent(in) :: bcpts
    real(kind=rkind), dimension(:), allocatable, intent(out) :: nvect
    
    integer(kind=ikind) :: D
    
    D = drutes_config%dimen
    
    if (.not. allocated(nvect)) allocate(nvect(D))
    
    if (ubound(nvect,1) /= D) then

      print *, "runtime error, contact developer michalkuraz@gmail.com"
      print *, "exited from geom_tools::getnormals"
      ERROR STOP

    end if
    
    select case(D)

      case(1)

        if (nodes%data(elements%data(el_id, bcpts%border(1)),1) > nodes%data(elements%data(el_id, bcpts%extpt),1 ) ) then

          nvect(1) = -1

        else

          nvect(1) = 1

        end if

      case(2)

        nvect = -get_normals2D(nodes%data(elements%data(el_id,bcpts%border(1)),:), &
                										  nodes%data(elements%data(el_id,bcpts%border(2)),:), &
                										  nodes%data(elements%data(el_id,bcpts%extpt),:) )
                                      
      case(3)

        nvect = -get_normals3D(nodes%data(elements%data(el_id,bcpts%border(1)),:), &
                      nodes%data(elements%data(el_id,bcpts%border(2)),:), &
                      nodes%data(elements%data(el_id,bcpts%border(3)),:), &
                      nodes%data(elements%data(el_id,bcpts%extpt),:) )

    end select
    
    
    
  end subroutine get_normals
  
  function get_fluxsgn(el_id, bcpts, flux) result(sgn)

    use typy
    use pde_objs
    use globals
    use core_tools
    
    integer(kind=ikind), intent(in) :: el_id
    type(bcpts_str), intent(in) :: bcpts
    real(kind=rkind), dimension(:), intent(in) :: flux
    
    integer(kind=ikind) :: sgn
    
    integer(kind=ikind) :: D
    real(kind=rkind), dimension(3) :: line
    real(kind=rkind), dimension(4) :: plane
    real(kind=rkind), dimension(:,:), allocatable, save :: pts
    real(kind=rkind), dimension(:), allocatable, save :: ptsext
    real(kind=rkind) :: tinter
    
    
    D = drutes_config%dimen
    
    if (D > 1 .and. .not.(allocated(pts))) then

      allocate(pts(D,D))
      allocate(ptsext(D))

    end if
    
    select case(D)

      case(1)

        if (nodes%data(elements%data(el_id, bcpts%border(1)),1) > nodes%data(elements%data(el_id, bcpts%extpt),1 ) ) then

          if (flux(1) >= 0) then

            sgn = -1

          else

            sgn = 1

          end if

        else

         if (flux(1) < 0) then

            sgn = -1

          else

            sgn = 1

          end if

        end if
          
        
      case(2)

        if (norm2(flux) > 1e3*epsilon(1.0_rkind)) then

          pts(1,:) = nodes%data(elements%data(el_id, bcpts%border(1)),:)
          pts(2,:) = nodes%data(elements%data(el_id, bcpts%border(2)),:)
          
          ptsext = nodes%data(elements%data(el_id, bcpts%extpt),:) 
          
          call line_coeff(pts(1,:), pts(2,:), line)
          
          if ( abs(flux(1)*line(1) + flux(2)*line(2)) > 1e3*epsilon(1.0_rkind)) then

            tinter = -(line(3) + line(1)*ptsext(1) + line(2)*ptsext(2))/(flux(1)*line(1) + flux(2)*line(2))

          else

            sgn = 0
            return

          end if

          if (tinter > 0 ) then

            sgn = -1

          else

            sgn = 1

          end if

        else

          sgn = 0

        end if
          
        
      case(3)
      	
        if (norm2(flux) > 1e3*epsilon(1.0_rkind)) then
                  
          pts(1,:) = nodes%data(elements%data(el_id, bcpts%border(1)),:)
          pts(2,:) = nodes%data(elements%data(el_id, bcpts%border(2)),:)
          pts(3,:) = nodes%data(elements%data(el_id, bcpts%border(3)),:)
          
          ptsext = nodes%data(elements%data(el_id, bcpts%extpt),:) 
                    
          call plane_coeff(pts, plane) 
          
          if (abs(plane(1)*flux(1) + plane(2)*flux(2) + plane(3)*flux(3)) > 1e3*epsilon(1.0_rkind)) then

            tinter = -(plane(1)*ptsext(1) + plane(2)*ptsext(2) + plane(3)*ptsext(3) + plane(4)) / &
                        (plane(1)*flux(1) + plane(2)*flux(2) + plane(3)*flux(3))

          else

            sgn = 0
            return

          end if
    
          if (tinter > 0 ) then

            sgn = -1

          else

            sgn = 1

          end if

        else

          sgn = 0

        end if

    end select
  
  end function get_fluxsgn  
  
  subroutine line_coeff(A,B, coeffs)

    use typy
    
    real(kind=rkind), dimension(:), intent(in) :: A,B
    real(kind=rkind), dimension(:), intent(out) :: coeffs
    
    real(kind=rkind) :: k
    
    if (abs(A(1) - B(1)) > 1e3*epsilon(k)) then

      k = (B(2) - A(2))/(B(1) - A(1))

    else

      coeffs = [1.0_rkind, 0.0_rkind, A(1)]
      return

    end if
    
    coeffs(3) = A(2) - k*A(1)
    coeffs(1) = k
    coeffs(2) = -1.0_rkind
    
  end subroutine line_coeff

  !> function that provides x coordinate of inner boundary normal vector, the boundary is defined by two points: bod1, bod2

  function get_nx(el_id, order1, order2) result(xcoord)

    use typy
    use globals
    use global_objs

    integer(kind=ikind), intent(in) :: el_id, order1, order2
    real(kind=rkind), dimension(2) :: bod1, bod2
    real(kind=rkind) :: xcoord

    real(kind=rkind) :: tg, zcoord, slope
    integer(kind=ikind) :: order3


    bod1 = nodes%data(elements%data(el_id,order1),:)
    bod2 = nodes%data(elements%data(el_id,order2),:)

    if (abs(bod1(1)-bod2(1)) > epsilon(tg)) then

      tg = (abs(bod2(2)-bod1(2))/abs(bod1(1)-bod2(1)))
      zcoord = 1/sqrt(1+tg*tg)

    else

      zcoord = 0

    end if

    select case(order1+order2)

      case(3)

        order3=3

      case(4)

        order3=2

      case(5)

        order3=1

    end select
    
    xcoord = sqrt(1-zcoord*zcoord)
    
    if (abs(bod1(1)-bod2(1)) < 10*epsilon(bod1(1)) ) then

      if (nodes%data(elements%data(el_id, order3),1) < bod1(1) ) then

        xcoord = -xcoord

      end if

    else

      slope = (bod2(2) - bod1(2))/(bod2(1) - bod1(1))

      if (slope < 0) then

        if (.not. aboveline(bod1, bod2, nodes%data(elements%data(el_id, order3),:))) then

          xcoord = -xcoord

        end if

      else

        if ( aboveline(bod1, bod2, nodes%data(elements%data(el_id, order3),:))) then

          xcoord = -xcoord

        end if

      end if

    end if

  end function get_nx

  !> Deterministic containment for a 2D P1 triangle. Coordinates are translated
  !! and scaled before computing barycentric weights. Boundary points belong
  !! to both adjacent triangles; the caller determines the element tie-break.
  !! Preserve the legacy interval/polygon behavior through inside_shoot.

  function inside(domain, bod, atboundary, dimen_input) result(true)

    use typy
    use globals, only: drutes_config
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(kind=rkind), dimension(:, :), intent(in) :: domain
    real(kind=rkind), dimension(:), intent(in) :: bod
    logical, intent(out), optional :: atboundary
    integer(kind=ikind), intent(in), optional :: dimen_input
    logical :: true
    integer(kind=ikind) :: dimen_loc
    real(kind=rkind), dimension(2) :: u
    real(kind=rkind), dimension(2) :: v
    real(kind=rkind), dimension(2) :: r
    real(kind=rkind), dimension(3) :: weights
    real(kind=rkind) :: scale, coordscale, coordtol, det, deterr, tol, roundoff

    true = .false.

    if (present(atboundary)) then

      atboundary = .false.

    end if

    dimen_loc = drutes_config%dimen

    if (present(dimen_input)) then

      dimen_loc = dimen_input

    end if


    if (dimen_loc == 3 .and. size(domain, 1) == 4 .and. size(domain, 2) == 3) then

      true = inside_tet(domain, bod, atboundary)
      return

    end if

    if (dimen_loc /= 2 .or. size(domain, 1) /= 3) then

      true = inside_shoot(domain, bod, atboundary, dimen_input)
      return

    end if

    if (size(domain, 2) /= 2 .or. size(bod) < 2) then

      return

    end if

    if (.not. all(ieee_is_finite(domain)) .or. .not. all(ieee_is_finite(bod(1:2)))) then

      return

    end if


    coordscale = max(maxval(abs(domain)), maxval(abs(bod(1:2))))
    ! Account for input-coordinate/subtraction roundoff, not a fixed metre epsilon.
    coordtol = 8*epsilon(1.0_rkind)*coordscale

    if (any(bod(1:2) < minval(domain, dim=1) - coordtol) .or. any(bod(1:2) > maxval(domain, dim=1) + coordtol)) then

      return

    end if

    u = domain(2, :) - domain(1, :)
    v = domain(3, :) - domain(1, :)
    r = bod(1:2) - domain(1, :)
    scale = max(maxval(abs(u)), maxval(abs(v)))

    if (.not. ieee_is_finite(scale) .or. scale <= tiny(scale)) then

      return

    end if

    u = u/scale
    v = v/scale
    r = r/scale
    roundoff = 8*epsilon(1.0_rkind)*max(1.0_rkind, coordscale/scale)
    det = u(1)*v(2) - u(2)*v(1)
    deterr = 8*epsilon(1.0_rkind)*(abs(u(1)*v(2)) + abs(u(2)*v(1))) + &
             4*roundoff*(sum(abs(u)) + sum(abs(v)))
    ! A collapsed or numerically unresolved triangle has no reliable interior.

    if (abs(det) <= deterr) then

      return

    end if

    weights(2) = (r(1)*v(2) - r(2)*v(1))/det
    weights(3) = (u(1)*r(2) - u(2)*r(1))/det
    weights(1) = 1 - weights(2) - weights(3)
    tol = (32*epsilon(1.0_rkind) + 4*roundoff*(1 + maxval(abs(r))))/abs(det)
    true = all(weights >= -tol) .and. all(weights <= 1 + tol)

    if (present(atboundary)) then

      atboundary = true .and. any(abs(weights) <= tol)

    end if


  end function inside


  !> Point-in-tetrahedron test, the 3D counterpart of the barycentric test in inside().
  !! domain(4,3) holds the vertex coordinates. Points on faces, edges and vertices count as inside
  !! (atboundary is then .true.). Tolerances follow inside(): coordinates are scaled by the element
  !! size and the admissible error is derived from roundoff, not from a fixed length.
  function inside_tet(domain, bod, atboundary) result(true)

    use typy
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real(kind=rkind), dimension(:, :), intent(in) :: domain
    real(kind=rkind), dimension(:), intent(in) :: bod
    logical, intent(out), optional :: atboundary
    logical :: true
    real(kind=rkind), dimension(3) :: u, v, w, r
    real(kind=rkind), dimension(4) :: weights
    real(kind=rkind) :: scale, coordscale, coordtol, det, deterr, tol, roundoff

    true = .false.

    if (present(atboundary)) then

      atboundary = .false.

    end if

    if (size(domain, 1) /= 4 .or. size(domain, 2) /= 3 .or. size(bod) < 3) then

      return

    end if

    if (.not. all(ieee_is_finite(domain)) .or. .not. all(ieee_is_finite(bod(1:3)))) then

      return

    end if

    coordscale = max(maxval(abs(domain)), maxval(abs(bod(1:3))))
    coordtol = 8*epsilon(1.0_rkind)*coordscale

    ! cheap bounding-box rejection
    if (any(bod(1:3) < minval(domain, dim=1) - coordtol) .or. any(bod(1:3) > maxval(domain, dim=1) + coordtol)) then

      return

    end if

    u = domain(2, :) - domain(1, :)
    v = domain(3, :) - domain(1, :)
    w = domain(4, :) - domain(1, :)
    r = bod(1:3) - domain(1, :)
    scale = max(maxval(abs(u)), maxval(abs(v)), maxval(abs(w)))

    if (.not. ieee_is_finite(scale) .or. scale <= tiny(scale)) then

      return

    end if

    u = u/scale
    v = v/scale
    w = w/scale
    r = r/scale
    roundoff = 8*epsilon(1.0_rkind)*max(1.0_rkind, coordscale/scale)
    det = triple(u, v, w)
    deterr = 16*epsilon(1.0_rkind)*abstriple(u, v, w) + &
             8*roundoff*(sum(abs(u)) + sum(abs(v)) + sum(abs(w)))
    ! A collapsed (sliver) or numerically unresolved tetrahedron has no reliable interior.

    if (abs(det) <= deterr) then

      return

    end if

    weights(2) = triple(r, v, w)/det
    weights(3) = triple(u, r, w)/det
    weights(4) = triple(u, v, r)/det
    weights(1) = 1 - weights(2) - weights(3) - weights(4)
    tol = (64*epsilon(1.0_rkind) + 8*roundoff*(1 + maxval(abs(r))))/abs(det)
    true = all(weights >= -tol) .and. all(weights <= 1 + tol)

    if (present(atboundary)) then

      atboundary = true .and. any(abs(weights) <= tol)

    end if

    contains

      pure function triple(a, b, c) result(t)
        real(kind=rkind), dimension(3), intent(in) :: a, b, c
        real(kind=rkind) :: t
        t = a(1)*(b(2)*c(3) - b(3)*c(2)) - a(2)*(b(1)*c(3) - b(3)*c(1)) + a(3)*(b(1)*c(2) - b(2)*c(1))
      end function triple

      !> sum of the absolute values of the six products in triple(), used for the roundoff bound
      pure function abstriple(a, b, c) result(t)
        real(kind=rkind), dimension(3), intent(in) :: a, b, c
        real(kind=rkind) :: t
        t = abs(a(1)*b(2)*c(3)) + abs(a(1)*b(3)*c(2)) + abs(a(2)*b(1)*c(3)) + &
            abs(a(2)*b(3)*c(1)) + abs(a(3)*b(1)*c(2)) + abs(a(3)*b(2)*c(1))
      end function abstriple

  end function inside_tet

  !> Original random-ray containment, retained for comparison and non-triangles.

  function inside_shoot(domain,bod, atboundary, dimen_input) result(true)

    use typy
    use globals
    use global_objs
    use debug_tools

    
    real(kind=rkind), dimension(:), intent(in) :: bod
    real(kind=rkind), dimension(2) :: a,b
    real(kind=rkind), dimension(:,:,:), allocatable :: inter
    real(kind=rkind), dimension(:,:), intent(in)  :: domain
    integer(kind=ikind) :: zasah, i, l, p, j, k
    integer(kind=ikind), dimension(:), allocatable :: checked
    logical, dimension(:), allocatable :: valid
    logical :: true
    logical, intent(out), optional :: atboundary
    integer(kind=ikind), intent(in), optional :: dimen_input
    real(kind=rkind), dimension(:), allocatable :: smer
    integer(kind=ikind) :: dimen_loc
    
    
    
    if (present(dimen_input)) then

      dimen_loc = dimen_input

    else

      dimen_loc = drutes_config%dimen

    end if
    
    select case(dimen_loc)

      case(1)

        if ((domain(1,1) <= bod(1) .and. domain(2,1) >= bod(1)) .or. &
            (domain(1,1) >= bod(1) .and. domain(2,1) <= bod(1)) ) then

          true = .true.
          
          if (present(atboundary)) then

            if (abs( bod(1) - domain(1,1)) < epsilon(bod(1)) .or. abs( bod(1) - domain(2,1)) < epsilon(bod(1))) then

               atboundary = .true.

            else

               atboundary = .false.

            end if

          end if

        else

          true = .false.

        end if

      case(2)

        allocate(smer(ubound(domain,1)+1))
        allocate(inter(ubound(smer,1),ubound(domain,1),2))
        allocate(valid(ubound(domain,1)))
        allocate(checked(ubound(smer,1)))
        checked = 0


        do i=1, ubound(domain,1)

          if (i < ubound(domain,1)) then

            l = i
            p = i+1

          else

            l = i
            p = 1

          end if
	  
          a = domain(l,:)
          
          b = domain(p,:)
          

          if (inline(domain(l,:), domain(p,:), bod)) then

            true = .TRUE.
            if (present(atboundary)) atboundary = .TRUE.
            RETURN

          end if

          do j=1, ubound(smer,1)

            smer(j) = rand() + 0.25
            call shoot(bod, smer(j), domain,  inter(j,:,:), valid)
            zasah = 0

            do k=1, ubound(domain,1)

              if (valid(k)) then

                if (dist(a,inter(j,k,:), dimen_loc) > 10*epsilon(smer(1)) .and. dist(b,inter(j,k,:), dimen_loc) & 
                                                                                                      > 10*epsilon(smer(1))) then

                  zasah = zasah + 1

                else

                  checked(j) = -1

                end if

              end if

            end do
            
            if (checked(j) /= -1) then

              if (modulo(zasah,2) /= 0 .and. zasah /= ubound(domain,1)) then

                checked(j) = 1

              end if

            end if
  
	      
          end do

        end do

        j=0

        do i=1, ubound(checked,1) 

          if (checked(i) == 0) then

            true = .false.
            if (present(atboundary)) atboundary = .false.
            RETURN

          end if

          j = j + checked(i)

        end do
        
        if (j == -ubound(checked,1)) then

          print *, "bug in geom_tools::inside, contact developer with a full bug report"
          ERROR stop

        end if
        
        true = .true.
        if (present(atboundary)) atboundary = .false.
      
      case default

        ERROR stop "generated from geom_tools::inside"

    end select

  end function inside_shoot
  
  
  !> Point-in-tetrahedron test for the face array built in drutes_init::init_observe:
  !! volume(face, vertex, xyz) with faces (1,2,3), (2,3,4), (1,3,4), (1,2,4).
  !! The former ray-shooting implementation was replaced by the barycentric test inside_tet().
  function inside3D(volume, bod) result(true)

    use typy

    real(kind=rkind), dimension(:,:,:), intent(in) :: volume
    real(kind=rkind), dimension(:), intent(in) :: bod
    logical :: true

    real(kind=rkind), dimension(4,3) :: vertices

    if (ubound(volume,1) /= 4 .or. ubound(volume,2) /= 3 .or. ubound(volume,3) /= 3) then

      print *, "inside3D expects the 4 triangular faces of a tetrahedron, each given by 3 points with 3 coordinates"
      print *, "exited from geom_tools::inside3D"
      ERROR STOP

    end if

    ! vertices 1, 2, 3 from face (1,2,3), vertex 4 from face (2,3,4)
    vertices(1:3, :) = volume(1, 1:3, :)
    vertices(4, :) = volume(2, 3, :)

    true = inside_tet(vertices, bod)

  end function inside3D
  
  subroutine shoot(bod, k, domain, inter, valid)

    use typy
    real(kind=rkind), dimension(:), intent(in) :: bod
    real(kind=rkind), intent(in) :: k
    real(kind=rkind), dimension(:,:), intent(in) :: domain
    real(kind=rkind), dimension(:,:), intent(out) :: inter
    logical, dimension(:), intent(out) :: valid
    
    real(kind=rkind) :: q, qq, kk
    real(kind=rkind), dimension(2) :: a,b
    integer(kind=ikind) :: l,p, i
    
    q = bod(2) - k*bod(1)
    
    do i=1, ubound(domain,1)

      if (i < ubound(domain,1)) then

        l = i
        p = i+1

      else

        l = i
        p = 1

      end if 
      
      a = domain(l,:)
    
      b = domain(p,:)
      
      if (abs(a(1)-b(1)) > 10*epsilon(a(1))) then

        kk = (b(2) - a(2))/(b(1)-a(1))
        qq = b(2) - b(1)*kk

        if (abs(k-kk) > 10*epsilon(k)) then

          inter(i,1) = (qq-q)/(k-kk)
          inter(i,2) = k*inter(i,1) + q

        else

          if (abs(q-qq) > 10*epsilon(q)) then

            inter(i,:) = (/huge(k), huge(k)/)

          else

            if (a(1) > b(1)) then

              inter(i,:) = a

            else

              inter(i,:) = b

            end if

          end if

        end if

      else

        inter(i,1) = a(1)
        inter(i,2) = k*inter(i,1) + q

      end if

      if (inline(a,b, inter(i,:)) .and. inter(i,1) > bod(1)) then

        valid(i) = .true.

      else

        valid(i) = .false.

      end if

    end do
    
 
	
  end subroutine shoot


  function triarea(a,b,c) result(area)

    use typy
    !> triangle points
    real(kind=rkind), dimension(:), intent(in) :: a,b,c
    !> result
    real(kind=rkind) :: area
    real(kind=rkind) :: la,lb,lc
    
    lc = dist(a,b)

    lb = dist(a,c)
    
    la = dist(b,c)
    
    area = 0.25*sqrt((la+lb+lc)*(lb + lc - la)*(lc + la - lb)*(la + lb - lc))
  
  end function triarea
  
  
  pure function quad_area(a, b, c, d) result(area)

    use typy

    real(kind=rkind), dimension(2), intent(in) :: a, b, c, d
    real(kind=rkind) :: area

    real(kind=rkind), dimension(2) :: aa, bb, cc, dd
    real(kind=rkind), dimension(2) :: origin

    origin = 0.25_rkind * (a + b + c + d)

    aa = a - origin
    bb = b - origin
    cc = c - origin
    dd = d - origin

    area = 0.5_rkind * abs( &
        aa(1)*bb(2) - bb(1)*aa(2) + &
        bb(1)*cc(2) - cc(1)*bb(2) + &
        cc(1)*dd(2) - dd(1)*cc(2) + &
        dd(1)*aa(2) - aa(1)*dd(2) )

  end function quad_area
  
  function tetravol(a,b,c,d) result(vol)

    use typy
    use simplelinalg
    use core_tools
    
    real(kind=rkind), dimension(:), intent(in) :: a,b,c,d
    real(kind=rkind) :: vol
    
    real(kind=rkind), dimension(4,4) :: mtx
    integer(kind=ikind) :: i
    
  
    mtx(1,:) = [a, 1.0_rkind]
    mtx(2,:) = [b, 1.0_rkind]
    mtx(3,:) = [c, 1.0_rkind]
    mtx(4,:) = [d, 1.0_rkind]
    
    vol = 1.0_rkind/6.0_rkind*abs(determinant(mtx))
    
  end function tetravol

  
  function dist(A,B, dimen_input) result(l)

    use typy
    use globals
    
    real(kind=rkind), dimension(:), intent(in) :: A,B
    integer(kind=ikind), intent(in), optional :: dimen_input
    real(kind=rkind) :: l
    integer(kind=ikind) :: dimen_loc
    
    if (present(dimen_input)) then

      dimen_loc = dimen_input

    else

      dimen_loc = drutes_config%dimen

    end if
    
    select case(dimen_loc)

      case(1)

        l = abs(A(1) - B(1))

      case(2)

        l = sqrt((A(1)-B(1))*(A(1)-B(1)) + (A(2)-B(2))*(A(2)-B(2)))

      case(3)

        l = sqrt( (A(1)-B(1))*(A(1)-B(1)) + (A(2)-B(2))*(A(2)-B(2)) + (A(3)-B(3))*(A(3)-B(3)) )

    end select
    
  
  
  end function dist


  function angle(A, B, C) result(gamma)

    use typy
    
    real(kind=rkind), dimension(:), intent(in) :: A, B, C
    real(kind=rkind) :: gamma
    real(kind=rkind) :: la, lb, lc
    
    lc = dist(A,B)
    lb = dist(A,C)
    la = dist(B,C)
    
    if (la > 10*epsilon(la) .and. lb > 10*epsilon(la)) then

      gamma = acos(min((lc**2-la**2-lb**2)/(-2.0_rkind*la*lb),1.0_rkind))

    else

      gamma = acos(1.0_dprec)

    end if

  end function angle


    !> function to determine whether the third point is on line formed by the first two points

  function inline(A,B,bod) result(true)

    use typy
    real(kind=rkind), dimension(:), intent(in) :: bod, a,b
    real(kind=rkind) :: precision
    logical :: true
    

    precision = 1000*epsilon(precision)


    if (abs(dist(a,b, 2_ikind) - dist(a,bod, 2_ikind) - dist(b,bod, 2_ikind)) < precision) then

      true = .true.

    else

      true = .false.

    end if


    
  end function inline


  !> bisecton method searching for a root of function f on defined intervals xmin and xmax

  subroutine solve_bisect(xmin, xmax, f, reps, ierr, solution)

    use typy 
    use globals
    use core_tools

    !> a interval where the root is searched
    real(kind=rkind), intent(in) :: xmin, xmax
    !> function which is processed

    interface

      pure function f(x) result(y)

        use typy
        real(kind=rkind), intent(in) :: x
        real(kind=rkind) :: y

      end function

    end interface

    !> accuracy
    real(kind=rkind), intent(in) :: reps
    !> error code output
    integer, intent(out) :: ierr
    !> the result
    real(kind=rkind), intent(out) :: solution

    real(kind=rkind) :: xmid, x1, x2

    if ((f(xmin) > 0 .and. f(xmax) > 0) .or. (f(xmin) < 0 .and. f(xmax) < 0)) then

      ierr = -1
      call  write_log("WARNING! geom_tools::solve_bisect returned error code -1")
      RETURN

    end if

    x1=xmin
    x2=xmax
    xmid = (xmin+xmax)/2.0

    do 

      if ((f(x1) > 0 .and. f(x2) > 0) .or. (f(x1) < 0 .and. f(x2) < 0)) then

        ierr = -2
        call  write_log("WARNING! geom_tools::solve_bisect returned error code -2")
        RETURN

            end if

            if (f(x1) > 0 .and. f(x2) < 0) then

        if (f(xmid) > 0) then

          x1 = xmid

        else

          x2 = xmid

        end if

            else

        if (f(xmid) > 0) then

          x2 = xmid

        else

          x1 = xmid

        end if

            end if

            xmid = (x1+x2)/2.0

            if (abs(x1-x2) < reps) then

        solution = (x1+x2)/2.0
        ierr = 1
        EXIT

      end if

    end do

  end subroutine solve_bisect


  !> function to determine if the point C lies above or below the line defined by points A and B
  !! result is logical value nad, if true point lies above if false it lies below
  !! if the line is vertical, then if true the point lies on the left hand side from the line, if false the point lies on the right hand side from the line.
  !<

  function aboveline (a,b,c) result(nad)

    use typy
    use globals
    use globals2d
    real(kind=rkind), dimension(:), intent(in) :: a,b,c
    logical :: nad
    real(kind=rkind) :: xa1, yb1, q1, xa2, yb2, q2, x_int, y_int
    !first define the coefficient of the line equation defined by A and B
    
    if (abs(b(1)-a(1)) > 100*epsilon(xa1) .and. abs(b(2)-a(2)) > 100*epsilon(xa1)) then

      xa1 = (b(2) - a(2))/(b(1) - a(1))
      
      yb1 = -1.0_rkind
      
      q1 = -xa1*a(1) - yb1*a(2)

      xa2 = yb1
      
      yb2 = -xa1
      
      q2 = -xa2*c(1) - yb2*c(2) 
      
      x_int = (-q1 + yb1*q2/yb2)/(xa1 - yb1*xa2/yb2)
      
      y_int = (-q2 - xa2*x_int)/yb2
      
      
      if (y_int >= c(2)) then

        nad = .false.

      else

        nad = .true.

      end if

    else

      if (abs(b(1)-a(1)) < 100*epsilon(xa1)) then ! vertical line
 
        if (c(1) >= b(1)) then 

          nad = .false.

        else 

          nad = .true.

        end if
        
      end if
      
      if (abs(b(2)-a(2)) < 100*epsilon(xa1)) then ! horizontal line
        
        if (c(2) >= b(2)) then

          nad = .true.

        else

          nad = .false.

        end if

      end if

    end if
    
  end function aboveline
  
  
  !> this function returns outer normal boundary vector
  !! bcpoints - nodes ids at the element boundary, integer, dimension(2)
  !! thirdpt - coordinates of a point at at element, which lies out of the boundary. It is important in order to obtain proper positive direction of the normal vector
  !<    

  subroutine getnormal(bcpoints, thirdpt, nvect)

    use typy
    use globals
    
    real(kind=rkind), dimension(:,:), intent(in) :: bcpoints
    real(kind=rkind), dimension(:), intent(in) :: thirdpt
    real(kind=rkind), dimension(:), allocatable, intent(out) :: nvect
    
    real(kind=rkind) :: k
    
    if (drutes_config%dimen == 1) then

      print *, "RUNTIME ERROR, function geomtools::getnormal is called for 1D problem"
      print *, "if (desporate) contact Michal -> michalkuraz@gmail.com"
      ERROR STOP

    end if    
    
    if (.not. allocated(nvect)) allocate(nvect(drutes_config%dimen))
  
    if (abs(bcpoints(1,1)-bcpoints(2,1)) > 100*epsilon(bcpoints(1,1)) .and. &
      abs(bcpoints(1,2)-bcpoints(2,2)) > 100*epsilon(bcpoints(1,1))) then
     
      k = (bcpoints(1,2)-bcpoints(2,2))/(bcpoints(1,1)-bcpoints(2,1))
     
      if (aboveline(bcpoints(1,:), bcpoints(2,:), thirdpt)) then

        nvect(2) = -1

      else

        nvect(2) = 1

      end if
      
      ! change x for y

      if (aboveline((/bcpoints(1,2), bcpoints(1,1)/), (/bcpoints(2,2), bcpoints(2,1)/), (/thirdpt(2), thirdpt(1)/))) then

        nvect(1) =  -abs(1.0_rkind/k)

      else

        nvect(1) = abs(1.0_rkind/k)

      end if
      
      nvect = nvect/(sqrt(nvect(1)*nvect(1)+nvect(2)*nvect(2)))
     
    !vertical line

    else if (abs(bcpoints(1,1)-bcpoints(2,1)) < 100*epsilon(bcpoints(1,1)) .and. &
       abs(bcpoints(1,2)-bcpoints(2,2)) > 100*epsilon(bcpoints(1,1))) then
       
       if (aboveline(bcpoints(1,:), bcpoints(2,:), thirdpt)) then

         nvect(1) = 1

       else

         nvect(1) = -1

       end if
       
       nvect(2) = 0
       
     !horizontal line

    else if (abs(bcpoints(1,1)-bcpoints(2,1)) > 100*epsilon(bcpoints(1,1)) .and. &
       abs(bcpoints(1,2)-bcpoints(2,2)) < 100*epsilon(bcpoints(1,1))) then
       
       if (aboveline(bcpoints(1,:), bcpoints(2,:), thirdpt)) then

         nvect(2) = -1

       else

         nvect(2) = 1

       end if
       
       nvect(1) = 0

     else

       print *, "runtime error, exited from geomtools::getnormal seems like your boundary is defined by a single point"
       print *, "check your mesh, if your mesh is ok, then contact Michal -> michalkuraz@gmail.com"
       ERROR STOP

     end if
  
  end subroutine getnormal


 !> subroutine seeking for the point which is on line identified by points a and b, and line between this point and c is rectangular to the line <a,b>

  subroutine najdi_bod(a,b,c,bod)

    use typy
    !> element points
    real(kind=rkind), dimension(:), intent(in) :: a,b,c
    !> the rectangular pointer
    real(kind=rkind), dimension(:), intent(out) :: bod

    real(kind=rkind) :: k, q, q2


    if (abs(b(1) - a(1)) > 100*epsilon(a(1))) then

      k = (b(2)-a(2))/(b(1)-a(1))

      q = a(2) - k*a(1)

      q2 = -c(1) - k*c(2)

      bod(2) = (-k*q2+q)/(k*k+1)

      bod(1) = -k*bod(2)-q2

    else

      bod(1) = a(1)
      bod(2) = c(2)

    end if
      
  end subroutine najdi_bod

  !> subroutine searching for the maximum height on triangle element

  subroutine max_height(a,b,c, height)

    use typy
    !>input element edges
    real(kind=rkind), dimension(:), intent(in) :: a,b,c
    !> the maximal element height
    real(kind=rkind), intent(out) :: height
    
    real(kind=rkind), dimension(2) :: bod
    real(kind=rkind) :: ha,hb,hc
    real(kind=rkind) :: la, lb, lc
    
    
    call najdi_bod(a,b,c, bod)
    
    hc = dist(c,bod)
    
    lc = dist(a,b)
    la = dist(c,b)
    lb = dist(a,c)
    
    ha = la/lc*hc
    hb = lb/lc*hc
    
    height = max(ha,hb,hc)
!     height = (ha + hb + hc)/3
    
  
  end subroutine max_height


  function gravity_center(a,b,c) result(gc)

    use typy
    use linalg
    real(kind=rkind), dimension(:), intent(in) :: a,b,c
    real(kind=rkind), dimension(2) :: gc

    real(kind=rkind), dimension(2,2) :: line_pars, matrix
    real(kind=rkind), dimension(2) :: point, bside
    integer(kind=ikind) :: i
    logical :: vertical

    
    point = (b+c)/2.0_rkind
    


    if (abs(a(1)-point(1)) > 1000*epsilon(a(1))) then

      bside(1) = a(2)
      bside(2) = point(2)

      matrix(:,2) = 1.0_rkind
      matrix(1,1) = a(1)
      matrix(2,1) = point(1)

      call gem(matrix, bside, line_pars(1,:))

      vertical = .false.

    else

      gc(1) = (a(1)+point(1))/2.0_rkind
      vertical = .true.
      i = 2

    end if
      
    
    point = (a + c)/2.0_rkind
   
    if (abs(b(1)-point(1)) > 1000*epsilon(a(1))) then

      bside(1) = b(2)
      bside(2) = point(2)
      matrix(:,2) = 1
      matrix(1,1) = b(1)
      matrix(2,1) = point(1)
    
      call gem(matrix, bside, line_pars(2,:))

    else

      gc(1) = (b(1)+point(1))/2.0_rkind
      vertical = .true.
      i = 1

    end if
      
    if (.not.(vertical)) then

      bside = -line_pars(:,2)

      matrix(:,1) = line_pars(:,1)

      matrix(:,2) = -1.0_rkind

      call gem(matrix, bside, gc)

    else

      gc(2) = line_pars(i,1)*gc(1) + line_pars(i,2)

    end if
    

  end function gravity_center
  
  
    subroutine find_neighbours(el, nd)

      use typy
      use globals
      use global_objs
      use printtools
      use core_tools
      use debug_tools
      use debug_tools

      type(element), intent(in out) :: el
      type(node), intent(in) :: nd
      
      integer(kind=ikind) :: i,j,k,l,m,upward,downward,pos, n, o
      
      el%neighbours = 0_ikind
      
      select case(drutes_config%dimen)

        case(1)

          do i=1, el%kolik - 1

            el%neighbours(i,1) = i-1
            el%neighbours(i,2) = i+1

           end do

           el%neighbours(elements%kolik,1) = elements%kolik - 1
           el%neighbours(elements%kolik,2) = 0

        case(2:3)

            !set neighbours

            do i=1, el%kolik

              pos = 0
              j = i
              k = i

              call progressbar(int(100*i/el%kolik))

              okoli: do 

                j = min(j+1, el%kolik+1)
                k = max(k-1, 0_ikind)

                if (j <= el%kolik) then

                  upward = 0

                  moje1: do l=1,ubound(el%data,2)

                      nasel1: do m=1,ubound(el%data,2)

                        if (el%data(i,l) == el%data(j,m) .and. i/=j) then

                          upward = upward + 1

                          if (upward == drutes_config%dimen) then 

                      pos = pos + 1
                      el%neighbours(i,pos) = j
                      EXIT nasel1

                          end if

                        end if

                    end do nasel1

                  end do moje1

                end if

                if (k > 0) then

                  downward = 0

                  moje2: do l=1,ubound(el%data,2)

                    nasel2: do m=1,ubound(el%data,2)

                        if (el%data(i,l) == el%data(k,m) .and. i /= k) then

                          downward = downward + 1

                          if (downward == drutes_config%dimen) then 

                      pos = pos + 1
                      el%neighbours(i,pos) = k
                      EXIT nasel2

                          end if

                        end if

                    end do nasel2 

                  end do moje2

                end if

                if (pos == ubound(el%data,2) .or. (j == el%kolik+1 .and. k == 0_ikind)) then

                  EXIT okoli

                end if

              end do okoli

            end do
            
      end select
      

    end subroutine find_neighbours
    
    
    function interpol_init1D(x, polygon) result(y)

      use typy
      real(kind=rkind), intent(in) :: x                ! The point where interpolation is performed
      real(kind=rkind), dimension(:,:), intent(in) :: polygon       ! Array of x-coordinates
      real(kind=rkind) :: y                            ! Interpolated value
      integer(kind=ikind) :: j, n

      n = ubound(polygon,1)
      
      ! Check bounds

      if (x < polygon(1,1) .or. x > polygon(n,1)) then

        print *, "Your initial condition measurement data are not covering the entire computational domain"
        print *, "exited from geom_tools::interpol_init1D"
        ERROR STOP

      end if

      ! Find the interval [x_array(j), x_array(j+1)] where x lies

      do j = 1, n - 1

        if (x >= polygon(j,1) .and. x <= polygon(j + 1,1)) then

          y = polygon(j,2) + (x - polygon(j,1)) * (polygon(j + 1,2) - polygon(j,2)) / (polygon(j + 1,1) - polygon(j,1)) 
          return

        end if

      end do

    end function interpol_init1D
    
    
    
    function project_inside(A, B, C) result(is_inside)

      use typy

      implicit none

      real(kind=rkind), dimension(2), intent(in)  :: A
      real(kind=rkind), dimension(2), intent(in)  :: B
      real(kind=rkind), dimension(2), intent(in)  :: C

      real(kind=rkind), dimension(2) :: intersection
      real(kind=rkind), dimension(2) :: AB
      real(kind=rkind), dimension(2) :: AC
      real(kind=rkind)               :: parameter
      real(kind=rkind)               :: length_squared
      real(kind=rkind), parameter    :: tolerance = 10*epsilon(tolerance)
      logical                        :: is_inside

      AB = B - A
      AC = C - A

      length_squared = dot_product(AB, AB)

      if (length_squared <= tolerance) then

        intersection = A
        is_inside = .false.
        return

      end if

      parameter = dot_product(AC, AB)/length_squared

      intersection = A + parameter*AB
      
      if (parameter >= -tolerance .and. parameter <= 1.0_rkind + tolerance) then

        is_inside = .true.

      else

        is_inside = .false.

      end if

    end function project_inside


    ! Return the shortest distance from point C to the finite line segment A--B.

    function point_segment_distance(A, B, C) result(distance)

      use typy

      real(kind=rkind), dimension(2), intent(in) :: A
      real(kind=rkind), dimension(2), intent(in) :: B
      real(kind=rkind), dimension(2), intent(in) :: C

      real(kind=rkind), dimension(2) :: AB, AC, closest_point
      real(kind=rkind) :: parameter, length_squared, distance

      AB = B - A
      AC = C - A
      length_squared = dot_product(AB, AB)

      if (length_squared <= 10.0_rkind*epsilon(1.0_rkind)) then

        closest_point = A

      else

        parameter = dot_product(AC, AB)/length_squared
        parameter = max(0.0_rkind, min(1.0_rkind, parameter))
        closest_point = A + parameter*AB

      end if

      distance = norm2(C - closest_point)

    end function point_segment_distance
    
    
    function unit_vector(A, B) result(vector)

      use typy

      real(kind=rkind), dimension(2), intent(in) :: A
      real(kind=rkind), dimension(2), intent(in) :: B

      real(kind=rkind), dimension(2) :: vector
      real(kind=rkind) :: vector_length

      vector = B - A

      vector_length = sqrt(dot_product(vector, vector))

      if (vector_length > 10*epsilon(1.0_rkind)) then

        vector = vector/vector_length

      else

        vector = 0.0_rkind

      end if

    end function unit_vector

  
    subroutine map1d2d(filename)

      use typy
      use global_objs
      use globals
      use pde_objs
      use core_tools
      use readtools
      use debug_tools
      
      character(len=*), intent(in) :: filename
      
      integer :: fileid, ierr
      integer(kind=ikind) :: i, counter, k, l, m, proc, j, ii
      real(kind=rkind), dimension(:,:), allocatable :: input
      real(kind=rkind) :: tmp, value, grad
      logical :: val_defined
      
      call find_unit(fileid)
      
      
      open(unit=fileid, file=cut(filename), action="read", iostat=ierr)
      
      if (ierr /= 0) then

        print *, "unable to open file with the vertical distribution of the initial condition, exiting...."
        print *, "called from map1d2d::drutes_init"
        ERROR STOP

      end if
      
      counter = 0
      
      do

        call comment(fileid)
        read(fileid, fmt=*, iostat=ierr) tmp

        if (ierr /= 0) then

          EXIT

        else

          counter = counter + 1

        end if

      end do
      
      allocate(input(counter, ubound(pde,1)+1))
      
      close(fileid)
      
      open(unit=fileid, file=cut(filename), action="read")
      
      do i=1, counter

        call fileread(input(i,:), fileid)

      end do
            
      do i=1, elements%kolik

        do j=1, ubound(elements%data,2)

          k = elements%data(i,j)
          l = nodes%edge(k)

          do proc=1, ubound(pde,1)

            m = pde(proc)%permut(k)

            if (m == 0) then

              if (l>100) then

                call pde(proc)%bc(l)%value_fnc(pde(proc), i, j, value)
                val_defined=.true.

              else

                print *, "runtime error, exited from map1d2d::drutes_init"
                ERROR STOP

              end if             

            else

              val_defined=.false.

              do ii=1, ubound(input,1)-1

                if (nodes%data(k,2) >= input(ii,1) .and. nodes%data(k,2) <= input(ii+1,1)) then

                  grad = (input(ii+1,proc+1) - input(ii,proc+1))/(input(ii+1,1) - input(ii,1))
                  value =  input(ii,proc+1) + grad*(nodes%data(k,2) - input(ii,1))
                  val_defined=.true.

                  if (isnan(value)) then

                    call file_error(fileid, "bad input file with initial conditions")

                  end if

                  EXIT

                end if

              end do

              if (.not. val_defined) then

                if (nodes%data(k,2) < minval(input(:,1))) then

                  value = input(minloc(input(:,1),1), proc)
                  val_defined=.true.

                end if

                if (nodes%data(k,2) < maxval(input(:,1))) then

                  value = input(maxloc(input(:,1),1), proc)
                  val_defined=.true.

                end if

                if (.not. val_defined) then

                  call file_error(fileid, "Have you covered the entire vertical profile with data for the initial condition?")

                end if

              end if

            end if

            pde(proc)%solution(k) =  value 

          end do

        end do

      end do
            
      close(fileid)
 
      
    end subroutine map1d2d
    
    
    subroutine map1d2dJ(pde_loc,filename, correct_h)

      use typy
      use global_objs
      use globals
      use pde_objs
      use core_tools
      use readtools
      use debug_tools
      
      character(len=*), intent(in) :: filename
      class(pde_str), intent(in out) :: pde_loc
      logical, intent (in) :: correct_h
      integer :: fileid, ierr
      integer(kind=ikind) :: i, counter, k, l, m, proc, j, ii, D
      real(kind=rkind), dimension(:,:), allocatable :: input
      real(kind=rkind) :: tmp, value, grad
      logical :: val_defined
      
      
      D = drutes_config%dimen
      call find_unit(fileid)
      
      
      open(unit=fileid, file=cut(filename), action="read", iostat=ierr)

      if (ierr /= 0) then

        print *, "unable to open file with the vertical distribution of the initial condition, exiting...."
        print *, "called from map1d2dJ::drutes_init"
        ERROR STOP

      end if
      
      counter = 0
      
      do

        call comment(fileid)
        read(fileid, fmt=*, iostat=ierr) tmp

        if (ierr /= 0) then

          EXIT

        else

          counter = counter + 1

        end if

      end do
      
      allocate(input(counter, 3))
      
      close(fileid)
      
      open(unit=fileid, file=cut(filename), action="read")
      
      do i=1, counter

        call fileread(input(i,:), fileid)

      end do

      do i=1, elements%kolik

        do j=1, ubound(elements%data,2)

          k = elements%data(i,j)
          l = nodes%edge(k)
            m = pde_loc%permut(k)

            if (m == 0) then

              if (l>100) then

                do ii=1, ubound(input,1)-1
    
                  if (nodes%data(k,D) >= input(ii,2) .and. nodes%data(k,D) <= input(ii+1,2)) then

                    grad = (input(ii+1,3) - input(ii,3))/(input(ii+1,2) - input(ii,2))
                    value =  input(ii,3) + grad*(nodes%data(k,D) - input(ii,2))
                    val_defined=.true.

                    if (isnan(value)) then

                      call file_error(fileid, "bad input file with initial conditions")

                    end if

                    EXIT

                   end if

                 end do

                 if(.not. val_defined) then

                   call pde(proc)%bc(l)%value_fnc(pde(proc), i, j, value)
                   val_defined=.true.

                 end if 

              else

                print *, "runtime error, exited from map1d2dJ::drutes_init"
                ERROR STOP

              end if             

            else

              val_defined=.false.

              do ii=1, ubound(input,1)-1

                if (nodes%data(k,D) >= input(ii,2) .and. nodes%data(k,D) <= input(ii+1,2)) then
                  
                  grad = (input(ii+1,3) - input(ii,3))/(input(ii+1,2) - input(ii,2))
                  value =  input(ii,3) + grad*(nodes%data(k,D) - input(ii,2))

                  val_defined=.true.

                  if (isnan(value)) then

                    call file_error(fileid, "bad input file with initial conditions")

                  end if

                  EXIT

                end if

              end do

              if (.not. val_defined) then

                if (nodes%data(k,D) < minval(input(:,2))) then

                  value = input(minloc(input(:,2),1),3)
                  val_defined=.true.

                end if

                if (nodes%data(k,D) > maxval(input(:,2))) then

                  value = input(maxloc(input(:,2),1), 3)
                  val_defined=.true.

                end if

                if (.not. val_defined) then

                  print *, nodes%data(k,D) ; stop
                  call file_error(fileid, "Have you covered the entire vertical profile with data for the initial condition?")

                end if

              end if

            end if

            pde_loc%solution(k) =  value 

            if(correct_h) then

              pde_loc%solution(k) =  pde_loc%solution(k)+nodes%data(k,D) 

            end if 

        end do

      end do
        
      close(fileid)
      
    end subroutine map1d2dJ
    

    

  !> Local vertex indices of facet k of a simplex element in dimension D: the facet opposite vertex k
  !! (1D: a point, 2D: an edge, 3D: a triangle), ordered ascending.

  !> builds the global facet table facets (see global_objs::facets_str) and elements%facet,
  !! for any dimension; it needs only the element-node connectivity, so models may call it
  !! before feminit; it is built once (the second call returns immediately)
  subroutine init_facets()
    use typy
    use globals
    use global_objs
    use core_tools

    integer(kind=ikind) :: D, n, maxf, nb, el, k, j, i, f, item, nfacet, nnonman, tmp
    integer(kind=ikind), dimension(3) :: fl, key
    integer(kind=8) :: h
    integer(kind=ikind), dimension(:), allocatable :: head, next
    integer(kind=ikind), dimension(:,:), allocatable :: fdata, fel, floc
    real(kind=rkind), dimension(3) :: nv, cnt
    real(kind=rkind), dimension(2) :: a, b

    if (allocated(elements%facet)) RETURN

    D = drutes_config%dimen
    n = elements%kolik
    maxf = n*(D+1)
    nb = 2*maxf + 1

    allocate(elements%facet(n, D+1))
    elements%facet = 0
    allocate(head(nb), next(maxf), fdata(maxf, D), fel(maxf, 2), floc(maxf, 2))
    head = 0
    fel = 0
    floc = 0
    nfacet = 0
    nnonman = 0

    do el=1, n
      do k=1, D+1
        fl = facet_local(k, D)
        key = 0
        key(1:D) = elements%data(el, fl(1:D))
        ! sort the facet nodes
        do i=2, D
          tmp = key(i)
          j = i - 1
          do while (j >= 1)
            if (key(j) <= tmp) EXIT
            key(j+1) = key(j)
            j = j - 1
          end do
          key(j+1) = tmp
        end do
        h = 0
        do j=1, D
          h = modulo(h*1000003_8 + int(key(j), 8), int(nb, 8))
        end do
        item = head(h+1)
        do while (item /= 0)
          if (all(fdata(item, 1:D) == key(1:D))) EXIT
          item = next(item)
        end do
        if (item == 0) then
          nfacet = nfacet + 1
          item = nfacet
          fdata(item, 1:D) = key(1:D)
          fel(item, 1) = el
          floc(item, 1) = k
          next(item) = head(h+1)
          head(h+1) = item
        else if (fel(item, 2) == 0) then
          fel(item, 2) = el
          floc(item, 2) = k
        else
          nnonman = nnonman + 1
        end if
        elements%facet(el, k) = item
      end do
    end do

    facets%kolik = nfacet
    facets%nonmanifold = nnonman
    if (allocated(facets%data)) deallocate(facets%data, facets%el, facets%loc, facets%measure, facets%normal, facets%center)
    allocate(facets%data(nfacet, D), facets%el(nfacet, 2), facets%loc(nfacet, 2), facets%measure(nfacet), &
             facets%normal(nfacet, D), facets%center(nfacet, D))
    facets%data = fdata(1:nfacet, :)
    facets%el = fel(1:nfacet, :)
    facets%loc = floc(1:nfacet, :)

    do f=1, nfacet
      el = facets%el(f, 1)
      k = facets%loc(f, 1)
      facets%center(f, :) = 0
      do j=1, D
        facets%center(f, :) = facets%center(f, :) + nodes%data(facets%data(f, j), 1:D)
      end do
      facets%center(f, :) = facets%center(f, :)/D
      select case(D)
        case(1)
          facets%measure(f) = 1.0_rkind
          nv = facet_normal(el, k)
          facets%normal(f, 1) = nv(1)
        case(2)
          a = nodes%data(facets%data(f, 1), 1:2)
          b = nodes%data(facets%data(f, 2), 1:2)
          facets%measure(f) = norm2(b - a)
          facets%normal(f, :) = [b(2) - a(2), a(1) - b(1)]/facets%measure(f)
          cnt(1:2) = (nodes%data(elements%data(el, 1), 1:2) + nodes%data(elements%data(el, 2), 1:2) + &
                      nodes%data(elements%data(el, 3), 1:2))/3
          if (dot_product(facets%normal(f, :), cnt(1:2) - (a + b)/2) > 0) facets%normal(f, :) = -facets%normal(f, :)
        case(3)
          facets%measure(f) = facet_measure(el, k)
          facets%normal(f, :) = facet_normal(el, k)
      end select
    end do

    call write_log("number of mesh facets:", int1=nfacet, text2="of them at the mesh boundary:", &
                   int2=count(facets%el(:, 2) == 0, kind=ikind))
    if (nnonman > 0) then
      call write_log("WARNING: facets shared by more than two elements (non-manifold mesh):", int1=nnonman)
    end if

  end subroutine init_facets


  !> unit normal of the facet opposite local vertex k of element el, pointing out of el (from the facet table)
  function facet_outward_normal(el, k) result(nout)
    use typy
    use globals
    use global_objs
    integer(kind=ikind), intent(in) :: el, k
    real(kind=rkind), dimension(3) :: nout
    integer(kind=ikind) :: f, D

    D = drutes_config%dimen
    f = elements%facet(el, k)
    nout = 0
    nout(1:D) = facets%normal(f, 1:D)
    if (facets%el(f, 1) /= el) nout(1:D) = -nout(1:D)

  end function facet_outward_normal


  !> point bod inside the 2D quadrilateral quad(4,2) (convex, nodes ordered around), boundary included;
  !! tested as the two triangles (1,2,3) and (1,3,4)
  function inside_quad(quad, bod) result(true)
    use typy
    real(kind=rkind), dimension(4, 2), intent(in) :: quad
    real(kind=rkind), dimension(:), intent(in) :: bod
    logical :: true

    true = inside(quad([1, 2, 3], :), bod, dimen_input=2_ikind)
    if (.not. true) true = inside(quad([1, 3, 4], :), bod, dimen_input=2_ikind)

  end function inside_quad

  pure function facet_local(k, D) result(fl)
    use typy
    integer(kind=ikind), intent(in) :: k, D
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: j, n

    fl = 0
    n = 0
    do j=1, D+1
      if (j /= k) then
        n = n + 1
        fl(n) = j
      end if
    end do

  end function facet_local


  !> Measure of facet k of element el: 1 in 1D (unit cross section), length in 2D, area in 3D.
  function facet_measure(el, k) result(m)
    use typy
    use globals
    use global_objs
    integer(kind=ikind), intent(in) :: el, k
    real(kind=rkind) :: m
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: D

    D = drutes_config%dimen
    fl = facet_local(k, D)
    select case(D)
      case(1)
        m = 1.0_rkind
      case(2)
        m = dist(nodes%data(elements%data(el,fl(1)),:), nodes%data(elements%data(el,fl(2)),:))
      case(3)
        m = triarea(nodes%data(elements%data(el,fl(1)),:), nodes%data(elements%data(el,fl(2)),:), &
                    nodes%data(elements%data(el,fl(3)),:))
    end select

  end function facet_measure


  !> Outward unit normal of facet k of element el (pointing away from the opposite vertex k).
  function facet_normal(el, k) result(nout)
    use typy
    use globals
    use global_objs
    integer(kind=ikind), intent(in) :: el, k
    real(kind=rkind), dimension(3) :: nout
    integer(kind=ikind), dimension(3) :: fl
    integer(kind=ikind) :: D

    D = drutes_config%dimen
    fl = facet_local(k, D)
    nout = 0
    select case(D)
      case(1)
        nout(1) = sign(1.0_rkind, nodes%data(elements%data(el,fl(1)),1) - nodes%data(elements%data(el,k),1))
      case(2)
        nout(1:2) = get_normals2D(nodes%data(elements%data(el,fl(1)),:), nodes%data(elements%data(el,fl(2)),:), &
                                  nodes%data(elements%data(el,k),:))
      case(3)
        nout = get_normals3D(nodes%data(elements%data(el,fl(1)),:), nodes%data(elements%data(el,fl(2)),:), &
                             nodes%data(elements%data(el,fl(3)),:), nodes%data(elements%data(el,k),:))
    end select

  end function facet_normal


  !> Free-drainage (unit hydraulic gradient) boundary flux at a boundary node, for any dimension.
  !! The flux is the gravity flux q = -K grad(z); the result follows the Neumann convention of
  !! fem_tools::in2global (positive = inflow): value = -q.n_out = (K e_z).n_out, with n_out the outward
  !! unit normal of the boundary facet. At a bottom boundary this gives -K_zz.
  !! The facet is taken from bcpts (extpt = local index of the vertex opposite the facet); without bcpts
  !! the element's first tagged facet containing the node is used (elements%bfaceid), and for meshes without
  !! facet information (ADEnc) the stored vertical normal component.
  !! In 1D the vertical component of the column axis is cos(angle); cos1D overrides the global 1D angle.
  function freedrainage_flux(K, el_id, node_order, bcpts, cos1D) result(value)
    use typy
    use globals
    use global_objs
    use globals1D
    use pde_objs

    real(kind=rkind), dimension(:,:), intent(in) :: K
    integer(kind=ikind), intent(in) :: el_id, node_order
    type(bcpts_str), intent(in), optional :: bcpts
    real(kind=rkind), intent(in), optional :: cos1D
    real(kind=rkind) :: value

    integer(kind=ikind) :: D, kk, ext
    real(kind=rkind), dimension(3) :: nout

    D = drutes_config%dimen
    nout = 0
    ext = 0

    if (present(bcpts)) then
      if (bcpts%extpt > 0 .and. bcpts%extpt <= D+1 .and. bcpts%extpt /= node_order) ext = bcpts%extpt
    end if

    if (ext == 0 .and. allocated(elements%bfaceid)) then
      do kk=1, D+1
        if (kk /= node_order .and. elements%bfaceid(el_id, kk) /= 0) then
          ext = kk
          EXIT
        end if
      end do
    end if

    if (ext == 0 .and. D == 1) ext = 3 - node_order

    if (ext > 0) then
      nout = facet_normal(el_id, ext)
    else if (D == 2) then
      ! no facet information (ADEnc meshes): the stored normal is the inner one, vertical component only
      nout(2) = -elements%nvect_z(el_id, node_order)
    end if

    select case (D)
      case(1)
        if (present(cos1D)) then
          value = K(1,1)*cos1D*nout(1)
        else
          value = K(1,1)*cos(4*atan(1.0_rkind)/180.0_rkind*angle_1D)*nout(1)
        end if
      case(2)
        value = K(1,2)*nout(1) + K(2,2)*nout(2)
      case(3)
        value = K(1,3)*nout(1) + K(2,3)*nout(2) + K(3,3)*nout(3)
    end select

  end function freedrainage_flux

end module geom_tools

module nctools
  public :: utm2latlong, latlong2utm
  !> shared NetCDF grid helpers
  public :: adjust_longitude_to_grid, bilinear, binary_search_bracket, is_fill
  contains
  
  subroutine utm2latlong(x, y, latit, longit)
    use typy
    use ncglobvars
    
    real(kind=rkind), intent(in)  :: x, y
    real(kind=rkind), intent(out) :: latit, longit

    real(kind=rkind) :: a, f, e2, ep2, k0
    real(kind=rkind) :: x_rel, y_rel
    real(kind=rkind) :: mu, e1, phi1
    real(kind=rkind) :: n1, r1, t1, c1, d
    real(kind=rkind) :: lambda0
    real(kind=rkind) :: pi
    logical          :: is_south

    pi = 4.0_rkind*atan(1.0_rkind)

    ! WGS-84 ellipsoid
    a  = 6378137.0_rkind
    f  = 1.0_rkind/298.257223563_rkind
    e2 = f*(2.0_rkind - f)
    ep2 = e2/(1.0_rkind - e2)
    k0 = 0.9996_rkind

    ! Central meridian of UTM zone (radians)
    lambda0 = (geograzone*6.0_rkind - 183.0_rkind) * pi/180.0_rkind

    ! Remove false easting
    x_rel = x - 500000.0_rkind

    ! Automatic hemisphere detection
    is_south = (y >= 10000000.0_rkind)

    if (is_south) then
        y_rel = (y - 10000000.0_rkind) / k0
    else
        y_rel = y / k0
    endif

    ! Footpoint latitude
    e1 = (1 - sqrt(1 - e2)) / (1 + sqrt(1 - e2))

    mu = y_rel / (a*(1 - e2/4.0_rkind - 3*e2**2/64.0_rkind - 5*e2**3/256.0_rkind))

    phi1 = mu + (3*e1/2.0_rkind - 27*e1**3/32.0_rkind)*sin(2*mu) &
              + (21*e1**2/16.0_rkind - 55*e1**4/32.0_rkind)*sin(4*mu) &
              + (151*e1**3/96.0_rkind)*sin(6*mu) &
              + (1097*e1**4/512.0_rkind)*sin(8*mu)

    ! Intermediate values
    n1 = a / sqrt(1 - e2*sin(phi1)**2)
    r1 = a*(1-e2) / (1 - e2*sin(phi1)**2)**1.5_rkind
    t1 = tan(phi1)**2
    c1 = ep2 * cos(phi1)**2
    d  = x_rel / (n1*k0)

    ! Latitude (radians)
    latit = phi1 - (n1*tan(phi1)/r1) * ( &
          d**2/2 - &
          (5 + 3*t1 + 10*c1 - 4*c1**2 - 9*ep2)*d**4/24 + &
          (61 + 90*t1 + 298*c1 + 45*t1**2 - 252*ep2 - 3*c1**2)*d**6/720.0_rkind )

    ! Longitude (radians)
    longit = lambda0 + ( &
          d - (1 + 2*t1 + c1)*d**3/6.0_rkind + &
         (5 - 2*c1 + 28*t1 - 3*c1**2 + 8*ep2 + 24*t1**2)*d**5/120.0_rkind ) / cos(phi1)

    ! Convert to degrees
    latit = latit * 180.0_rkind / pi
    longit = longit * 180.0_rkind / pi

  end subroutine utm2latlong
  
  
  subroutine terrain_slopes()
    use typy
    use globals
    use global_objs
    use ncglobvars
    use core_tools

    
    integer(kind=ikind) :: el, nd
    real(kind=rkind), dimension(3,3) :: pts
    logical :: elfine
    
    allocate(elslopes(elements%kolik, 2))

    elslopes = 0.0_rkind    
    do el=1, elements%kolik
      elfine = .true.
      do nd = 1,3
        pts(nd,1:2) = nodes%data(elements%data(el,nd),:)
        pts(nd,3) = nodealt(elements%data(el,nd))
        if (int(pts(nd,3)) == missing) then
          nodes%edge(elements%data(el,:)) = addedbc
          elfine = .false.
          EXIT
        end if
          
      end do

      if (elfine)  call plane_derivative(pts(1,:), pts(2,:), pts(3,:), elslopes(el,1), elslopes(el,2))
    end do
    
	end subroutine terrain_slopes
  
  subroutine ncelslope()
    use typy
    use global_objs
    use ncglobvars
    use globals


    integer(kind=ikind) :: ielem
    integer(kind=ikind) :: i
    integer(kind=ikind) :: inode

    integer(kind=ikind), dimension(4) :: nds

    real(kind=rkind), dimension(4) :: x
    real(kind=rkind), dimension(4) :: y
    real(kind=rkind), dimension(4) :: z

    real(kind=rkind) :: xbar, ybar, zbar
    real(kind=rkind) :: xx, yy, xy
    real(kind=rkind) :: xz, yz
    real(kind=rkind) :: det
    real(kind=rkind) :: dzdx, dzdy
    logical :: valid_element

    if (allocated(ncelements%ders)) then
      deallocate(ncelements%ders)
    end if

    allocate(ncelements%ders(ncelements%kolik, drutes_config%dimen, 1))

    ncelements%ders = missing

    do ielem = 1, ncelements%kolik

      nds(:) = ncelements%data(ielem, 1:4)

      valid_element = .true.

      do i = 1, 4

        inode = nds(i)

        if (inode <= 0_ikind .or. inode > ncnodes%kolik) then
          valid_element = .false.
          exit
        end if

        x(i) = ncnodes%data(inode, 1)
        y(i) = ncnodes%data(inode, 2)
        z(i) = ncnodes%data(inode, 3)

        if (abs(z(i) - missing) < 1.0e-8_rkind) then
          valid_element = .false.
          exit
        end if

      end do

      if (.not. valid_element) then
        ncelements%ders(ielem, 1, 1) = missing
        ncelements%ders(ielem, 2, 1) = missing
        cycle
      end if

      xbar = sum(x) / 4.0_rkind
      ybar = sum(y) / 4.0_rkind
      zbar = sum(z) / 4.0_rkind

      xx = 0.0_rkind
      yy = 0.0_rkind
      xy = 0.0_rkind
      xz = 0.0_rkind
      yz = 0.0_rkind

      do i = 1_ikind, 4_ikind
        xx = xx + (x(i) - xbar) * (x(i) - xbar)
        yy = yy + (y(i) - ybar) * (y(i) - ybar)
        xy = xy + (x(i) - xbar) * (y(i) - ybar)

        xz = xz + (x(i) - xbar) * (z(i) - zbar)
        yz = yz + (y(i) - ybar) * (z(i) - zbar)
      end do

      det = xx*yy - xy*xy

      if (abs(det) < epsilon(det)) then
        ncelements%ders(ielem, 1, 1) = missing
        ncelements%ders(ielem, 2, 1) = missing
        cycle
      end if

      dzdx = (xz*yy - yz*xy) / det
      dzdy = (yz*xx - xz*xy) / det

      ncelements%ders(ielem, 1, 1) = dzdx
      ncelements%ders(ielem, 2, 1) = dzdy

    end do

  end subroutine ncelslope



  !> latitude/longitude [deg] to UTM coordinates in the zone geograzone (WGS84)
  subroutine latlong2utm(latit, longit, x, y)
    use typy
    use ncglobvars, only: geograzone
    real(kind=rkind), intent(in)  :: latit, longit
    real(kind=rkind), intent(out) :: x, y

    real(kind=rkind) :: a, f, e2, ep2, k0
    real(kind=rkind) :: pi
    real(kind=rkind) :: lat_rad, lon_rad, lambda0
    real(kind=rkind) :: n, t, c, aa, meridian_arc
    logical :: is_south

    pi = 4.0_rkind * atan(1.0_rkind)

    a  = 6378137.0_rkind
    f  = 1.0_rkind / 298.257223563_rkind
    e2 = f * (2.0_rkind - f)
    ep2 = e2 / (1.0_rkind - e2)
    k0 = 0.9996_rkind

    lat_rad = latit  * pi / 180.0_rkind
    lon_rad = longit * pi / 180.0_rkind

    lambda0 = (geograzone * 6.0_rkind - 183.0_rkind) * pi / 180.0_rkind

    n  = a / sqrt(1.0_rkind - e2 * sin(lat_rad)**2)
    t  = tan(lat_rad)**2
    c  = ep2 * cos(lat_rad)**2
    aa = cos(lat_rad) * (lon_rad - lambda0)

    meridian_arc = a * ( &
        (1.0_rkind - e2/4.0_rkind - 3.0_rkind*e2**2/64.0_rkind - 5.0_rkind*e2**3/256.0_rkind) * lat_rad &
      - (3.0_rkind*e2/8.0_rkind + 3.0_rkind*e2**2/32.0_rkind + 45.0_rkind*e2**3/1024.0_rkind) * sin(2.0_rkind*lat_rad) &
      + (15.0_rkind*e2**2/256.0_rkind + 45.0_rkind*e2**3/1024.0_rkind) * sin(4.0_rkind*lat_rad) &
      - (35.0_rkind*e2**3/3072.0_rkind) * sin(6.0_rkind*lat_rad) )

    x = k0 * n * ( &
          aa &
        + (1.0_rkind - t + c) * aa**3 / 6.0_rkind &
        + (5.0_rkind - 18.0_rkind*t + t**2 + 72.0_rkind*c - 58.0_rkind*ep2) * aa**5 / 120.0_rkind )

    x = x + 500000.0_rkind

    y = k0 * ( &
          meridian_arc &
        + n * tan(lat_rad) * ( &
            aa**2 / 2.0_rkind &
          + (5.0_rkind - t + 9.0_rkind*c + 4.0_rkind*c**2) * aa**4 / 24.0_rkind &
          + (61.0_rkind - 58.0_rkind*t + t**2 + 600.0_rkind*c - 330.0_rkind*ep2) * aa**6 / 720.0_rkind ) )

    is_south = latit < 0.0_rkind

    if (is_south) then
      y = y + 10000000.0_rkind
    end if

  end subroutine latlong2utm


  !> shift lon0 by 360 deg to match the longitude convention of the grid lon_arr
  pure function adjust_longitude_to_grid(lon_arr, lon0) result(x)
    use typy
    real(kind=rkind), dimension(:), intent(in) :: lon_arr
    real(kind=rkind), intent(in)               :: lon0
    real(kind=rkind) :: x
    real(kind=rkind) :: lonmin, lonmax

    lonmin = minval(lon_arr)
    lonmax = maxval(lon_arr)
    x = lon0

    if (lonmin >= 0.0_rkind .and. x < 0.0_rkind) then
      x = x + 360.0_rkind
    end if

    if (lonmax <= 180.0_rkind .and. x > 180.0_rkind) then
      x = x - 360.0_rkind
    end if

  end function adjust_longitude_to_grid


  !> bilinear interpolation in a grid cell, wx, wy in [0,1]
  pure function bilinear(z11, z12, z21, z22, wx, wy) result(z)
    use typy
    real(kind=rkind), intent(in) :: z11, z12, z21, z22, wx, wy
    real(kind=rkind) :: z

    z = (1.0_rkind - wx)*(1.0_rkind - wy)*z11 + &
         wx            *(1.0_rkind - wy)*z12 + &
        (1.0_rkind - wx)*wy            *z21 + &
         wx            *wy             *z22

  end function bilinear


  !> indices i1, i2 = i1+1 of the interval of the monotone array arr containing x
  subroutine binary_search_bracket(arr, x, i1, i2, ok)
    use typy
    real(kind=rkind), dimension(:), intent(in) :: arr
    real(kind=rkind), intent(in)               :: x
    integer(kind=ikind), intent(out)           :: i1, i2
    logical, intent(out)                       :: ok

    integer(kind=ikind) :: lo, hi, mid, n
    logical :: ascending

    ok = .false.
    i1 = -1_ikind
    i2 = -1_ikind

    n = size(arr, kind=ikind)

    if (n < 2_ikind) then
      return
    end if

    ascending = (arr(n) > arr(1))

    if (ascending) then
      if (x < arr(1) .or. x > arr(n)) return
    else
      if (x > arr(1) .or. x < arr(n)) return
    end if

    if (abs(x - arr(n)) < 100.0_rkind*epsilon(1.0_rkind)) then
      i1 = n - 1_ikind
      i2 = n
      ok = .true.
      return
    end if

    lo = 1_ikind
    hi = n

    do while (hi - lo > 1_ikind)
      mid = (lo + hi)/2_ikind

      if (ascending) then
        if (x >= arr(mid)) then
          lo = mid
        else
          hi = mid
        end if
      else
        if (x <= arr(mid)) then
          lo = mid
        else
          hi = mid
        end if
      end if
    end do

    i1 = lo
    i2 = hi
    ok = .true.

  end subroutine binary_search_bracket


  !> .true. if z equals the NetCDF fill value
  pure logical function is_fill(z, fill_value)
    use typy
    real(kind=rkind), intent(in) :: z, fill_value

    is_fill = abs(z - fill_value) < &
      100.0_rkind*epsilon(1.0_rkind)*max(1.0_rkind, abs(fill_value))

  end function is_fill

end module nctools




module freeze_helper
  use pde_objs
  use typy
  use freeze_globs
  use debug_tools
  use RE_constitutive

  public :: iceswitch,icefac, rho_icewat, Q_reduction, surf_tens_deriv, Kliquid_temp, hl, thetai, thetal
  public:: vangen_fr, mualem_fr, inverse_vangen_fr, temp_initcond, temp_s_initcond, wat_initcond, getval_retotfr
  public:: rho_wat, thetai_wat_eq, dhldT, hw_cl, theta_cl, thetai_eq, ice_initcond, thetas
  
  !> values evaluated in the Gauss quadrature points (h_w, h_l): every coefficient function of the freeze model needs
  !! them, and h_l was recomputed (two interpolations, a coordinate and the integral of the regularized Clapeyron
  !! equation) several times per quadrature point, which dominated the 2D/3D assembly
  type, private :: qp_cache_str
    !> xvect_stamp of the stored value, indices (Gauss point, element, column)
    integer(kind=ikind), dimension(:,:,:), allocatable :: stamp
    !> simulation time of the stored value (the Dirichlet boundary values depend on time)
    real(kind=rkind), dimension(:,:,:), allocatable :: time
    !> stored value
    real(kind=rkind), dimension(:,:,:), allocatable :: val
  end type qp_cache_str
  
  !> cache of the pressure head of the total water h_w = H - z
  type(qp_cache_str), private :: hw_cache
  
  !> cache of the pressure head of the liquid water h_l
  type(qp_cache_str), private :: hl_cache
  
  !> cache of the temperature [K]
  type(qp_cache_str), private :: temp_cache
  
  !> cache of the liquid water content theta_l = theta(h_l)
  type(qp_cache_str), private :: thl_cache
  
  !> cache of the retention capacity of the liquid water C(h_l)
  type(qp_cache_str), private :: cl_cache
  
  !> cache of the relative hydraulic conductivity of the liquid water K_r(h_l)
  type(qp_cache_str), private :: kl_cache
  
  !> cache of the freezing temperature T_f(c) [K] (only with the freezing point depression by a solute)
  type(qp_cache_str), private :: tf_cache
  
  !> cache of the derivative of the liquid water pressure head with respect to the solute concentration dh_l/dc
  type(qp_cache_str), private :: dhlc_cache
  
  public :: temp_qp, capacity_l, kl_rel, getval_temp_fr, temp_K, dhl_dc, tr_reg
  
  private :: qp_cache_on, qp_cache_get, qp_cache_put, qp_cache_alloc, dhl_dtf
      
  
  contains
  
    !> .true. if the values in quadpnt can be cached: Gauss point of an element, time level 1 or 2, no domain
    !! decomposition (the subdomain solutions do not update xvect_stamp); allocates the caches on first use
    function qp_cache_on(quadpnt) result(on)
      use typy
      use global_objs
      use globals
      use pde_objs
      
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      logical :: on
      
      integer(kind=ikind) :: ngp
      
      on = .false.
      
      if (quadpnt%type_pnt /= gqnd) RETURN
      
      if (quadpnt%ddlocal) RETURN
      
      ! the domain decomposition methods (1, 2) do not update xvect_stamp in the subdomain solutions
      if (drutes_config%it_method == 1 .or. drutes_config%it_method == 2) RETURN
      
      if (quadpnt%column < 1 .or. quadpnt%column > 2) RETURN
      
      if (.not. allocated(hl_cache%stamp)) then
      
        ngp = ubound(gauss_points%weight,1)
        
        call qp_cache_alloc(hw_cache, ngp)
        
        call qp_cache_alloc(hl_cache, ngp)
        
        call qp_cache_alloc(temp_cache, ngp)
        
        call qp_cache_alloc(thl_cache, ngp)
        
        call qp_cache_alloc(cl_cache, ngp)
        
        call qp_cache_alloc(kl_cache, ngp)
        
        if (frz_salt_ord > 0) then
        
          call qp_cache_alloc(tf_cache, ngp)
          
          call qp_cache_alloc(dhlc_cache, ngp)
          
        end if
        
      end if
      
      if (quadpnt%order < 1 .or. quadpnt%order > ubound(hl_cache%stamp,1)) RETURN
      
      if (quadpnt%element < 1 .or. quadpnt%element > ubound(hl_cache%stamp,2)) RETURN
      
      on = .true.
      
    end function qp_cache_on
    
    
    !> getval of the heat equations (pde(heat_proc)%getval, pde(heat_solid)%getval): the model computes in Kelvin,
    !! the input files and the output files are in degrees Celsius. With quadpnt%preproc = .true. (used by the
    !! postprocessing) the temperature is returned in degrees Celsius, otherwise in Kelvin. The constitutive
    !! functions get the temperature through temp_qp or temp_K, which always return Kelvin (the postprocessing
    !! passes quadpnt%preproc = .true. to them as well).
    function getval_temp_fr(pde_loc, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: temperature [K], or [degrees C] if quadpnt%preproc
      real(kind=rkind) :: val
      
      val = getvalp1(pde_loc, quadpnt)
      
      if (quadpnt%preproc) then
      
        val = val - Tfk
        
      end if
      
    end function getval_temp_fr
    
    
    !> temperature [K] of the heat equation pde_loc in quadpnt, whatever quadpnt%preproc is
    function temp_K(pde_loc, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> integration point
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: temperature [K]
      real(kind=rkind) :: val
      
      type(integpnt_str) :: quadpnt_loc
      
      quadpnt_loc = quadpnt
      
      quadpnt_loc%preproc = .false.
      
      val = pde_loc%getval(quadpnt_loc)
      
    end function temp_K
    
    
    !> allocates a cache for all elements and Gauss points, both time levels, marked as empty
    subroutine qp_cache_alloc(cache, ngp)
      use typy
      use globals
      
      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> number of Gauss points per element
      integer(kind=ikind), intent(in) :: ngp
      
      allocate(cache%stamp(ngp, elements%kolik, 2))
      
      allocate(cache%time(ngp, elements%kolik, 2))
      
      allocate(cache%val(ngp, elements%kolik, 2))
      
      cache%stamp = -1
      
    end subroutine qp_cache_alloc
    
    
    !> temperature [K] in quadpnt, cached in the Gauss points
    function temp_qp(quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: temperature [K]
      real(kind=rkind) :: val
      
      logical :: cached
      
      cached = qp_cache_on(quadpnt)
      
      if (cached) then
      
        if (qp_cache_get(temp_cache, quadpnt, val)) RETURN
        
      end if
      
      val = temp_K(pde(heat_proc), quadpnt)
      
      if (cached) then
      
        call qp_cache_put(temp_cache, quadpnt, val)
        
      end if
      
    end function temp_qp
    
    
    !> retention capacity of the liquid water C(h_l) [m^-1] in quadpnt, cached in the Gauss points
    function capacity_l(layer, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: C(h_l) [m^-1]
      real(kind=rkind) :: val
      
      logical :: cached
      
      cached = qp_cache_on(quadpnt)
      
      if (cached) then
      
        if (qp_cache_get(cl_cache, quadpnt, val)) RETURN
        
      end if
      
      val = vangen_elast_fr(pde(wat), layer, x=(/hl(pde(wat), layer, quadpnt)/))
      
      if (cached) then
      
        call qp_cache_put(cl_cache, quadpnt, val)
        
      end if
      
    end function capacity_l
    
    
    !> relative hydraulic conductivity of the liquid water K_r(h_l) [-] in quadpnt (Mualem), cached in
    !! the Gauss points, the conductivity tensor is K_r Ks
    function kl_rel(layer, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value: K_r(h_l) [-]
      real(kind=rkind) :: val
      
      logical :: cached
      
      cached = qp_cache_on(quadpnt)
      
      if (cached) then
      
        if (qp_cache_get(kl_cache, quadpnt, val)) RETURN
        
      end if
      
      call mualem_fr(pde(wat), layer, x=(/hl(pde(wat), layer, quadpnt)/), scalar = val)
      
      if (cached) then
      
        call qp_cache_put(kl_cache, quadpnt, val)
        
      end if
      
    end function kl_rel
    
    
    !> looks up a cached value, .true. if it is valid for the current solution vector and time
    function qp_cache_get(cache, quadpnt, val) result(found)
      use typy
      use global_objs
      use globals
      use pde_objs
      
      !> cache
      type(qp_cache_str), intent(in) :: cache
      !> Gauss quadrature point structure (checked by qp_cache_on)
      type(integpnt_str), intent(in) :: quadpnt
      !> cached value, set if found
      real(kind=rkind), intent(out) :: val
      !> return value
      logical :: found
      
      found = .false.
      
      if (cache%stamp(quadpnt%order, quadpnt%element, quadpnt%column) /= xvect_stamp) RETURN
      
      if (cache%time(quadpnt%order, quadpnt%element, quadpnt%column) /= time) RETURN
      
      val = cache%val(quadpnt%order, quadpnt%element, quadpnt%column)
      
      found = .true.
      
    end function qp_cache_get
    
    
    !> stores a value in the cache
    subroutine qp_cache_put(cache, quadpnt, val)
      use typy
      use global_objs
      use globals
      use pde_objs
      
      !> cache
      type(qp_cache_str), intent(in out) :: cache
      !> Gauss quadrature point structure (checked by qp_cache_on)
      type(integpnt_str), intent(in) :: quadpnt
      !> value
      real(kind=rkind), intent(in) :: val
      
      cache%stamp(quadpnt%order, quadpnt%element, quadpnt%column) = xvect_stamp
      
      cache%time(quadpnt%order, quadpnt%element, quadpnt%column) = time
      
      cache%val(quadpnt%order, quadpnt%element, quadpnt%column) = val
      
    end subroutine qp_cache_put

    
     function T_fr(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> return value: freezing temperature [K]
      real(kind=rkind):: val
      
      logical :: cached

      
       if (.not. present(quadpnt)) then
        print *, "ERROR: you have not specified integ point "
        print *, "exited from freeze_helper::T_f"
        ERROR stop
      end if
    
      
      select case (freeze_par(layer)%mat_id)
        case (mat_soil)
          if (associated(frz_tfsalt)) then
          
            ! freezing point depression by the solute, drutes.conf/ADE/freeze_solute.conf
            cached = qp_cache_on(quadpnt)
            
            if (cached) then
            
              if (qp_cache_get(tf_cache, quadpnt, val)) RETURN
              
            end if
            
            val = frz_tfsalt(quadpnt)
            
            if (cached) then
            
              call qp_cache_put(tf_cache, quadpnt, val)
              
            end if
            
          else
          
            val = Tfk!*exp(hw_cl(pde(wat), layer, quadpnt)*grav/Lf)
            
          end if
        case (mat_snow)
          val = Tfk
      end select

    end function T_fr
    
    
    !> temperature [K] below which the regularization factor of dh_l/dT is 1: Tr for the freezing temperature
    !! Tfk of pure water, shifted with the freezing temperature T_f of the soil solution (the width Tfk - Tr of the
    !! regularization interval is kept)
    function tr_reg(Tf) result(val)
      use typy
      
      !> freezing temperature [K]
      real(kind=rkind), intent(in) :: Tf
      !> return value [K]
      real(kind=rkind) :: val
      
      if (Tf == Tfk) then
      
        val = Tr
        
      else
      
        val = Tf - (Tfk - Tr)
        
      end if
      
    end function tr_reg
  
     function rho_wat(quadpnt) result(val)
      use typy
      use global_objs

      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> return value:Liquid water density  rho_l [kg/m^3]
      real(kind=rkind):: val
      !>  Temperature T in ºC 
      real(kind=rkind):: Temp_C
      
       if (.not. present(quadpnt)) then
        print *, "ERROR: you have not specified integ point "
        print *, "exited from freeze_helper::rho_l"
        ERROR stop
      end if
    
      Temp_C = temp_qp(quadpnt)-273.15
      val = 1000.0_rkind - 7.37e-3*(Temp_C - 4.0_rkind)**2 + 3.79e-5*(Temp_C -4.0_rkind)**3

    end function rho_wat

      !> switch for freezing condition based on Clapeyron equation 
    function iceswitch(quadpnt) result(sw)
      use typy
      use global_objs
      
      type(integpnt_str), intent(in) :: quadpnt
      logical :: sw
      
      real(kind=rkind) :: Tf
      type(integpnt_str) :: quadpnt_loc
      
      quadpnt_loc = quadpnt
      quadpnt_loc%preproc=.true.
      
      Tf = Tfk
   
      

      if (temp_qp(quadpnt_loc) > Tf) then
      !> melting
        sw = .FALSE.
      else
      !> freezing
        sw = .TRUE.
      end if
          
    end function iceswitch

    !> regularized ice switch at the integration point, see freeze_helper::reg_factor
    function icefac(quadpnt, Tf) result(fac)
      use typy
      use global_objs
      
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in) :: quadpnt
      !> freezing temperature [K]
      real(kind=rkind), intent(in) :: Tf
      !> return value: regularization factor [-]
      real(kind=rkind) :: fac
      
      type(integpnt_str) :: quadpnt_loc
      
      quadpnt_loc = quadpnt
      
      quadpnt_loc%preproc=.true.
      
      fac = reg_factor(temp_qp(quadpnt_loc), Tf)
      
    end function icefac
    
    
    !> regularization factor of the Clausius-Clapeyron derivative dh_l/dT (Bloecher and Kuraz, eq. 31):
    !! 0 for T >= Tf, 1 for T < Tr, and (sin((Tr-T)/(Tr-Tf) pi + pi/2) + 1)/2 for Tr <= T < Tf.
    !! For Tr >= Tf there is no regularization (factor 1 below Tf).
    function reg_factor(T, Tf) result(fac)
      use typy
      
      !> temperature [K]
      real(kind=rkind), intent(in) :: T
      !> freezing temperature [K]
      real(kind=rkind), intent(in) :: Tf
      !> return value: regularization factor [-]
      real(kind=rkind) :: fac
      
      real(kind=rkind) :: pi
      
      real(kind=rkind) :: sin_T
      
      real(kind=rkind) :: Trl
      
      Trl = tr_reg(Tf)
      
      if (T >= Tf) then
        
        fac = 0
        
      else if (T < Trl .or. Trl >= Tf) then
        
        fac = 1
        
      else
        
        pi = 4*atan(1.0_rkind)
        
        sin_T = (Trl - T)/(Trl - Tf)
        
        fac = sin(sin_T*pi + pi/2)/2.0_rkind + 0.5_rkind
        
      end if
      
    end function reg_factor
    
    
    !> integral of the regularized dh_l/dT over (Tlow, Tf), with Tr <= Tlow <= Tf, by the composite
    !! three point Gauss-Legendre rule with a fixed number of subintervals, so that the result is a
    !! smooth function of Tlow (the regularization factor is continuously differentiable)
    function dhldT_integral(Tlow, Tf, over_T) result(val)
      use typy
      
      !> lower bound of the integral [K]
      real(kind=rkind), intent(in) :: Tlow
      !> freezing temperature, the upper bound of the integral [K]
      real(kind=rkind), intent(in) :: Tf
      !> .true.: the integrand is dh_l/dT / T (needed by dh_l/dT_f), default .false.
      logical, intent(in), optional :: over_T
      !> return value: integral of dh_l/dT [m], or of dh_l/dT / T [m.K^-1]
      real(kind=rkind) :: val
      
      real(kind=rkind) :: tq
      
      logical :: divide
      
      !> number of subintervals
      integer(kind=ikind), parameter :: nsub = 8
      
      real(kind=rkind), dimension(3) :: nodes_gl
      
      real(kind=rkind), dimension(3) :: weights_gl
      
      real(kind=rkind) :: width
      
      real(kind=rkind) :: midpoint
      
      integer(kind=ikind) :: i
      
      integer(kind=ikind) :: j
      
      nodes_gl = (/-sqrt(0.6_rkind), 0.0_rkind, sqrt(0.6_rkind)/)
      
      weights_gl = (/5.0_rkind/9.0_rkind, 8.0_rkind/9.0_rkind, 5.0_rkind/9.0_rkind/)
      
      width = (Tf - Tlow)/nsub
      
      divide = .false.
      
      if (present(over_T)) then
      
        divide = over_T
        
      end if
      
      val = 0
      
      do i = 1, nsub
        
        midpoint = Tlow + (i - 0.5_rkind)*width
        
        do j = 1, 3
          
          if (divide) then
          
            tq = midpoint + width/2.0_rkind*nodes_gl(j)
            
            val = val + width/2.0_rkind*weights_gl(j)*dhldT(T = tq, Tf = Tf)/tq
            
          else
          
            val = val + width/2.0_rkind*weights_gl(j)*dhldT(T = midpoint + width/2.0_rkind*nodes_gl(j), Tf = Tf)
            
          end if
          
        end do
        
      end do
      
    end function dhldT_integral
    
    
    !> regularized Clausius-Clapeyron derivative dh_l/dT = fac(T) L_f/(g T) [m/K]
    function dhldT(T, Tf) result(val)
      use typy
      use global_objs
      
      !> temperature [K]
      real(kind=rkind), intent(in) :: T
      !> freezing temperature [K]
      real(kind=rkind), intent(in) :: Tf
      !> return value [m/K]
      real(kind=rkind) :: val
      
      val = reg_factor(T, Tf)*Lf/grav/T
          
    end function dhldT
    
    
    !> derivative of the liquid water pressure head with respect to the freezing temperature dh_l/dT_f [m.K^-1],
    !! with the regularization interval shifted with T_f (freeze_helper::tr_reg): for T < T_f
    !! h_l = h_w - int_T^Tf fac(T_f - s) L_f/(g s) ds, and
    !! dh_l/dT_f = -dh_l/dT + int_max(T,Tr)^Tf fac L_f/(g s^2) ds + L_f/g (1/T - 1/Tr) for T < Tr
    function dhl_dtf(T, Tf) result(val)
      use typy
      
      !> temperature [K]
      real(kind=rkind), intent(in) :: T
      !> freezing temperature [K]
      real(kind=rkind), intent(in) :: Tf
      !> return value [m.K^-1]
      real(kind=rkind) :: val
      
      real(kind=rkind) :: Trl
      
      Trl = tr_reg(Tf)
      
      if (T >= Tf) then
      
        val = 0
        
      else if (Trl >= Tf) then
      
        val = -Lf/grav/Tf
        
      else
      
        val = -dhldT(T, Tf) + dhldT_integral(max(T, Trl), Tf, over_T = .true.)
        
        if (T < Trl) then
        
          val = val + Lf/grav*(1.0_rkind/T - 1.0_rkind/Trl)
          
        end if
        
      end if
      
    end function dhl_dtf
    
    
    !> derivative of the liquid water pressure head with respect to the solute concentration dh_l/dc
    !! [m / concentration unit] = dh_l/dT_f dT_f/dc, zero without the freezing point depression by a solute
    function dhl_dc(layer, quadpnt) result(val)
      use typy
      use global_objs
      use pde_objs
      
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      real(kind=rkind) :: val
      
      logical :: cached
      
      if (.not. associated(frz_dtfsalt_dc) .or. freeze_par(layer)%mat_id /= mat_soil) then
      
        val = 0
        
        RETURN
        
      end if
      
      cached = qp_cache_on(quadpnt)
      
      if (cached) then
      
        if (qp_cache_get(dhlc_cache, quadpnt, val)) RETURN
        
      end if
      
      val = dhl_dtf(temp_qp(quadpnt), T_fr(pde(wat), layer, quadpnt))*frz_dtfsalt_dc(quadpnt)
      
      if (cached) then
      
        call qp_cache_put(dhlc_cache, quadpnt, val)
        
      end if
      
    end function dhl_dc
    
    function rho_icewat(quadpnt) result(rho)

      use typy
      use global_objs
      
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: rho
      
      integer(kind=ikind) :: layer, el
      real(kind=rkind) :: thl, thall, thice
      
      
      if (quadpnt%type_pnt == ndpt ) then
        el = nodes%element(quadpnt%order)%data(1)
      else
        el = quadpnt%element
      end if
      
      layer = elements%material(el)
      
      thl = thetal(pde(wat), layer, quadpnt)
      thall = vangen_fr(pde(wat), layer, quadpnt)
      thice = thall - thl
      rho = (thl * rho_wat(quadpnt) + thice * rho_ice)/thall
       
    end function rho_icewat
    
    function Q_reduction(layer, quadpnt, x) result(val)

      use typy
      use global_objs
      use re_globals
      
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      integer(kind=ikind) :: el
      real(kind=rkind) :: thl, thice, val
      
      if(.not. present(quadpnt)) then
        print*, "Cant estimate Q_reduction without quadpnt"
        print *, "exited from freeze_helper::Q_reduction"
        ERROR STOP
      end if
      select case (frz_model)
        case (frz_lte, frz_ltne)
          thl = thetal(pde(wat), layer, quadpnt)
       case(frz_icene)
          thl = vangen_fr(pde(wat), layer, quadpnt)
       end select 
      thice = thetai(pde(wat), layer, quadpnt)
      !val = thice/(thice+thl*1.09)
      val = thice/(thice+thl-freeze_par(layer)%Thr)      
       
    end function Q_reduction
    
    subroutine Kliquid_temp(pde_loc, layer, quadpnt, x, T, tensor, scalar) 
      use typy
      use global_objs
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind),intent(in), optional    :: T
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return tensor
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      !> relative scalar value of the nonlinear function 
      real(kind=rkind), intent(out), optional                 :: scalar
      real(kind=rkind), dimension(3,3) :: Klh, Klt
      integer(kind=ikind) :: D
      real(kind = rkind) :: h_l
      
      D = drutes_config%dimen

      
      if (present(tensor)) then
        select case (frz_model)
          case (frz_lte, frz_ltne)
            Klt(1:D, 1:D) = kl_rel(layer, quadpnt)*freeze_par(layer)%Ks
          case(frz_icene)
            call mualem_fr(pde(wat), layer, quadpnt, tensor = Klt(1:D, 1:D))
        end select 
        if(qlt_log) then
          Klt(1:D, 1:D) = Klt(1:D, 1:D)!*10**(-Omega*Q_reduction(layer, quadpnt))
        else
          Klt(1:D,1:D)= 0_rkind*Klt(1:D, 1:D)
        end if 
        if (present(quadpnt)) then
          h_l = hl(pde(wat), layer, quadpnt)
          tensor = Klt(1:D, 1:D)*gwt*h_l*surf_tens_deriv(pde(heat_proc), layer, quadpnt)/surf_tens_ref
        else
          print *, "runtime error"
          print *, "exited from Kliquid_temp::freeze_helper"
          ERROR STOP
        end if
      else
         print *, "ERROR! output tensor undefined, exited from Kliquid_temp::freeze_helper"
      end if    

      
    end subroutine Kliquid_temp
    
    
    function surf_tens_deriv(pde_loc, layer, quadpnt, T) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
    
      class(pde_str), intent(in) :: pde_loc
      !> value of the nonlinear function
      real(kind=rkind), intent(in), optional    ::  T
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> return value
      real(kind=rkind)                :: val
    
      real(kind=rkind) :: temp_C
    
      temp_C = temp_qp(quadpnt)-273.15
      if (present(T)) then
        temp_C = T
      end if
      
      val = -0.1425-4.76e-4*temp_C
      
    end function surf_tens_deriv
    
    
    !> pressure head of the liquid (unfrozen) water [m], Clausius-Clapeyron with the regularized dh_l/dT
    !! (Bloecher and Kuraz, eq. 5 and A.1-A.3): h_l = h_w + int_Tf^T fac(T) L_f/(g T) dT, i.e.
    !! h_l = h_w - int_{max(T,Tr)}^Tf dh_l/dT dT + L_f/g ln(T/Tr) for T < Tr
    function hl(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use freeze_globs
      use pde_objs
      
      !> pde object (not used, the water and heat solutions are taken from pde(wat) and pde(heat_proc))
      class(pde_str), intent(in) :: pde_loc
      !> material ID
      integer(kind=ikind), intent(in) :: layer
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      !> not used
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      !> return value: pressure head of the liquid water [m]
      real(kind=rkind) :: val
      
      real(kind=rkind) :: hw
      
      real(kind=rkind) :: temp
      
      real(kind=rkind) :: T_f
      
      real(kind=rkind) :: Trl
      
      type(integpnt_str) :: quadpnt_loc
      
      logical :: cached
      
      cached = .false.
      
      if (present(quadpnt)) then
      
        cached = qp_cache_on(quadpnt)
        
      end if
      
      if (cached) then
      
        if (qp_cache_get(hl_cache, quadpnt, val)) RETURN
        
      end if
      
      quadpnt_loc = quadpnt
      
      quadpnt_loc%preproc=.true.
      
      select case (frz_model)
      
        case (frz_icene)
        
          val = pde(wat)%getval(quadpnt_loc)
          
        case (frz_lte, frz_ltne)
        
          hw = min(pde(wat)%getval(quadpnt_loc), 0.0_rkind)
          
          temp = temp_qp(quadpnt)
          
          T_f = T_fr(pde(wat), layer, quadpnt)
          
          Trl = tr_reg(T_f)
          
          if (temp >= T_f) then
          
            val = hw
            
          else if (Trl >= T_f) then
          
            val = hw + Lf/grav*log(temp/T_f)
            
          else
          
            val = hw - dhldT_integral(max(temp, Trl), T_f)
            
            if (temp < Trl) then
            
              val = val + Lf/grav*log(temp/Trl)
              
            end if
            
          end if
          
          if (isnan(val)) then
          
            print *, "h_l is not a number! from freeze_helper::hl"
            
            print *, "hw", hw
            
            print *, "temp", temp
            
          end if
          
      end select
      
      if (cached) then
      
        call qp_cache_put(hl_cache, quadpnt, val)
        
      end if
      
    end function hl
    
    
    function thetai(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use debug_tools
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: thl, thall, thi_tmp
      
      if(.not. present(quadpnt)) then
        print*, x
        print*, "Quadpnt needed"
        print *, "exited from freeze_helper::thetai"
        ERROR STOP
      end if
      select case (frz_model)
        case (frz_lte, frz_ltne)
            thl = thetal(pde(wat), layer, quadpnt)
            thall = vangen_fr(pde(wat), layer, quadpnt)
            val = thall - thl
        case(frz_icene)
          val = pde(ice)%getval(quadpnt)
      end select
      
      select case (freeze_par(layer)%mat_id)
          case (mat_soil)
            continue
          case (mat_snow)
            continue
      end select
        !val = rho_wat(quadpnt)/rho_ice*val

    end function thetai
    
    
    function thetai_eq(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use debug_tools
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: T, theta_tot, theta_ice, Tf, minice
      real(kind=rkind) :: theta_l,theta_f, cp, th_air

      if(.not. present(quadpnt)) then
        print*, x
        print*, "Quadpnt needed"
        print *, "exited from freeze_helper::thetai"
        ERROR STOP
      end if
      

      
      select case (freeze_par(layer)%mat_id)
        case (mat_soil)
          Tf = T_fr(pde(wat), layer, quadpnt)
          T = temp_qp(quadpnt)
          theta_ice = pde(ice)%getval(quadpnt)
          if(T .LE. Tf) then
            theta_ice = pde(ice)%getval(quadpnt)
            theta_tot = vangen_fr(pde_loc, layer, quadpnt) + theta_ice
            if(theta_tot > thetas(pde_loc, layer, quadpnt)) then
              theta_tot = thetas(pde_loc, layer, quadpnt)
            end if
            val = theta_tot - theta_cl(pde_loc, layer, quadpnt) 
          else 
            val = 0
          end if        
        case (mat_snow)
          Tf = T_fr(pde(wat), layer, quadpnt)
          T = temp_qp(quadpnt)
          theta_ice = pde(ice)%getval(quadpnt)
          theta_l = vangen_fr(pde(wat), layer, quadpnt)
          th_air = thetas(pde_loc, layer, quadpnt)-theta_l
          cp = freeze_par(layer)%Ca*th_air*rho_air 
          cp = cp+ rho_ice*freeze_par(layer)%Ci*theta_ice
          cp = cp+theta_l*freeze_par(layer)%Cl*rho_wat(quadpnt)
          if(T .LE. Tf) then
            !freezing
            theta_f = min(theta_l, cp*(Tf-T)/Lf/rho_wat(quadpnt))
            val = theta_ice + theta_f
          else 
          !melting
            minice = 0_rkind
            val = theta_ice - cp*(T-Tf)/Lf/rho_ice
            val = max(minice, val)      
          end if
       end select
    end function thetai_eq
    
    function thetai_wat_eq(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      use debug_tools
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      type(integpnt_str) :: quadpnt_loc
      real(kind=rkind) :: thi
      
      if(.not. present(quadpnt)) then
        print*, x
        print*, "Quadpnt needed"
        print *, "exited from freeze_helper::thetai"
        ERROR STOP
      end if
       thi = thetai(pde(wat), layer, quadpnt)
       val = thi*rho_ice/rho_wat(quadpnt)

    end function thetai_wat_eq
    
    function thetal(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      
      logical :: cached
      
      cached = qp_cache_on(quadpnt)
      
      if (cached) then
      
        if (qp_cache_get(thl_cache, quadpnt, val)) RETURN
        
      end if

      val = vangen_fr(pde(wat), layer, x=(/hl(pde(wat), layer, quadpnt)/))
      
      if (cached) then
      
        call qp_cache_put(thl_cache, quadpnt, val)
        
      end if
      
    end function thetal

    function hw_cl(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      real(kind=rkind) :: theta_l
      real(kind=rkind) :: theta_ice
      real(kind=rkind) :: T
      real(kind=rkind) :: theta_tot, hw, hcl
      real(kind = rkind) :: ths
      real(kind = rkind) :: minice
      type(integpnt_str) :: quadpnt_loc
      
      quadpnt_loc = quadpnt
      quadpnt_loc%preproc=.true.
      select case (frz_model)
        case (frz_lte, frz_ltne)
          val = pde(wat)%getval(quadpnt_loc)
        case(frz_icene)
		  minice = 0_rkind
		  theta_l = vangen_fr(pde(wat), layer, quadpnt)
		  
		 !if(T < T_fr(pde(wat), layer, quadpnt)) then
			theta_ice = max(pde(ice)%getval(quadpnt),minice)
			theta_tot = theta_l + theta_ice
			ths = thetas(pde(wat), layer, quadpnt)
			if(theta_tot > ths)then
			  theta_tot = ths
			end if
			hw = inverse_vangen_fr(pde(wat), layer, x = (/theta_tot/))
			val =  hw
		!  else 
		!	val = pde(wat)%getval(quadpnt_loc)
		!  end if
      end select 
    end function hw_cl
    
    function theta_cl(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
      real(kind=rkind) :: T, T_f
      real(kind=rkind) :: hcl
      
      
      select case (freeze_par(layer)%mat_id)
        case (mat_soil)
		  T = temp_qp(quadpnt)
		  T_f = T_fr(pde(wat), layer, quadpnt)
		  if(T < T_f) then
			hcl = hw_cl(pde(wat), layer, quadpnt) + Lf/grav*log(T/T_f) 
			val = vangen_fr(pde(wat), layer, x = (/hcl/))
		  else 
			val = vangen_fr(pde(wat), layer, quadpnt)
		  end if
         case (mat_snow)
        val = vangen_fr(pde(wat), layer, quadpnt)
      end select

    end function theta_cl
    
    
    function thetas(pde_loc, layer, quadpnt, x) result(val)
      use typy
      use global_objs
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind), dimension(:), intent(in), optional    :: x
      real(kind=rkind) :: val
    
    
      
      select case (freeze_par(layer)%mat_id)
          case (mat_soil)
            val = freeze_par(layer)%ths
          case (mat_snow)
            select case (frz_model)
              case (frz_lte, frz_ltne)
               val = freeze_par(layer)%ths
              case(frz_icene)
               val = 1-pde(ice)%getval(quadpnt)
               if(val < freeze_par(layer)%Thr) then
                 print*, val
                 val = freeze_par(layer)%Thr
               end if
           end select
      end select
    end function thetas
    
    
    
        !> \brief Van Genuchten relation \f[ \theta = f(pressure) \f]
    !!  \f[ \theta_e = \frac{1}{(1+(\alpha*h)^n)^m} \f]
    !! water content is considered as absolute value not the relative one \n
    !! see \f[ \theta_e = \frac{\theta - \theta_r}{\theta_s-\theta_r} \f]
    !<
    function vangen_fr(pde_loc, layer, quadpnt, x) result(theta)
      use typy
      use re_globals
      use pde_objs
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      !> pressure head
      real(kind=rkind), intent(in), dimension(:), optional :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind) :: h
      !> resulting water content
      real(kind=rkind) :: theta

      real(kind=rkind) :: a,n,m, theta_e, ths
      type(integpnt_str) :: quadpnt_loc
      

!       if (present(quadpnt) .and. present(x)) then
!         print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
!         print *, "exited from freeze_helper::vangen_fr"
!         ERROR stop
!       else if (.not. present(quadpnt) .and. .not. present(x)) then
!         print *, "ERROR: you have not specified either integ point or x value"
!         print *, "exited from freeze_helper::vangen_fr"
!         ERROR stop
!       end if
      if (present(x)) then
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_helper::vangen_fr"
          ERROR STOP
        end if
        h = x(1)
        if (present(quadpnt)) then
          ths = thetas(pde(wat), layer, quadpnt)
        else 
          ths = thetas(pde(wat), layer, x = x)
        end if
      else
        if (present(quadpnt)) then
          quadpnt_loc=quadpnt
          quadpnt_loc%preproc=.true.
          h = pde(wat)%getval(quadpnt_loc)
          ths = thetas(pde(wat), layer, quadpnt)
        else
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_helper::vangen_fr"
          ERROR STOP
        end if
      end if
      

      
      a = freeze_par(layer)%alpha
      a = freeze_par(layer)%alpha
      n = freeze_par(layer)%n
      m = freeze_par(layer)%m
      
      if (h >=0.0_rkind) then
        theta = ths
        RETURN
      else
        theta_e = 1/(1+(a*abs(h))**n)**m
        theta = theta_e*(ths-freeze_par(layer)%Thr)+freeze_par(layer)%Thr
      end if

    end function vangen_fr
    
    
    
        !> \brief so-called retention water capacity, it is a derivative to retention curve function
    !! \f E(h) = C(h) + \frac{\theta(h)}{\theta_s}S_s \f]
    !! where
    !! \f[ C(h) = \left\{ \begin{array}{l l}\frac{m n \alpha  (-h \alpha )^{-1+n}}{\left(1+(-h \alpha )^n\right)^{1+m}}(\theta_s - \theta_r) ,  & \quad \mbox{$\forall$ $h \in (-\infty, 0 )$}\\ 0, & \quad \mbox{$\forall$ $h \in \langle 0, + \infty )$}\\ \end{array} \right. \f]
    !! and 
    !! \f[ \theta(h) = \left\{ \begin{array}{l l} \frac{\theta_s -\theta_r}{(1+(-\alpha h)^n_{vg})^m_{vg}} + \theta_r,  & \quad \mbox{$\forall$ $h \in (-\infty, 0 )$}\\ \theta_S, & \quad \mbox{$\forall$ $h \in \langle 0, + \infty )$}\\ \end{array} \right. \f]
    !<
    function vangen_elast_fr(pde_loc,layer, quadpnt, x) result(E)
      use typy
      use re_globals
      use pde_objs
      use core_tools

      class(pde_str), intent(in) :: pde_loc 
      integer(kind=ikind), intent(in) :: layer
      !> pressure head
      real(kind=rkind), intent(in), dimension(:),  optional :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind) :: h
      !> resulting system elasticity
      real(kind=rkind) :: E

      real(kind=rkind) :: C, a, m, n, tr, ts 
      type(integpnt_str) :: quadpnt_loc  
      real(kind=rkind) :: trsh = 0   
          
      
      if (present(quadpnt) .and. present(x)) then
        print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
        print *, "exited from freeze_helper::vangen_elast_fr"
        ERROR stop
      else if (.not. present(quadpnt) .and. .not. present(x)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from freeze_helper::vangen_elast_fr"
        ERROR stop
      end if
      
      if (present(x)) then
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_helper::vangen_elast_fr"
          ERROR STOP
        end if
        h = x(1)
        if (present(quadpnt)) then
          ts = thetas(pde(wat), layer, quadpnt)
        else 
          ts = thetas(pde(wat), layer, x = x)
        end if
      else
        if (present(quadpnt)) then
          quadpnt_loc=quadpnt
          quadpnt_loc%preproc=.true.
          h = pde(wat)%getval(quadpnt_loc)
          ts = thetas(pde(wat), layer, quadpnt)
        else
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_helper::vangen_elast_fr"
          ERROR STOP
        end if
      end if

      if (h < 0) then
        a = freeze_par(layer)%alpha
        n = freeze_par(layer)%n
        m = freeze_par(layer)%m
        tr = freeze_par(layer)%Thr

        C = a*m*n*(-tr + ts)*(-(a*h))**(-1 + n)*(1 + (-(a*h))**n)**(-1 - m)
      else
        C = 0
      end if

      E = max(C, trsh)
      

    end function vangen_elast_fr
    
    
    
    
    !> \brief Mualem's fucntion for unsaturated hydraulic conductivity with van Genuchten's water content substitution
    !! \f[   K(h) = \left\{ \begin{array}{l l} K_s\frac{\left( 1- (-\alpha h)^{n_{vg}m_{vg}} \left( 1+ (-\alpha h)^{n_{vg}} \right)^{-m_{vg}} \right)^2}{\left(1+(-\alpha h)^{n_{vg}} \right)^{\frac{m_{vg}}{2}}},  &  \mbox{$\forall$  $h \in$ $(-\infty,0)$}\\ K_s,  \mbox{$\forall$   $h \in$ $\langle 0, +\infty)$}\\ \end{array} \right. \f]
    !<
    subroutine mualem_fr(pde_loc, layer, quadpnt,  x, tensor, scalar)
      use typy
      use freeze_globs
      use pde_objs

      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      !> pressure head
      real(kind=rkind), dimension(:), intent(in), optional :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt      
      !> second order tensor of the unsaturated hydraulic conductivity
      real(kind=rkind), dimension(:,:), intent(out), optional :: tensor
      real(kind=rkind) :: h
      !> relative hydraulic conductivity, (scalar value)
      real(kind=rkind), intent(out), optional :: scalar

      real(kind=rkind) :: a,n,m, tmp
      type(integpnt_str) :: quadpnt_loc
        

      if (present(quadpnt) .and. present(x)) then
        print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
        print *, "exited from re_constitutive::mualem"
        ERROR stop
      else if (.not. present(quadpnt) .and. .not. present(x)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from re_constitutive::mualem"
        ERROR stop
      end if
      
      if (present(quadpnt)) then
        quadpnt_loc=quadpnt
        quadpnt_loc%preproc=.true.
        h = pde(wat)%getval(quadpnt_loc)
      else
      	if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from re_constitutive::mualem"
          ERROR STOP
        end if
        h = x(1)
      end if
      
      
      if (h >= 0) then
        tmp = 1
      else
        a = freeze_par(layer)%alpha
        n = freeze_par(layer)%n
        m = freeze_par(layer)%m

        tmp =  (1 - (-(a*h))**(m*n)/(1 + (-(a*h))**n)**m)**2/(1 + (-(a*h))**n)**(m/2.0_rkind)
      end if
	
      if (present(tensor)) then
        tensor = tmp* freeze_par(layer)%Ks
      end if

      if (present(scalar)) then
        scalar = tmp
      end if
    end subroutine mualem_fr
    
    subroutine wat_initcond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use re_constitutive
      use geom_tools
      use debug_tools

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value
      !> elevation head of the node [m]
      real(kind=rkind) :: elev
      
      D = drutes_config%dimen
      select case (freeze_par(1_ikind)%icondtypeRE)
        case("input")
          call map1d2dJ(pde_loc,"drutes.conf/freeze/hini.in", correct_h = .true.)
      end select
      
      D = drutes_config%dimen
      do i=1, elements%kolik
        layer = elements%material(i)
        do j=1, ubound(elements%data,2)
          k = elements%data(i,j)
          l = nodes%edge(k)
          m = pde_loc%permut(k)
          ! elevation head, the same as in getval_retotfr: in 1D the angle is the inclination of the column,
          ! in 2D and 3D anisoangle describes the anisotropy of K and the last coordinate is vertical
          if (D > 1) then
            elev = nodes%data(k,D)
          else
            elev = nodes%data(k,D)*cos(4*atan(1.0_rkind)/180*freeze_par(layer)%anisoangle(1))
          end if
          if (m == 0) then
            call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)
            pde_loc%solution(k) =  value 
          else
            select case (freeze_par(layer)%icondtypeRE)
              case("H_tot")
                pde_loc%solution(k) = freeze_par(layer)%initcond !+ nodes%data(k,1)
              case("hpres")
                pde_loc%solution(k) = freeze_par(layer)%initcond + elev
              case("theta")
                value = inverse_vangen_fr(pde_loc, layer, x=(/freeze_par(layer)%initcond/))
                pde_loc%solution(k) = value + elev
            end select
          end if
        end do   
      end do
      

    end subroutine wat_initcond
    
    subroutine ice_initcond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals
      use re_constitutive
      use geom_tools
      use debug_tools

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value
      
      D = drutes_config%dimen
      select case (freeze_par(1_ikind)%icondtypeIce)
        case("input")
          call map1d2dJ(pde_loc,"drutes.conf/freeze/iceini.in", correct_h = .false.)
      end select
      
      D = drutes_config%dimen
      do i=1, elements%kolik
        layer = elements%material(i)
        do j=1, ubound(elements%data,2)
          k = elements%data(i,j)
          l = nodes%edge(k)
          m = pde_loc%permut(k)
          if (m == 0) then
            call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)
            pde_loc%solution(k) =  value 
          else
            select case (freeze_par(layer)%icondtypeIce)
              case("theta")
                pde_loc%solution(k) = freeze_par(layer)%iceini 
            end select
          end if
        end do   
      end do
     

    end subroutine ice_initcond
    
    subroutine temp_initcond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use heat_globals
      use geom_tools
      use debug_tools
      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value
      
      D = drutes_config%dimen
      select case (freeze_par(1)%icondtype)
        case("input")
          call map1d2dJ(pde_loc,"drutes.conf/freeze/Tini.in", correct_h = .false.)
          
          ! Tini.in is in degrees Celsius, the model computes in Kelvin
          pde_loc%solution = pde_loc%solution + Tfk
        case("value")
          do i=1, elements%kolik
            layer = elements%material(i)
            do j=1, ubound(elements%data,2)
              k = elements%data(i,j)
              l = nodes%edge(k)
              m = pde_loc%permut(k)
              if (m == 0) then
                call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)
                pde_loc%solution(k) = value 
              else
                pde_loc%solution(k) = freeze_par(layer)%Tinit
              end if
            end do   
          end do
      end select
    end subroutine temp_initcond
    
     subroutine temp_s_initcond(pde_loc) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use heat_globals
      use geom_tools
      use debug_tools

      
      class(pde_str), intent(in out) :: pde_loc
      integer(kind=ikind) :: i, j, k,l, m, layer, D
      real(kind=rkind) :: value
      
      D = drutes_config%dimen
      select case (freeze_par(1_ikind)%icondtypeTs)
        case("input")
          call map1d2dJ(pde_loc,"drutes.conf/freeze/Tini_s.in", correct_h = .false.)
          
          ! Tini_s.in is in degrees Celsius, the model computes in Kelvin
          pde_loc%solution = pde_loc%solution + Tfk
        case("value")
          do i=1, elements%kolik
            layer = elements%material(i)
            do j=1, ubound(elements%data,2)
              k = elements%data(i,j)
              l = nodes%edge(k)
              m = pde_loc%permut(k)
              if (m == 0) then
                call pde_loc%bc(l)%value_fnc(pde_loc, i, j, value)
                pde_loc%solution(k) = value 
              else
                pde_loc%solution(k) = freeze_par(layer)%Tinit_s
              end if
            end do   
          end do
      end select
    
      if(.not.air) then
        if(allocated(T_air))then
        else
            allocate(T_air(nodes%kolik))
        end if
        do i=1, elements%kolik
          do j=1, ubound(elements%data,2)
            k = elements%data(i,j)
            T_air(k) = pde_loc%solution(k) 
          end do   
        end do
      end if
    end subroutine temp_s_initcond

    
    !> specific function for Richards equation in H-form (total hydraulic head form), replaces pde_objs::getvalp1 in order to distinguish between H and h 
    function getval_retotfr(pde_loc, quadpnt) result(val)
      use typy
      use pde_objs
      use geom_tools
      use re_globals
      use debug_tools
      
      class(pde_str), intent(in) :: pde_loc
      type(integpnt_str), intent(in) :: quadpnt
      real(kind=rkind) :: val
      
      real(kind=rkind), dimension(3) :: xyz
      integer(kind=ikind) :: D, layer
      logical :: cached
      

           
      if (quadpnt%preproc) then
      
        cached = qp_cache_on(quadpnt)
        
        if (cached) then
        
          if (qp_cache_get(hw_cache, quadpnt, val)) RETURN
          
        end if
      
        D = drutes_config%dimen
             
        call getcoor(quadpnt, xyz(1:D))
        
        if (drutes_config%dimen>1) then
          val = getvalp1(pde_loc, quadpnt) - xyz(D)
        else
          layer = get_layer(quadpnt)
          val = getvalp1(pde_loc, quadpnt) - xyz(D)*cos(4*atan(1.0_rkind)/180*freeze_par(layer)%anisoangle(1))
        end if
        
        if (cached) then
        
          call qp_cache_put(hw_cache, quadpnt, val)
          
        end if
        
        
      else
        val = getvalp1(pde_loc, quadpnt)
      end if
	
      
    end function getval_retotfr
    
        
    function inverse_vangen_fr(pde_loc, layer, quadpnt, x) result(hpress)
      use typy
      use re_globals
      use pde_objs
      use core_tools
      class(pde_str), intent(in) :: pde_loc
      integer(kind=ikind), intent(in) :: layer
      !> water content
      real(kind=rkind), intent(in), dimension(:), optional :: x
      !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
      type(integpnt_str), intent(in), optional :: quadpnt
      real(kind=rkind) :: theta
      !> resulting pressure head
      real(kind=rkind) :: hpress
      
      
      real(kind=rkind) :: a,n,m, ths
      type(integpnt_str) :: quadpnt_loc
      
 

      if (present(quadpnt) .and. present(x)) then
        print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
        print *, "exited from freeze_helper::inverse_vangen_fr"
        ERROR stop
      else if (.not. present(quadpnt) .and. .not. present(x)) then
        print *, "ERROR: you have not specified either integ point or x value"
        print *, "exited from freeze_helper::inverse_vangen_fr"
        ERROR stop
      end if
      
      if (present(quadpnt)) then
        quadpnt_loc=quadpnt
        quadpnt_loc%preproc=.true.
        theta = pde_loc%getval(quadpnt_loc)
        ths = thetas(pde_loc, layer, quadpnt)
      else
        if (ubound(x,1) /=1) then
          print *, "ERROR: van Genuchten function is a function of a single variable h"
          print *, "       your input data has:", ubound(x,1), "variables"
          print *, "exited from freeze_helper::inverse_vangen_fr"
          ERROR STOP
        end if
        theta = x(1)
        ths = freeze_par(layer)%ths
      end if
      
      
      
      a = freeze_par(layer)%alpha
      n = freeze_par(layer)%n
      m = freeze_par(layer)%m
      

      
      if (abs(theta - ths) < epsilon(theta)) then
        hpress = 0
      else
        if (theta >  ths + 10*epsilon(theta)) then
          call write_log("theta is greater then theta_s, exiting")
          print *, "called from freeze_helper::inverse_vangen_fr"
          error stop
        else if (theta < 0) then
          call write_log("theta is negative strange, exiting")
          print *, "called from freeze_helper::inverse_vangen_fr"
          error stop 
        end if
        hpress = ((((ths - freeze_par(layer)%Thr)/(theta-freeze_par(layer)%Thr))**(1.0_rkind/m)-1) &  
        **(1.0_rkind/n))/(-a)
      end if
      
    end function inverse_vangen_fr
    
    
    !> coolant (Robin) boundary condition of the heat equation: inflow hc*(T_ext - T), T_ext from the boundary
    !! value or the time series, hc read after the heat boundary lines (code 3); implicit, integrated by the core on the boundary facets (code 5,
    !! valarray = (alpha, u_ext, q_0), bc%robin set in frz_pointers). It was an explicit flux with T from the
    !! previous time level.
    subroutine freeze_coolant_bc(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals

      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> element ID
      integer(kind=ikind), intent(in)  :: el_id
      !> local node order in the element
      integer(kind=ikind), intent(in)  :: node_order
      !> external temperature T_ext [K] (the core convention for Robin conditions)
      real(kind=rkind), intent(out), optional    :: value
      !> boundary type: 5 = Robin
      integer(kind=ikind), intent(out), optional :: code
      !> Robin values: (1) transfer coefficient [W.m^-2.K^-1], (2) T_ext [K], (3) additional flux 0
      real(kind=rkind), dimension(:), intent(out), optional :: array
      !> boundary points (not used)
      type(bcpts_str), intent(in), optional :: bcpts
     
      integer(kind=ikind) :: edge_id
      
      integer(kind=ikind) :: j
      
      real(kind=rkind) :: T_ext
      
      if (present(code)) then
      
        code = 5
        
      end if
      
      if (present(value) .or. present(array)) then
      
        edge_id = nodes%edge(elements%data(el_id, node_order))
        
        if (pde_loc%bc(edge_id)%file) then
        
          j = bc_series_record(pde_loc%bc(edge_id), time)
          
          T_ext = pde_loc%bc(edge_id)%series(j,2)
          
        else
        
          T_ext = pde_loc%bc(edge_id)%value
          
        end if
        
        if (present(value)) then
        
          value = T_ext
          
        end if
        
        if (present(array)) then
        
          array = 0.0_rkind
          
          array(1) = hc
          
          array(2) = T_ext
          
        end if
        
      end if

    end subroutine freeze_coolant_bc
    
    
    !> coolant (Robin) boundary condition of the heat equation: inflow hcbot*(T_ext - T), T_ext from the boundary
    !! value or the time series, hcbot read after the heat boundary lines (code 42); implicit, integrated by the core on the boundary facets (code 5,
    !! valarray = (alpha, u_ext, q_0), bc%robin set in frz_pointers). It was an explicit flux with T from the
    !! previous time level.
    subroutine freeze_coolant_bc_bot(pde_loc, el_id, node_order, value, code, array, bcpts) 
      use typy
      use globals
      use global_objs
      use pde_objs
      use re_globals

      !> pde object of the heat equation
      class(pde_str), intent(in) :: pde_loc
      !> element ID
      integer(kind=ikind), intent(in)  :: el_id
      !> local node order in the element
      integer(kind=ikind), intent(in)  :: node_order
      !> external temperature T_ext [K] (the core convention for Robin conditions)
      real(kind=rkind), intent(out), optional    :: value
      !> boundary type: 5 = Robin
      integer(kind=ikind), intent(out), optional :: code
      !> Robin values: (1) transfer coefficient [W.m^-2.K^-1], (2) T_ext [K], (3) additional flux 0
      real(kind=rkind), dimension(:), intent(out), optional :: array
      !> boundary points (not used)
      type(bcpts_str), intent(in), optional :: bcpts
     
      integer(kind=ikind) :: edge_id
      
      integer(kind=ikind) :: j
      
      real(kind=rkind) :: T_ext
      
      if (present(code)) then
      
        code = 5
        
      end if
      
      if (present(value) .or. present(array)) then
      
        edge_id = nodes%edge(elements%data(el_id, node_order))
        
        if (pde_loc%bc(edge_id)%file) then
        
          j = bc_series_record(pde_loc%bc(edge_id), time)
          
          T_ext = pde_loc%bc(edge_id)%series(j,2)
          
        else
        
          T_ext = pde_loc%bc(edge_id)%value
          
        end if
        
        if (present(value)) then
        
          value = T_ext
          
        end if
        
        if (present(array)) then
        
          array = 0.0_rkind
          
          array(1) = hcbot
          
          array(2) = T_ext
          
        end if
        
      end if

    end subroutine freeze_coolant_bc_bot
    
end module freeze_helper

module freeze_globs
  use typy
  
  
  type, public :: freeze_sys
    real(kind=rkind) :: alpha, n, m, Thr, Ths, snow_density, diameter 
    real(kind=rkind) :: Cs, Ci, Cl, Ca, Ls, Li, Ll, La
    real(kind=rkind) :: C1, C2, C3, C4, C5, F1, F2, beta

    !> hydraulic conductivity tensor of second order
    real(kind=rkind), dimension(:,:), allocatable :: Ks
    !> diagonal values of the hydraulic conductivity tensor in local system of coordinates
    real(kind=rkind), dimension(:), allocatable   :: Ks_local
    !> angle of the anisothrophy axes with respect to global axes
    real(kind=rkind), dimension(:), allocatable   :: anisoangle
    real(kind=rkind) :: initcond, Tinit, iceini
    real(kind=rkind) :: Tinit_s, Tinit_l
    character(len=5) :: icondtype, icondtypeTs, icondtypeIce
    character(len=5) :: icondtypeRE
    character(len=4) :: material
    !> material as an integer (mat_soil, mat_snow), set by freeze_reader, used in the hot paths instead of material
    integer(kind=ikind) :: mat_id
    real(kind=rkind) :: top, bottom
    real(kind=rkind) :: sinkterm
  end type freeze_sys
  
  type(freeze_sys), dimension(:), allocatable, target, public :: freeze_par

  real(kind=rkind), dimension(:), allocatable, public :: T_air

  !> freeze exchange conductivity
  !> heat transfer coefficients of the coolant boundary conditions 3 (hc) and 42 (hcbot) [W.m^-2.K^-1]
  real(kind=rkind), public :: hc, cumfilt , hcbot
  !> pressure head threshold of the water boundary condition 10 (infiltration_bc2) [m], it shared the variable hc
  !! with the heat transfer coefficient of the coolant condition, which overwrote it
  real(kind=rkind), public :: hc_infilt
  
  !> gravity acceleration [m.s^-2]
  real(kind=rkind), parameter, public :: grav = 9.81
  
  !>latent heat of fusion [J.kg^-1]
  real(kind=rkind), parameter, public :: Lf = 333.7e3
  !real(kind=rkind), parameter, public :: Lf = 0

  !> reference temperature for Clapeyron [K] (defined in RE globals now)
!   real(kind=rkind), parameter, public :: Tref = 273.15

  !> density of water [kg.m^-3]
  !real(kind=rkind), parameter, public :: rho_wat = 980
  
  !> density of ice [kg.m^-3]
  real(kind=rkind), parameter, public :: rho_ice = 910
  
    !> density of soil [kg.m^-3]
  real(kind=rkind), parameter, public :: rho_soil = 2650
  
  !> density of air [kg.m^-3]
  real(kind=rkind), parameter, public :: rho_air = 1.29
  
   !> Gain factor [-]
  real(kind=rkind), parameter, public :: gwt = 7
  
  !> Freezing temperature [-]
  real(kind=rkind), parameter, public :: Tfk = 273.15
  
  !> model variant as an integer, set by freeze_reader from drutes_config%name: the constitutive functions are
  !! evaluated in every quadrature point, and select case on the 256 character long model name was the most
  !! expensive part of the 2D/3D assembly
  integer(kind=ikind), parameter, public :: frz_lte = 1
  integer(kind=ikind), parameter, public :: frz_ltne = 2
  integer(kind=ikind), parameter, public :: frz_icene = 3
  integer(kind=ikind), public :: frz_model = 0

  !> name of the freeze model variant (freeze, LTNE, ICENE): the problem name for the freeze problems, set by
  !! ADE for the transport of a solute in a freezing soil (ADE.conf, coupling with the water flow freeze or LTNE)
  character(len=6), public :: frz_name = ""
  
  !> material identifiers of freeze_sys%mat_id
  integer(kind=ikind), parameter, public :: mat_soil = 1
  integer(kind=ikind), parameter, public :: mat_snow = 2
  
  !> reference temperature of the sensible heat [K], the internal energy is C_p (T - T_ref) - L_f rho_i theta_i:
  !! with T_ref = 0 K the heat capacities of water and ice (c_w /= c_i) would add (c_w - c_i) T rho to the latent heat
  !! of every unit of frozen water (about 565 kJ/kg next to L_f = 334 kJ/kg), see Dall'Amico et al. (2011), eq. 3
  real(kind=rkind), parameter, public :: T_ref = 273.15
    
  !> Thermal conductivity [ W/m/K]
  real(kind=rkind), parameter, public :: thermal_cond = 0.5
  
  !> Reference surface tension at 25 ~deg C g.s^-2
  real(kind=rkind), parameter, public :: surf_tens_ref = 71.89
  
  !> dynamic viscosities of liquid water [Pa s] at 0 deg C
  real(kind=rkind), parameter, public :: ul = 1.787e-3
  
  !> dynamic viscosities of air [Pa s] at 0 deg C
  real(kind=rkind), parameter, public :: ua = 1.729e-5
  
  !> dynamic viscosities of ice [Pa s]
  real(kind=rkind), parameter, public :: ui = 10e12

  !> dynamic viscosities of liquid water [Pa s] at 20 deg C
  real(kind=rkind), parameter, public :: ul_20 = 0.89e-3
 
  !> dynamic visosity parameter, Jones equation
  real(kind=rkind), parameter, public :: ul_a = -3.7188 
  real(kind=rkind), parameter, public :: ul_b =  578.919 	
  real(kind=rkind), parameter, public :: ul_c =  -137.546

  integer, public :: file_freeze

  integer, public :: frz_pnt
  
  logical, public :: clap, fr_rate
  
  logical, public :: qlt_log
      
  logical, public:: air
 !> Impedance factor [-] (see Lundin 1990, tested 2,4,6,8,10)
  real(kind=rkind), public :: Omega

  real(kind=rkind), public :: beta_freeze, beta_melt
  
  real(kind=rkind), public :: fac_scale, fac_add
  
  real(kind=rkind), public :: Tr
  integer(kind = ikind), public :: wat, heat_proc, ice, heat_solid
  
  
  !> freezing temperature [K] of the soil solution, or its derivative with respect to the solute concentration
  !! [K / concentration unit], in the integration point
  abstract interface
    function frz_tf_fnc(quadpnt) result(val)
      use typy
      use global_objs
      
      !> Gauss quadrature point structure, quadpnt%column selects the time level
      type(integpnt_str), intent(in) :: quadpnt
      !> return value
      real(kind=rkind) :: val
      
    end function frz_tf_fnc
  end interface
  
  !> freezing point depression by a solute (ADE coupled with freeze or LTNE, drutes.conf/ADE/freeze_solute.conf):
  !! freezing temperature T_f(c) [K], set by the ADE model; not associated: T_f = Tfk
  procedure(frz_tf_fnc), pointer, public :: frz_tfsalt => null()
  
  !> derivative dT_f/dc of the freezing temperature [K / concentration unit], set together with frz_tfsalt
  procedure(frz_tf_fnc), pointer, public :: frz_dtfsalt_dc => null()
  
  !> process number of the solute that depresses the freezing point (0: no solute effect)
  integer(kind=ikind), public :: frz_salt_ord = 0
  
  !> process number of the solute of the density dependent flow, rho = rho_0 (1 + eta c) (0: no density effect)
  integer(kind=ikind), public :: frz_dens_ord = 0
  
  !> density coefficient eta [1 / concentration unit] of the density dependent flow (ADE.conf)
  real(kind=rkind), public :: frz_dens_eta = 0

end module freeze_globs

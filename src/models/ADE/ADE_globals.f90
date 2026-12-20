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

!> \file ADE_globals.f90
!! \brief Global bvariables for ADE problems.
!<


module ade_globals
  use typy
  use pde_objs, only: vector_fnc, scalar_fnc
  
  !> parameters of sorption model
  type, public :: sorption_str
    logical :: kinetic=.false.
    !> name="freu" - Freundlich isoterm, "langmu" - Langmuir isoterm
    character(len=6) :: name
    real(kind=rkind) :: adsorb
    real(kind=rkind) :: desorb
    !>the third parameter in sorption model -- either n exponent in Freundlich or csmax in Langmuir
    real(kind=rkind) :: third
    !> bulk density
    real(kind=rkind) :: bd
    !> ratio  of solid media, if single solid medium ratio=1, if more solid media the sum between sorption(:)%ratio has to be equal 1.0
    real(kind=rkind) :: ratio 
    real(kind=rkind) :: csinit
  end type sorption_str


  !> ADE solute/material parameters array
  !<
  type, public :: soluteXsoil
    real(kind=rkind) :: difmol
    real(kind=rkind), dimension(:), allocatable :: diff_loc
    real(kind=rkind) :: anisoangle
    real(kind=rkind), dimension(:,:), allocatable :: diff
    real(kind=rkind), dimension(:), allocatable :: orders, lambda 
    real(kind=rkind), dimension(3) :: convection
    real(kind=rkind) :: water_cont
    character(len=2) :: icondtype
    real(kind=rkind) :: cmax
    real(kind=rkind) :: cinit
  end type soluteXsoil


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!--contaminant.conf variables--!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> structure of solute parameters
  type(soluteXsoil), dimension(:), allocatable, public :: adepar
  
  !> structure of sorption parameters and solid medium parameters, the layers are defined in lines, if solid medium scattered into different media, then use solumns
  type(sorption_str), dimension(:,:), allocatable, public :: sorption

  !> type of used sorption isotherm
  !! 0 - linear
  !! 1 - Friedrich exponential
  !! 2 - Langmuir
  !<
  integer(kind=ikind), public :: isotherm
  
  logical, public :: use_richards

  !> process number of the solute in the liquid phase: 1 for a prescribed convection, 2 when coupled with the
  !! Richards equation (process 1); the kinetic sorption processes follow, adepos+1, ..., adepos+no_solids
  integer(kind=ikind), public :: adepos = 1

  !> boundary type: prescribed total solute inflow J [M L^-2 T^-1] (Robin/Cauchy condition on the total flux
  !! q c - theta D grad c, see ADE_fnc::ADE_robin)
  integer(kind=ikind), parameter, public :: ade_solflux_code = 21

  !> boundary type: concentration c_in of the inflowing water, total solute inflow q_in c_in (Robin/Cauchy
  !! condition, see ADE_fnc::ADE_robin)
  integer(kind=ikind), parameter, public :: ade_cin_code = 22
  
  !> water flow model coupled with the transport: "none" (convection in ADE.conf), "RE" (Richards equation),
  !! "REevap" (Richards equation with vapor, heat transport and evaporation, Noborio et al. (1996) solute effects)
  character(len=6), public :: ade_flow = "none"
  !> .true. for the conservative form of the transport equation (coupled with REevap): d(theta c)/dt + div(q c) =
  !! div(theta D grad c), the natural boundary condition is then the total solute flux
  logical, public :: ade_conservative = .false.
  !> liquid water flux transporting the solute if it differs from the flux of process 1 (REevap: liquid without vapor)
  procedure(vector_fnc), pointer, public :: ade_liqflux => null()

  !> volumetric content of the liquid water of the flow model, if not associated pde(1)%mass(1) (RE, REevap);
  !! freeze: the unfrozen water content theta_l, a function of the water and heat solutions
  procedure(scalar_fnc), pointer, public :: ade_thetafnc => null()

  !> process number of the water flow equation, the first argument of ade_thetafnc
  integer(kind=ikind), public :: ade_watpos = 1

  !> saturated water content for each layer, used for the mass of the solid phases (kinetic sorption), if not
  !! allocated vgset(:)%ths of the Richards equation
  real(kind=rkind), dimension(:), allocatable, public :: ade_ths
  !> boundary type of the Richards equation: hydrostatic saline water, H = z_sea + eta c_sea (z_sea - z), the
  !! value in the boundary file is z_sea (density dependent flow)
  integer(kind=ikind), parameter, public :: re_saline_code = 11
  integer(kind=ikind) :: no_solids
  
  logical, public :: kinsorb
  
  logical, public :: use_sorption
  
  integer, public :: file_contaminant
  
end module ade_globals

module lsconstitutive

  use ncboundary, only: active_node_element
  use nchydroflow, only: hydro_value

contains

  subroutine ncflux(pde_loc, layer, quadpnt, x, grad, flux, flux_length)

    use typy
    use global_objs
    use pde_objs
    use geom_tools
    use ncglobvars, only: ncfluxdata

    class(pde_str), intent(in) :: pde_loc
    integer(kind=ikind), intent(in)                          :: layer
    type(integpnt_str), intent(in), optional :: quadpnt
    real(kind=rkind), intent(in), dimension(:), optional                   :: x
    !> this value is optional, because it is required by the vector_fnc procedure pointer global definition
    real(kind=rkind), dimension(:), intent(in), optional     :: grad
    real(kind=rkind), dimension(:), intent(out), optional    :: flux
    real(kind=rkind), intent(out), optional                  :: flux_length

    real(kind=rkind), dimension(2) :: xy, q
    real(kind=rkind) :: h, divq
    integer(kind=ikind) :: el

    el = hydraulic_element(quadpnt)
    q = 0.0_rkind

    if (ncfluxdata%activeel(el)) then

      call getcoor(quadpnt, xy)
      call hydro_value(int(el), xy, q, h, divq)

    end if

    if (present(flux)) flux = q
    if (present(flux_length)) flux_length = norm2(q)

  end subroutine ncflux

  function hydraulic_element(point) result(el)

    use typy, only: ikind
    use global_objs, only: integpnt_str
    type(integpnt_str), intent(in), optional :: point
    integer(kind=ikind) :: el

    if (.not. present(point)) error stop 'ADEnc hydraulic coefficients require an integration point'

    select case (point%type_pnt)

    case ('gqnd', 'obpt')

      el = point%element

    case ('ndpt')

      el = active_node_element(point%order)

    case default

      error stop 'Unsupported ADEnc hydraulic integration point type'

    end select

  end function hydraulic_element

  subroutine ADEls_convection(pde_loc, layer, quadpnt, x, vector_in, vector_out, scalar)

    use typy
    use global_objs
    use pde_objs
    use ADE_globals
    class(pde_str), intent(in) :: pde_loc
    !> value of the nonlinear function
    real(kind=rkind), dimension(:), intent(in), optional    :: x
    !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
    type(integpnt_str), intent(in), optional :: quadpnt
    !> material ID
    integer(kind=ikind), intent(in) :: layer
    !> input vector
    real(kind=rkind), dimension(:), intent(in), optional  :: vector_in
    !> output vector
    real(kind=rkind), dimension(:), intent(out), optional :: vector_out
    !> relative scalar value of the nonlinear function
    real(kind=rkind), intent(out), optional               :: scalar

    if (present(vector_out)) then

      call pde(1)%flux(layer, quadpnt, vector_out=vector_out)

    end if

    if (present(scalar)) then

      call pde(1)%flux(layer, quadpnt, scalar=scalar)

    end if

  end subroutine ADEls_convection

  ! First-order loss of suspended inventory H*C. FEM supplies the factor C.
  function ADEls_deposition(pde_loc, layer, quadpnt, x) result(val)

    use typy
    use pde_objs
    use ncglobvars, only: adencpar, ncfluxdata
    class(pde_str), intent(in) :: pde_loc
    integer(kind=ikind), intent(in) :: layer
    type(integpnt_str), optional, intent(in) :: quadpnt
    real(kind=rkind), dimension(:), optional, intent(in) :: x
    real(kind=rkind) :: val
    integer(kind=ikind) :: el

    if (quadpnt%type_pnt == 'ndpt') then

      el = active_node_element(quadpnt%order)

    else

      el = quadpnt%element

    end if

    val = 0.0_rkind
    if (ncfluxdata%activeel(el)) then

      val = -adencpar(layer)%k_dep * pde_loc%pde_fnc(1)%elasticity(pde_loc, layer, quadpnt, x)

    end if

  end function ADEls_deposition

  function ADEls_tder_coef(pde_loc, layer, quadpnt, x) result(val)

    use typy
    use global_objs
    use pde_objs
    use ncglobvars, only: ncfluxdata
    use geom_tools

    class(pde_str), intent(in) :: pde_loc
    !> value of the nonlinear function
    real(kind=rkind), dimension(:), intent(in), optional    :: x
    !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
    type(integpnt_str), intent(in), optional :: quadpnt
    !> material ID
    integer(kind=ikind), intent(in) :: layer
    !> return value
    real(kind=rkind)                :: val

    real(kind=rkind), dimension(2) :: xy, q
    real(kind=rkind) :: divq
    integer(kind=ikind) :: el

    el = hydraulic_element(quadpnt)
    val = 1.0_rkind

    if (ncfluxdata%activeel(el)) then

      call getcoor(quadpnt, xy)
      call hydro_value(int(el), xy, q, val, divq)

    end if

  end function ADEls_tder_coef

  function ADEls_mass(pde_loc, layer, quadpnt, x) result(val)

    use typy
    use global_objs
    use pde_objs

    class(pde_str), intent(in) :: pde_loc
    !> value of the nonlinear function
    real(kind=rkind), dimension(:), intent(in), optional    :: x
    !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
    type(integpnt_str), intent(in), optional :: quadpnt
    !> material ID
    integer(kind=ikind), intent(in) :: layer
    !> return value
    real(kind=rkind)                :: val

    if (quadpnt%type_pnt == 'ndpt') then

      ! nodal inventory density: c_j times the basis-weighted mean depth of node j, so that the P1
      ! interpolant of the output integrates to the audited inventory sum_j (int H phi_j) c_j
      val = pde(1)%getval(quadpnt)*nodal_storage(pde_loc, quadpnt)

    else

      val = pde(1)%getval(quadpnt)*ADEls_tder_coef(pde_loc, layer, quadpnt, x)

    end if

  end function ADEls_mass

  !> Basis-weighted mean storage depth of a node over the active elements,
  !! H_j = int H phi_j / int phi_j, with H at the Gauss points as in the assembly and the inventory audit
  !! (LSdepth_old = depth of the last accepted step when the conservative storage is active).
  !! Nodes without an active element get 0 (no inventory). Recomputed when the time changes.
  function nodal_storage(pde_loc, quadpnt) result(val)

    use typy
    use globals, only: nodes, elements, gauss_points, base_fnc, time
    use global_objs
    use pde_objs
    use ncglobvars, only: ncfluxdata, LSdepth_old, LSstep_active

    class(pde_str), intent(in) :: pde_loc
    type(integpnt_str), intent(in) :: quadpnt
    real(kind=rkind) :: val

    real(kind=rkind), dimension(:), allocatable, save :: hnode, wnode
    real(kind=rkind), save :: htime = -huge(1.0_rkind)
    integer(kind=ikind), save :: hcolumn = -1
    type(integpnt_str) :: point
    real(kind=rkind) :: w, h
    integer(kind=ikind) :: el, g
    logical :: stored

    if (.not. allocated(hnode) .or. time /= htime .or. quadpnt%column /= hcolumn) then

      if (.not. allocated(hnode)) allocate (hnode(nodes%kolik), wnode(nodes%kolik))
      hnode = 0
      wnode = 0
      stored = allocated(LSdepth_old) .and. .not. LSstep_active
      point%type_pnt = 'gqnd'
      point%column = quadpnt%column

      do el = 1, elements%kolik

        if (.not. ncfluxdata%activeel(el)) cycle
        point%element = el

        do g = 1, size(gauss_points%weight)

          w = elements%areas(el)*gauss_points%weight(g)/gauss_points%area
          if (stored) then
            h = LSdepth_old(g, el)
          else
            point%order = g
            h = ADEls_tder_coef(pde_loc, elements%material(el), point)
          end if
          hnode(elements%data(el, :)) = hnode(elements%data(el, :)) + w*h*base_fnc(:, g)
          wnode(elements%data(el, :)) = wnode(elements%data(el, :)) + w*base_fnc(:, g)

        end do

      end do

      where (wnode > 0)
        hnode = hnode/wnode
      end where
      htime = time
      hcolumn = quadpnt%column

    end if

    val = hnode(quadpnt%order)

  end function nodal_storage

  subroutine ADEls_icond(pde_loc)

    use typy
    use globals
    use global_objs
    use pde_objs
    use ncglobvars

    class(pde_str), intent(in out) :: pde_loc
    integer(kind=ikind) :: i, j, k, l, m, layer, D
    real(kind=rkind) :: value

    pde_loc%solution(:) = cinit_ls

  end subroutine ADEls_icond

  subroutine ADEls_dirichlet(pde_loc, el_id, node_order, value, code, array, bcpts)

    use typy
    use global_objs
    use pde_objs
    use ncglobvars, only: adenc_coefficient_time
    use ncconservative, only: adenc_boundary_value
    class(pde_str), intent(in) :: pde_loc
    integer(kind=ikind), intent(in)  :: el_id, node_order
    real(kind=rkind), intent(out), optional    :: value
    integer(kind=ikind), intent(out), optional :: code
    !> unused for this model (implementation for Robin boundary)
    real(kind=rkind), dimension(:), intent(out), optional :: array
    type(bcpts_str), intent(in), optional :: bcpts

    if (present(value)) value = adenc_boundary_value(pde_loc, el_id, node_order, adenc_coefficient_time())
    if (present(code)) code = 1

  end subroutine ADEls_dirichlet

  subroutine ADElsdisp(pde_loc, layer, quadpnt, x, tensor, scalar)

    use typy
    use global_objs
    use pde_objs
    use globals
    use ADE_globals
    use re_globals
    use debug_tools
    use ncglobvars
    use ncdispersion, only: ls_dispersion_tensor

    class(pde_str), intent(in) :: pde_loc
    !> value of the nonlinear function
    real(kind=rkind), dimension(:), intent(in), optional    :: x
    !> Gauss quadrature point structure (element number and rank of Gauss quadrature point)
    type(integpnt_str), intent(in), optional :: quadpnt
    !> material ID
    integer(kind=ikind), intent(in) :: layer
    !> return tensor
    real(kind=rkind), dimension(:, :), intent(out), optional :: tensor
    !> relative scalar value of the nonlinear function
    real(kind=rkind), intent(out), optional                 :: scalar

    integer(kind=ikind) :: D
    real(kind=rkind), dimension(2) :: qvector

    if (present(quadpnt) .and. present(x)) then

      print *, "ERROR: the function can be called either with integ point or x value definition, not both of them"
      print *, "exited from lsconstitutive::ADElsdisp"
      ERROR stop

    else if (.not. present(quadpnt) .and. .not. present(x)) then

      print *, "ERROR: you have not specified either integ point or x value"
      print *, "exited from lsconstitutive::ADElsdisp"
      ERROR stop

    end if

    D = drutes_config%dimen

    if (D /= 2) then

      error stop "ADEnc dispersion requires two dimensions"

    end if

    if (.not. present(quadpnt)) then

      error stop "ADEnc dispersion requires an integration point"

    end if

    call pde(1)%flux(layer, quadpnt, vector_out=qvector)

    if (present(tensor)) then

      call ls_dispersion_tensor(qvector, adencpar(layer)%alpha_l, adencpar(layer)%alpha_t, tensor)

    end if

    if (present(scalar)) then

      ! Scalar interface reports the longitudinal coefficient, not the tensor.
      scalar = adencpar(layer)%alpha_l*norm2(qvector)

    end if

  end subroutine ADElsdisp


  !> pointwise coefficients for femtools/stabilization.f90: lateral load, optional RT0
  !! reconstructed discharge with its divergence, and the old depth in the conservative form
  subroutine adenc_stab_point(pde_loc, el_id, gpt, point, q, capacity, source, divq, divtensor, cap_old, has_old)

    use typy
    use global_objs
    use globals, only: elements
    use pde_objs
    use geom_tools, only: getcoor
    use ncglobvars, only: adencpar, LSconservative, LSdepth_old
    use nchydroflow, only: LShydro, hydro_sources
    use ncdispersion, only: rt0_dispersion_divergence

    class(pde_str), intent(in) :: pde_loc
    integer(kind=ikind), intent(in) :: el_id, gpt
    type(integpnt_str), intent(in) :: point
    real(kind=rkind), dimension(:), intent(in out) :: q
    real(kind=rkind), intent(in out) :: capacity, source, divq
    real(kind=rkind), dimension(:), intent(in out) :: divtensor
    real(kind=rkind), intent(out) :: cap_old
    logical, intent(out) :: has_old
    real(kind=rkind) :: lateral_water, lateral_load
    real(kind=rkind), dimension(2) :: xy
    integer(kind=ikind) :: layer

    call hydro_sources(int(el_id), lateral_water, lateral_load)
    source = source + lateral_load

    if (LShydro) then
      layer = elements%material(el_id)
      call getcoor(point, xy)
      call hydro_value(int(el_id), xy, q, capacity, divq)
      divtensor = rt0_dispersion_divergence(q, divq, adencpar(layer)%alpha_l, adencpar(layer)%alpha_t)
    end if

    has_old = LSconservative
    if (has_old) then
      cap_old = LSdepth_old(gpt, el_id)
    else
      cap_old = capacity
    end if

  end subroutine adenc_stab_point

end module lsconstitutive

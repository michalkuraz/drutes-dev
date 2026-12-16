! ADEnc inventory and discrete boundary reactions from UNSCALED local equations.

module ncbalance

  use typy
  implicit none
  private
  public :: balance_capture, balance_finish, balance_reset
  real(kind=rkind), dimension(:, :, :), allocatable :: matrices
  real(kind=rkind), dimension(:, :), allocatable :: rhs
  real(kind=rkind), dimension(:, :, :), allocatable :: boundary
  real(kind=rkind), dimension(:), allocatable :: old_inventory
  real(kind=rkind), dimension(:, :), allocatable :: new_weights
  real(kind=rkind), dimension(:), allocatable :: source_amount
  logical, dimension(:), allocatable :: seen
  real(kind=rkind), public :: balance_error = 0, balance_mass = 0, balance_free_residual = 0
  !> signed sum of the free-node residuals of the step (inexact linear solve); step_error equals it up to round-off
  real(kind=rkind), public :: balance_free_residual_sum = 0
  real(kind=rkind) :: initial_mass = 0, cum_in = 0, cum_out = 0, cum_source = 0
  real(kind=rkind) :: cum_deposited = 0
  integer(kind=ikind) :: output_unit = 0
  logical :: started = .false.

contains

  subroutine balance_reset()

    if (output_unit /= 0) then

      close (output_unit)

    end if

    output_unit = 0
    started = .false.
    cum_in = 0
    cum_out = 0
    cum_source = 0
    cum_deposited = 0
    balance_error = 0
    balance_mass = 0
    balance_free_residual = 0
    balance_free_residual_sum = 0

    if (allocated(seen)) then

      deallocate (seen, matrices, rhs, boundary, old_inventory, new_weights, source_amount)

    end if


  end subroutine

  subroutine balance_capture(el, oldcap, newcap, open_matrix, source)

    use globals, only: elements, stiff_mat, cap_mat, bside, elnode_prev
    integer(kind=ikind), intent(in) :: el
    real(kind=rkind), dimension(3, 3), intent(in) :: oldcap
    real(kind=rkind), dimension(3, 3), intent(in) :: newcap
    real(kind=rkind), dimension(3, 3), intent(in) :: open_matrix
    real(kind=rkind), intent(in) :: source

    if (.not. allocated(seen)) then

      allocate (seen(elements%kolik), matrices(3, 3, elements%kolik), rhs(3, elements%kolik), &
                boundary(3, 3, elements%kolik), old_inventory(elements%kolik), new_weights(3, elements%kolik), &
                source_amount(elements%kolik))
      seen = .false.

    end if

    ! Replaced on every Picard assembly, never accumulated over iterations.
    matrices(:, :, el) = stiff_mat + cap_mat
    rhs(:, el) = bside
    boundary(:, :, el) = open_matrix
    old_inventory(el) = -sum(matmul(oldcap, elnode_prev))
    new_weights(:, el) = -sum(newcap, dim=1)
    source_amount(el) = source
    seen(el) = .true.

  end subroutine

  subroutine balance_finish(pde_loc, accepted, t, dt)

    use pde_objs, only: pde_str, pde_common
    use globals, only: elements, nodes
    use ncglobvars, only: ncfluxdata, adencpar
    class(pde_str), intent(in) :: pde_loc
    logical, intent(in) :: accepted
    real(kind=rkind), intent(in) :: t, dt
    real(kind=rkind), dimension(3) :: c
    real(kind=rkind), dimension(3) :: residual
    real(kind=rkind) :: oldmass
    real(kind=rkind) :: net
    real(kind=rkind) :: source
    real(kind=rkind) :: step_in
    real(kind=rkind) :: step_out
    real(kind=rkind) :: deposited, step_error, element_mass
    logical :: report_deposition
    real(kind=rkind) :: negative
    real(kind=rkind) :: scale
    real(kind=rkind) :: flux
    real(kind=rkind), dimension(:), allocatable :: reaction, openout
    real(kind=rkind), dimension(3) :: opennd
    integer(kind=ikind) :: el, j, node, k
    integer(kind=ikind) :: ierr

    if (.not. accepted) then

      if (allocated(seen)) then

        seen = .false.

      end if

      return

    end if

    if (.not. allocated(seen)) then

      error stop 'No ADEnc balance assembly captured'

    end if

    if (any(ncfluxdata%activeel .and. .not. seen)) then

      error stop 'Incomplete ADEnc balance assembly'

    end if

    allocate (reaction(nodes%kolik), openout(nodes%kolik))
    reaction = 0
    openout = 0
    balance_mass = 0
    oldmass = 0
    deposited = 0
    report_deposition = any(adencpar%k_dep > 0.0_rkind)
    source = 0
    net = 0
    negative = 0
    balance_free_residual = 0
    balance_free_residual_sum = 0

    do el = 1, elements%kolik

      if (.not. ncfluxdata%activeel(el)) then

        cycle

      end if


      do j = 1, 3

        node = elements%data(el, j)
        k = pde_loc%permut(node)

        if (k > 0) then

          c(j) = pde_common%xvect(k, 3)

        else if (associated(pde_loc%boundary_history)) then

          c(j) = pde_loc%boundary_history(el, j, 3_ikind)

        else

          call pde_loc%bc(nodes%edge(node))%value_fnc(pde_loc, el, j, c(j))

        end if

      end do

      element_mass = dot_product(new_weights(:, el), c)
      balance_mass = balance_mass + element_mass
      ! Same implicit H*C inventory and local rate as the assembled reaction.
      deposited = deposited + dt*adencpar(elements%material(el))%k_dep*element_mass
      negative = negative + dot_product(new_weights(:, el), max(-c, 0.0_rkind))
      oldmass = oldmass + old_inventory(el)
      source = source + source_amount(el)
      opennd = matmul(boundary(:, :, el), c)
      net = net - sum(opennd) ! outward amount over this step
      openout(elements%data(el, :)) = openout(elements%data(el, :)) - opennd
      residual = matmul(matrices(:, :, el), c) - rhs(:, el)

      do j = 1, 3

        node = elements%data(el, j)
        reaction(node) = reaction(node) + residual(j)

      end do

    end do

    step_in = max(-net, 0.0_rkind)
    step_out = max(net, 0.0_rkind)

    do node = 1, nodes%kolik

      if (pde_loc%permut(node) > 0) then

        balance_free_residual = max(balance_free_residual, abs(reaction(node)))
        balance_free_residual_sum = balance_free_residual_sum + reaction(node)

      else

        ! Negative equation convention: reaction = dt * outward Dirichlet flux.
        flux = reaction(node)
        step_in = step_in + max(-flux, 0.0_rkind)
        step_out = step_out + max(flux, 0.0_rkind)

      end if

    end do

    call store_boundary_fluxes(pde_loc, reaction, openout, dt)

    if (.not. started) then

      initial_mass = oldmass
      open (newunit=output_unit, file='out/adenc_mass_balance.csv', status='replace', action='write', iostat=ierr)

      if (ierr /= 0) then

        error stop 'Cannot open ADEnc mass balance output'

      end if

      write (output_unit, '(a)', advance='no') 'time_s,dt_s,inventory,initial_inventory,cumulative_in,cumulative_out,'// &
        'cumulative_source,error,relative_error,step_error,free_residual,negative_nodal_inventory'
      if (report_deposition) then

        write (output_unit, '(a)', advance='no') ',step_deposited,cumulative_deposited'

      end if
      ! last column, so that the positions of the columns above stay unchanged
      write (output_unit, '(a)', advance='no') ',free_residual_sum'
      write (output_unit, '()')
      started = .true.

    end if

    cum_in = cum_in + step_in
    cum_out = cum_out + step_out
    cum_source = cum_source + source
    cum_deposited = cum_deposited + deposited
    balance_error = balance_mass - initial_mass - cum_in + cum_out - cum_source + cum_deposited
    step_error = balance_mass - oldmass - step_in + step_out - source + deposited
    scale = max(abs(initial_mass) + cum_in + abs(cum_source), tiny(1.0_rkind))
    write (output_unit, '(*(es24.16,:,","))', advance='no') t + dt, dt, balance_mass, initial_mass, cum_in, cum_out, cum_source, &
      balance_error, balance_error/scale, step_error, &
      balance_free_residual, negative
    if (report_deposition) then

      write (output_unit, '(2(",",es24.16))', advance='no') deposited, cum_deposited

    end if
    write (output_unit, '(",",es24.16)', advance='no') balance_free_residual_sum
    write (output_unit, '()')
    flush (output_unit)
    seen = .false.

  end subroutine

  !> Boundary fluxes for the global boundary flux output (postpro::write_bcfluxes): the outward amount of each
  !! node over the step (Dirichlet reaction + open-edge outflow) divided by dt, summed per node boundary ID.
  !! Sign as in the .flux files: negative = inflow. Amounts at nodes without a boundary ID (open edges outside
  !! the port IDs) are reported once per run in the log, they stay in the inventory audit.
  subroutine store_boundary_fluxes(pde_loc, reaction, openout, dt)

    use pde_objs, only: pde_str
    use globals, only: nodes, bcfluxes, bcid_flux, solve_bcfluxes
    use core_tools, only: write_log
    class(pde_str), intent(in) :: pde_loc
    real(kind=rkind), dimension(:), intent(in) :: reaction, openout
    real(kind=rkind), intent(in) :: dt
    integer(kind=ikind) :: node, id, lo, hi
    real(kind=rkind) :: amount, unassigned
    logical, save :: warned = .false.
    character(len=256) :: msg

    if (.not. solve_bcfluxes) return
    if (.not. allocated(bcfluxes)) return

    lo = lbound(bcfluxes, 1)
    hi = ubound(bcfluxes, 1)

    if (allocated(bcid_flux)) then
      if (lbound(bcid_flux, 1) /= lo .or. ubound(bcid_flux, 1) /= hi) deallocate (bcid_flux)
    end if
    if (.not. allocated(bcid_flux)) allocate (bcid_flux(lo:hi, 1))

    bcid_flux = 0
    unassigned = 0

    do node = 1, nodes%kolik

      amount = openout(node)
      if (pde_loc%permut(node) <= 0) amount = amount + reaction(node)
      if (amount == 0) cycle

      id = nodes%edge(node)
      if (id >= lo .and. id <= hi) then
        bcid_flux(id, 1) = bcid_flux(id, 1) + amount/dt
      else
        unassigned = unassigned + amount/dt
      end if

    end do

    if (unassigned /= 0 .and. .not. warned) then
      write (msg, '(a,es12.4,a)') 'ADEnc boundary fluxes: open edges without a boundary ID carry flux (first step', &
        unassigned, ' amount/s); not in the *.flux files, included in cumulative_out of adenc_mass_balance.csv'
      call write_log(trim(msg))
      warned = .true.
    end if

  end subroutine store_boundary_fluxes

end module

! Active-domain edge topology and conservative ADEnc outlet fluxes.

module ncboundary

  use typy
  implicit none
  private
  public :: read_adenc_banks, prepare_adenc_banks
  public :: active_node_element
  public :: adenc_open_element

contains

  subroutine read_adenc_banks(enabled)

    use ncglobvars, only: LSbank_noflow
    use globals, only: drutes_config
    use ncconfig, only: open_transport_config
    use core_tools, only: write_log
    logical, optional, intent(in) :: enabled
    logical :: exists, conservative, audit, hydro
    integer(kind=ikind) :: unit

    LSbank_noflow = .false.
    if (present(enabled)) then

      LSbank_noflow = enabled

    else

      call open_transport_config(unit, exists, LSbank_noflow, conservative, audit, hydro)

      if (exists) then

        close (unit)

      end if

    end if

    if (.not. LSbank_noflow) then

      return

    end if

    if (drutes_config%dimen /= 2 .or. (drutes_config%it_method == 1 .or. drutes_config%it_method == 2)) then

      error stop 'ADEnc no-flow banks require 2D and standard Picard (no Schwarz)'

    end if

    call write_log('ADEnc banks: zero TOTAL solute flux; active FE domain only')

  end subroutine read_adenc_banks

  subroutine prepare_adenc_banks(original_edge, close_exterior)

    use ncglobvars, only: bank_edges, ncfluxdata, addedbc, open_edges
    use globals, only: nodes, elements, facets
    use geom_tools, only: init_facets
    use pde_objs, only: pde
    use core_tools, only: write_log
    integer(kind=ikind), dimension(:), intent(in) :: original_edge
    ! Manufactured closed-box tests may additionally close the external mesh.
    ! Production keeps external mesh boundaries separate from internal banks.
    logical, intent(in), optional :: close_exterior
    logical, dimension(:), allocatable :: participating
    logical, dimension(:, :), allocatable :: interface_edges
    integer :: e, k, a, b, nbanks
    integer(kind=ikind) :: f, other
    integer, dimension(2, 3), parameter :: ends = reshape([1, 2, 2, 3, 3, 1], [2, 3])
    integer, dimension(3), parameter :: opposite = [3, 1, 2]
    character(len=256) :: message

    if (size(elements%data, 2) /= 3) then

      error stop 'No-flow banks require P1 triangles'

    end if

    if (.not. any(ncfluxdata%activeel)) then

      error stop 'ADEnc active domain is empty'

    end if

    if (allocated(bank_edges)) then

      deallocate (bank_edges)

    end if

    allocate (bank_edges(3, elements%kolik))
    bank_edges = .false.

    if (allocated(pde(1)%assembly_mask)) then

      deallocate (pde(1)%assembly_mask)

    end if

    allocate (pde(1)%assembly_mask(elements%kolik))
    pde(1)%assembly_mask = ncfluxdata%activeel
    allocate (participating(nodes%kolik))
    participating = .false.
    ! edge topology from the global facet table; ADEnc edge k joins local nodes (k, k+1),
    ! i.e. it is the facet opposite local vertex opposite(k)
    call init_facets()
    allocate (interface_edges(3, elements%kolik))
    interface_edges = .false.

    do e = 1, elements%kolik

      if (.not. ncfluxdata%activeel(e)) then
        cycle
      end if

      participating(elements%data(e, :)) = .true.

      do k = 1, 3

        f = elements%facet(e, opposite(k))

        if (facets%el(f, 1) /= e .and. facets%el(f, 2) /= e) then
          error stop 'Nonmanifold ADEnc active edge'
        end if

        other = facets%el(f, 1) + facets%el(f, 2) - e

        if (other == 0) then
          bank_edges(k, e) = .true.
        else if (.not. ncfluxdata%activeel(other)) then
          bank_edges(k, e) = .true.
          interface_edges(k, e) = .true.
        end if

      end do

    end do

    if (allocated(open_edges)) then

      deallocate (open_edges)

    end if

    allocate (open_edges(3, elements%kolik))
    open_edges = bank_edges .and. .not. interface_edges

    if (present(close_exterior)) then

      if (close_exterior) then

        open_edges = .false.

      end if


    end if

    if (present(close_exterior)) then

      if (.not. close_exterior) then

        bank_edges = bank_edges .and. interface_edges

      end if


    else

      bank_edges = bank_edges .and. interface_edges

    end if

    ! Matching original physical IDs identify ports, not banks. Do not use the
    ! threshold-generated addedbc here, and do not infer edges from node pairs
    ! inside a triangle (all three nodes may lie on different bank edges).

    do e = 1, elements%kolik

      do k = 1, 3

        a = elements%data(e, ends(1, k))
        b = elements%data(e, ends(2, k))

        if (original_edge(a) > 100 .and. original_edge(a) == original_edge(b)) then

          bank_edges(k, e) = .false.
          open_edges(k, e) = .false.

        end if

      end do

    end do

    do a = 1, nodes%kolik

      if (participating(a)) then

        nodes%edge(a) = original_edge(a) ! bank nodes regain DOFs; preserve real ports

      else

        nodes%edge(a) = addedbc ! unused nodes remain eliminated, never assembled

      end if

    end do

    nbanks = count(bank_edges)
    write (message, *) 'ADEnc no-flow domain: elements=', count(ncfluxdata%activeel), &
      ' nodes=', count(participating), ' bank edges=', nbanks
    call write_log(trim(message))

  end subroutine prepare_adenc_banks

  function active_node_element(node_id) result(el)

    use globals, only: nodes
    use ncglobvars, only: ncfluxdata
    integer(kind=ikind), intent(in) :: node_id
    integer(kind=ikind) :: el
    integer(kind=ikind) :: j

    el = nodes%element(node_id)%data(1)

    ! smartarray data includes spare, uninitialized capacity. Only pos entries
    ! are adjacent elements (especially important for inactive-only nodes).

    do j = 1, nodes%element(node_id)%pos

      if (ncfluxdata%activeel(nodes%element(node_id)%data(j))) then

        el = nodes%element(node_id)%data(j)
        return

      end if

    end do

  end function active_node_element




  ! Conservative form: J.n=0 is natural on banks; exterior outflow has
  ! zero diffusive flux and retains q.n*C. Unspecified inflow is an error.

  subroutine adenc_open_element(el_id, dt, matrix)

    use globals, only: nodes, elements, facets
    use ncglobvars, only: open_edges, ncfluxdata, ora_di_ini, adenc_coefficient_time
    use netcdfflux, only: ncflux_get_xy_cell
    use ncfluxarea, only: ncflux_active_width
    use nchydroflow, only: LShydro, hydro_normal_flux
    use geom_tools, only: facet_outward_normal
    use facet_integrals, only: facet_gauss_points, facet_mass_matrix

    integer(kind=ikind), intent(in) :: el_id
    real(kind=rkind), intent(in) :: dt
    real(kind=rkind), dimension(3, 3), intent(out) :: matrix
    ! ADEnc edge k joins local nodes (k, k+1) = facet opposite local vertex opposite(k)
    integer(kind=ikind), dimension(3), parameter :: opposite = [3, 1, 2]
    real(kind=rkind), dimension(2) :: center
    real(kind=rkind), dimension(3) :: nout
    real(kind=rkind), dimension(2) :: normal
    real(kind=rkind), dimension(2) :: point
    real(kind=rkind), dimension(2, 2) :: pts
    real(kind=rkind) :: Q
    real(kind=rkind) :: W
    real(kind=rkind), dimension(2) :: qn
    real(kind=rkind), dimension(3, 3) :: part
    integer(kind=ikind) :: k, kc
    integer :: g
    logical :: ok
    character(len=1024) :: message

    matrix = 0

    if (.not. allocated(open_edges)) then
      error stop 'Conservative exterior topology not initialized'
    end if

    W = ncflux_active_width(el_id)

    if (W <= 0) then
      return
    end if

    center = sum(nodes%data(elements%data(el_id, :), 1:2), dim=1)/3

    do k = 1, 3

      if (.not. open_edges(k, el_id)) then
        cycle
      end if

      kc = opposite(k)

      if (facets%measure(elements%facet(el_id, kc)) <= 0) then
        error stop 'Degenerate conservative exterior edge'
      end if

      nout = facet_outward_normal(el_id, kc)
      normal = nout(1:2)

      if (LShydro) then
        qn = hydro_normal_flux(int(el_id), int(k))
        if (any(qn < -1.e-12_rkind)) then
          error stop 'Reconstructed outlet became inflow'
        end if
      else
        call facet_gauss_points(el_id, kc, 2_ikind, pts)
        do g = 1, 2
          point = pts(g, :)
          point = point + 1.e-8_rkind*(center - point)
          call ncflux_get_xy_cell(point(1), point(2), &
                                  ora_di_ini + int(adenc_coefficient_time()/86400.0_rkind)*24, Q, ok, message)
          qn(g) = 0
          if (ok .and. Q > 0) then
            qn(g) = Q/W*dot_product(ncfluxdata%fluxvct(el_id, :), normal)
          end if
          if (qn(g) < -1.e-12_rkind) then
            print *, 'Unspecified ADEnc exterior inflow at element/edge:', el_id, k
            error stop 'Label exterior inflow with an explicit Dirichlet inlet'
          end if
        end do
      end if

      ! outflow term int_F dt*(q.n) phi_i phi_j, negative equation sign: -dt integral Ni*Jn
      call facet_mass_matrix(el_id, kc, dt*qn, part)
      matrix = matrix - part

    end do

  end subroutine adenc_open_element

end module ncboundary

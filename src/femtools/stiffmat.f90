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



!> \file stiffmat.f90
!! \briefLocal conductivity (stiffness) matrix assembler.
!<






!> stiffness matrix procedure for non-linear problems linearized by Picard method

module stiffmat

  public :: build_stiff_np
  public :: build_bvect
  public :: apply_element_stabilization

  contains

    ! Called after time_integ: do not lump the SUPG temporal correction.

    subroutine apply_element_stabilization(el_id, dt, quadpnt_in)

      use typy
      use global_objs
      use pde_objs
      integer(kind=ikind), intent(in) :: el_id
      real(kind=rkind), intent(in) :: dt
      type(integpnt_str), intent(in), optional :: quadpnt_in
      integer(kind=ikind) :: proc

      do proc = 1, size(pde)

        if (associated(pde(proc)%stabilize_element)) then

          call pde(proc)%stabilize_element(el_id, dt, quadpnt_in)

        end if

      end do

    end subroutine apply_element_stabilization
   
   
   !> build local stifness matrix for nonlinear problems and Picard method

     subroutine build_stiff_np(el_id, dt, domain_id, quadpnt_in)

      use typy
      use globals
      use global_objs
      use pde_objs
      use feminittools
      use linAlg
      use debug_tools
      use geom_tools

      integer(kind=ikind), intent(in) :: el_id
      !> time step
      real(kind=rkind), intent(in) :: dt
      !>subdomain number (inserted only if domain decomposition used and if only local data needed)
      integer(kind=ikind), intent(in), optional :: domain_id
      type(integpnt_str), intent(in out), optional :: quadpnt_in

      
      integer(kind=ikind), dimension(:,:), allocatable, save :: layer
      !> sum of dispersive terms
      real(kind=rkind), dimension(1,1) :: dsum
      !> sum of convection terms
      real(kind=rkind) :: csum
      !> sum of reaction terms
      real(kind=rkind) :: rsum
      integer(kind=ikind) :: i,j,l, top, iproc, jproc, ii, jj, limits, iii, jjj
      real(kind=rkind), dimension(1,3) :: u
      real(kind=rkind), dimension(3,1) :: v
      real(kind=rkind), dimension(1,3) :: w
      real(kind=rkind), dimension(3) :: conv
      real(kind=rkind), dimension(3,3) :: disp
      type(integpnt_str) :: quadpnt
      real(kind=rkind) :: capacity, react, tmp
      !> dispersion tensor at the Gauss points, evaluated once per element and block (not per i,j pair)
      real(kind=rkind), dimension(:,:,:), allocatable, save :: gdisp
      !> convection vector at the Gauss points
      real(kind=rkind), dimension(:,:), allocatable, save :: gconv
      !> derivative of the convection at the Gauss points
      real(kind=rkind), dimension(:,:), allocatable, save :: gdconv
      !> conservative convection vector at the Gauss points
      real(kind=rkind), dimension(:,:), allocatable, save :: gcconv
      !> reaction coefficient at the Gauss points
      real(kind=rkind), dimension(:), allocatable, save :: greact
      !> number of Gauss points
      integer(kind=ikind) :: ngp


      ngp = ubound(gauss_points%weight,1)

      if (allocated(greact)) then

        if (ubound(greact,1) /= ngp) then

          deallocate(gdisp)
          deallocate(gconv)
          deallocate(gdconv)
          deallocate(gcconv)
          deallocate(greact)

        end if

      end if

      if (.not. allocated(greact)) then

        allocate(gdisp(3,3,ngp))
        allocate(gconv(3,ngp))
        allocate(gdconv(3,ngp))
        allocate(gcconv(3,ngp))
        allocate(greact(ngp))

      end if

      stiff_mat = 0

      if (.not. allocated(layer)) then

        allocate(layer(ubound(pde,1), ubound(pde,1)))

      end if

      do iproc=1,ubound(pde,1)

        do jproc=1,ubound(pde,1)

            layer(iproc, jproc) = elements%material(el_id)

        end do

      end do
      
      limits = ubound(stiff_mat,1)/ubound(pde,1)

      top = drutes_config%dimen
      
      if (present(quadpnt_in)) then

        quadpnt=quadpnt_in

      end if

      quadpnt%element = el_id
      quadpnt%column = 2
      quadpnt%type_pnt = gqnd
      
      if (present(domain_id)) then

        quadpnt%ddlocal = .true.
        quadpnt%subdom = domain_id

      end if
      
      do iproc=1,ubound(pde,1)

        ! staged solution: the rows of the processes outside the current stage are not needed
        if (allocated(pde_common%active)) then

          if (.not. pde_common%active(iproc)) then

            stiff_mat(1+(iproc-1)*limits : iproc*limits, :) = 0

            CYCLE

          end if

        end if

        !use Galerkin FEM

        if (pde(iproc)%diffusion) then

          do jproc=1, ubound(pde,1)

            pde_block_column = jproc

            ! the coefficients do not depend on the basis functions: evaluated once per Gauss point
            do l=1, ngp

              quadpnt%order = l

              call pde(iproc)%pde_fnc(jproc)%dispersion(pde(iproc), layer(iproc, jproc), &
                 quadpnt, tensor=gdisp(1:top,1:top,l))

              call pde(iproc)%pde_fnc(jproc)%convection(pde(iproc), layer(iproc, jproc), quadpnt, &
                vector_out=gconv(1:top,l))

              call pde(iproc)%pde_fnc(jproc)%der_convect(pde(iproc), layer(iproc, jproc), quadpnt, &
                 vector_out=gdconv(1:top,l))

              call pde(iproc)%pde_fnc(jproc)%cons_convect(pde(iproc), layer(iproc, jproc), quadpnt, &
                 vector_out=gcconv(1:top,l))

              greact(l) = pde(iproc)%pde_fnc(jproc)%reaction(pde(iproc),layer(iproc, jproc), quadpnt)

            end do

            do i=1, ubound(stiff_mat,1)/ ubound(pde,1)

              do j=1, ubound(stiff_mat,1)/ubound(pde,1)

                dsum = 0
                csum = 0
                rsum = 0
                
                
                v(1:top,1) = elements%ders(el_id,i,1:top)
                u(1,1:top) = elements%ders(el_id,j,1:top)
                

                do l=1, ubound(gauss_points%weight,1)

                  ! explicit form of matmul(matmul(u,disp),v): no array temporaries
                  do jjj=1, top

                    w(1,jjj) = 0

                    do iii=1, top

                      w(1,jjj) = w(1,jjj) + u(1,iii)*gdisp(iii,jjj,l)

                    end do

                  end do

                  tmp = 0

                  do jjj=1, top

                    tmp = tmp + w(1,jjj)*v(jjj,1)

                  end do

                  dsum(1,1) = dsum(1,1) - tmp*gauss_points%weight(l)
                  
                  
                end do

                do l=1, ubound(gauss_points%weight,1)

                  csum = csum - dot_product(u(1,1:top),gconv(1:top,l))*base_fnc(i,l)*gauss_points%weight(l)
                    w = base_fnc(i,l)*base_fnc(j,l)
                  csum = csum - dot_product(w(1,1:top), gdconv(1:top,l))*gauss_points%weight(l)

                  ! conservative convection -div(w u), integrated by parts: + int u w.grad(phi_i)
                  csum = csum + dot_product(v(1:top,1), gcconv(1:top,l))*base_fnc(j,l)*gauss_points%weight(l)

                end do


                do l=1, ubound(gauss_points%weight,1)

                  rsum = rsum + greact(l)*base_fnc(i,l)*base_fnc(j,l)*gauss_points%weight(l)
                    
                end do	      

                ii = i + (iproc-1)*limits
                jj = j + (jproc-1)*limits

                stiff_mat(ii,jj) = (dsum(1,1) + csum + rsum)*dt
 
              end do

            end do 

          end do
        
        !use least-square FEM (for convection only problems)

        else

           do i=1, ubound(stiff_mat,1)/ ubound(pde,1)

            do j=1, ubound(stiff_mat,1)/ubound(pde,1)

                csum = 0
                v(1:top,1) = elements%ders(el_id,i,1:top)
                u(1,1:top) = elements%ders(el_id,j,1:top)

                do l=1, ubound(gauss_points%weight,1)

                  quadpnt%order = l
                  call pde(iproc)%pde_fnc(iproc)%convection(pde(iproc), layer(iproc, iproc), quadpnt, &
                    vector_out=conv(1:top))
                  csum = csum + ((base_fnc(i,l) + dt*dot_product(conv(1:top), v(1:top,1)))* &
                          (base_fnc(j,l) + dt*dot_product(conv(1:top), u(1,1:top))))* &
                          gauss_points%weight(l)

                 end do

                 ii = i + (iproc-1)*limits
                 jj = j + (iproc-1)*limits
                
                stiff_mat(ii,jj) =  csum 

               end do

             end do
          
        end if

      end do

     
     stiff_mat = stiff_mat/gauss_points%area*elements%areas(el_id)
     


     
    end subroutine build_stiff_np
    
  
    
    
    subroutine build_bvect(el_id, dt, domain_id, quadpnt_in)    

      use typy
      use globals
      use global_objs
      use pde_objs
      use feminittools
      use linAlg
      use debug_tools
      
      integer(kind=ikind), intent(in) :: el_id
      real(kind=rkind), intent(in) :: dt
      !>subdomain number (inserted only if domain decomposition used and if only local data needed)
      integer(kind=ikind), intent(in), optional :: domain_id
      type(integpnt_str) , intent(in), optional :: quadpnt_in
      
      integer(kind=ikind) :: iproc, limits, ii, i, l, top, layer
      real(kind=rkind) :: suma, hp, source, cl, cs
      type(integpnt_str) :: quadpnt
      real(kind=rkind), dimension(3) :: conv
      real(kind=rkind), dimension(3,1) :: v
      real(kind=rkind) :: capacity, react
      !> source at the Gauss points, evaluated once per element
      real(kind=rkind), dimension(64) :: gsrc
      
      bside = 0
      
      top = drutes_config%dimen
      
      if (present(quadpnt_in)) then

        quadpnt = quadpnt_in

      end if
      
      quadpnt%element = el_id
      quadpnt%column = 2
      quadpnt%type_pnt = gqnd
      
      limits = ubound(stiff_mat,1)/ubound(pde,1)

      if (present(domain_id)) then

        quadpnt%ddlocal = .true.
        quadpnt%subdom = domain_id

      end if
      
      do iproc = 1, ubound(pde,1)

        ! staged solution: the rows of the processes outside the current stage are not needed
        if (allocated(pde_common%active)) then

          if (.not. pde_common%active(iproc)) then

            bside(1+(iproc-1)*limits : iproc*limits) = 0

            CYCLE

          end if

        end if

        if (pde(iproc)%diffusion) then

          do l=1, ubound(gauss_points%weight,1)

            quadpnt%order = l

            gsrc(l) = pde(iproc)%pde_fnc(iproc)%zerord(pde(iproc), layer=elements%material(el_id), quadpnt=quadpnt)

          end do

          do i=1, ubound(stiff_mat,1)/ ubound(pde,1)

            suma = 0
            
            do l=1, ubound(gauss_points%weight,1)

              ! load int_el f*phi_i: weight the source by the basis function of node i
              suma = suma - gsrc(l)* &
              base_fnc(i,l)*gauss_points%weight(l)

            end do
      
            ii = i + (iproc-1)*limits
            
            bside(ii) = suma*dt*elements%areas(el_id)/gauss_points%area

          end do

          ! point sources (femtools/point_sources.f90): nodal loads int_el (L/|el|) phi_i = L/(D+1)
          if (allocated(pde(iproc)%psrc_node)) then
            if (pde(iproc)%psrc_load(el_id) /= 0) then
              do i=1, limits
                ii = i + (iproc-1)*limits
                bside(ii) = bside(ii) - dt*pde(iproc)%psrc_node(el_id, i)
              end do
            end if
          end if

        else
        
          layer = elements%material(el_id)
          
          do i=1, ubound(stiff_mat,1)/ ubound(pde,1)

            v(1:top,1) = elements%ders(el_id,i,1:top)
            suma = 0

            do l=1,  ubound(gauss_points%weight,1)

              quadpnt%order = l
              quadpnt%column = 1
              hp = pde(iproc)%getval(quadpnt)
              quadpnt%column = 2
              source = pde(iproc)%pde_fnc(iproc)%zerord(pde(iproc), layer, quadpnt=quadpnt)
              call pde(iproc)%pde_fnc(iproc)%convection(pde(iproc), layer, quadpnt, &
                      vector_out=conv(1:top))
              suma = suma + (hp + dt*source) *(base_fnc(i,l)+dot_product(dt*conv(1:top), v(1:top,1)))* &
                    gauss_points%weight(l)  

            end do
            
            ii = i + (iproc-1)*limits
            bside(ii) = suma*elements%areas(el_id)/gauss_points%area

          end do

        end if

      end do
      

    
      

    end subroutine build_bvect


end module stiffmat

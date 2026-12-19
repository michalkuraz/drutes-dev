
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

!> \file Re_dual_tab.f90
!>  \brief Tables of the constitutive functions of the dual permeability model (fnc_method = 1).
!! The tables (dual_globals) hold the values of each domain without the domain weight; the functions
!! of dual_por interpolate in them and fall back to the direct evaluation outside the table.
!<
module dual_tab
  use typy
  use global_objs
  use dual_globals
  use dual_por

  public :: dual_tabvalues

  contains


    !> creates the tables of K_r, theta and capacity of both domains (and K_r of the interface for coupling
    !! models 1 and 2) for h = 0, -dx, ..., down to -maxpress; called once, after Re_dual_var
    subroutine dual_tabvalues()
      use typy
      use globals
      use printtools
      use core_tools
      use dual_globals
      use dual_por

      integer(kind=ikind) :: i, j, n, layers
      integer :: l
      integer(kind=ikind) :: maxcalls, counter
      real(kind=rkind) :: dx, h


      if (allocated(Ktab_dm)) then

        RETURN

      end if

      dx = drutes_config%fnc_discr_length

      dual_tab_dx = dx

      n = int(maxpress/dx, ikind) + 2

      layers = ubound(vgmatrix,1)

      allocate(Ktab_dm(layers, n))

      allocate(watcontab_dm(layers, n))

      allocate(warecatab_dm(layers, n))

      allocate(Ktab_df(layers, n))

      allocate(watcontab_df(layers, n))

      allocate(warecatab_df(layers, n))

      if (coup_model <= 2) then

        allocate(couptab(layers, n))

      end if

      maxcalls = layers*n

      counter = maxcalls

      call write_log(text="creating constitutive function tables for the matrix and the fracture")

      do i=1, layers

        do j=1, n

          if (this_image() == 1) then

            counter = counter - 1

            l = int(100*(maxcalls - counter)/maxcalls)

            call progressbar(l)

          end if

          h = -(j-1)*dx

          Ktab_dm(i,j) = vg_kr(vgmatrix(i)%alpha, vgmatrix(i)%n, vgmatrix(i)%m, h)

          watcontab_dm(i,j) = vg_theta(vgmatrix(i)%alpha, vgmatrix(i)%n, vgmatrix(i)%m, &
                                       vgmatrix(i)%Ths, vgmatrix(i)%Thr, h)

          warecatab_dm(i,j) = vg_cap(vgmatrix(i)%alpha, vgmatrix(i)%n, vgmatrix(i)%m, &
                                     vgmatrix(i)%Ths, vgmatrix(i)%Thr, vgmatrix(i)%Ss, h)

          Ktab_df(i,j) = vg_kr(vgfracture(i)%alpha, vgfracture(i)%n, vgfracture(i)%m, h)

          watcontab_df(i,j) = vg_theta(vgfracture(i)%alpha, vgfracture(i)%n, vgfracture(i)%m, &
                                       vgfracture(i)%Ths, vgfracture(i)%Thr, h)

          warecatab_df(i,j) = vg_cap(vgfracture(i)%alpha, vgfracture(i)%n, vgfracture(i)%m, &
                                     vgfracture(i)%Ths, vgfracture(i)%Thr, vgfracture(i)%Ss, h)

          if (allocated(couptab)) then

            couptab(i,j) = vg_kr(vgexchange(i)%alpha, vgexchange(i)%n, vgexchange(i)%m, h)

          end if

        end do

      end do

    end subroutine dual_tabvalues


end module dual_tab

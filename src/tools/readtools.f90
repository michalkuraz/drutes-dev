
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

!> \file readtools.f90
!! \brief Tools for reading input config files.
!<


module readtools
  public :: file_error
  public :: fileread
  private :: read_int, read_int_std, read_int_array, read_real,  read_real_array, read_char, read_char_array
  public :: comment, reverse_comment
  public :: readbcvals
  public :: read_picard_tol
  public :: set_tensor
  public :: read_sep


  interface fileread
    module procedure read_int
    module procedure read_int_std
    module procedure read_int_array
    module procedure read_real
    module procedure read_real_quad
    module procedure read_real_array
    module procedure read_real_quad_array
    module procedure read_char
    module procedure read_logical
    module procedure read_char_array
    module procedure read_logical_array
  end interface fileread

  contains

    subroutine read_int(i, fileid, errmsg, ranges, minimal, maximal, noexit)
      use typy
      use globals
      integer(kind=ikind), intent(out) :: i
      integer, intent(in) :: fileid
      character(len=*), intent(in), optional :: errmsg
      integer(kind=ikind), dimension(:), intent(in),  optional :: ranges
      integer, intent(in), optional :: minimal, maximal
      logical, intent(in), optional :: noexit
      
      logical :: go4exit = .false.

      !local vars
      integer :: ierr

      call comment(fileid)

      read(unit=fileid, fmt=*, iostat=ierr) i

      if (ierr /= 0) then
        if (present(errmsg)) then
          call file_error(fileid, errmsg)
        end if
        call file_error(fileid)
      end if

      if (present(ranges)) then
        if (i<ranges(1) .or. i> ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          if (.not. present(noexit)) then
            go4exit = .true.
          else 
            if (.not. noexit) then
              go4exit = .true.
            end if
          end if
          if (go4exit) then
            if (present(errmsg)) then
              call file_error(fileid,errmsg)
            else
              call file_error(fileid)
            end if
          end if
        end if
      end if

    end subroutine read_int


    subroutine read_int_std(i, fileid, errmsg, ranges, noexit)
      use typy
      use globals
      integer(kind=lowikind), intent(out) :: i
      integer, intent(in) :: fileid
      character(len=*), intent(in), optional :: errmsg
      integer(kind=ikind), dimension(:), intent(in),  optional :: ranges
      logical, intent(in), optional :: noexit



      !local vars
      integer :: ierr

      call comment(fileid)

      read(unit=fileid, fmt=*, iostat=ierr) i

      if (ierr /= 0) then
        if (.not. present(noexit)) then
          if (present(errmsg)) then
            call file_error(fileid,errmsg)
          else
            call file_error(fileid)
          end if
        end if
      end if
      
       
      
      
       if (present(ranges)) then
        if (i<ranges(1) .or. i> ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          if (.not. present(noexit)) then
            if (present(errmsg)) then
              call file_error(fileid,errmsg)
            else
              call file_error(fileid)
            end if
          end if
        end if
      end if

    end subroutine read_int_std


     subroutine read_int_array(r, fileid, ranges, errmsg, checklen, noexit)
      use typy
      use globals
      integer(kind=ikind), dimension(:), intent(out) :: r
      integer, intent(in) :: fileid
      integer(kind=ikind), dimension(:), optional :: ranges
      character(len=*), intent(in), optional :: errmsg
      !> checks if the array length is equal to the length of line in file
      logical, intent(in), optional :: checklen
      logical, intent(in), optional :: noexit
      
            !logical vars
      integer :: ierr, ierr2
      integer(kind=ikind) :: i, i1, i2, arraybound, current_pos, chpos
      real(kind=rkind), dimension(:), allocatable :: tmpdata
      
      logical :: terminate = .false.
      
      call comment(fileid)
      
      arraybound=1
      
      allocate(tmpdata(arraybound))
      
      if (present(checklen)) then
        if (checklen) then
          current_pos = ftell(fileid)
          do 
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tmpdata(1:arraybound-1)
            i1=ftell(fileid)
            backspace fileid
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tmpdata(1:arraybound)
            i2 = ftell(fileid)
            backspace fileid
           
            if (ierr /= 0) then
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
            
            if (i1 == i2) then
              arraybound = arraybound + 1
              if (ubound(tmpdata,1) < arraybound) then
                deallocate(tmpdata)
                allocate(tmpdata(2*arraybound))
              end if    
            else 
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
          end do
  
          if (arraybound /= ubound(r,1)) then
            write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "the line in your input file has &
               incorrect number of values, check your inputs" //achar(27)//'[0m'
            call file_error(fileid, errmsg)
         end if
        end if
      end if
      
      call comment(fileid)
      read(unit=fileid, fmt=*, iostat=ierr) r
    
      
      if (ierr /= 0) then
        if (.not. present(noexit)) then
          terminate = .true.
        else
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if
      end if
      
      
      
      if (terminate) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        end if
        if (.not. present(noexit)) then
          if (present(errmsg)) then
            call file_error(fileid,errmsg)
          else
            call file_error(fileid)
          end if
        end if
      end if
      
      if (present(ranges)) then
        do i=1, ubound(r,1)
          if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
            write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
            call file_error(fileid, errmsg)
          end if
        end do
      end if
      
      
    end subroutine read_int_array
    
    
    
    subroutine read_real(r, fileid, ranges, errmsg, noexit)
      use typy
      use globals
      real(kind=rkind), intent(out) :: r
      integer, intent(in) :: fileid
      real(kind=rkind), dimension(:), optional :: ranges
      character(len=*), intent(in), optional :: errmsg
      logical, intent(in), optional :: noexit
      
  
      integer :: ierr
      logical :: terminate = .false.
      
      call comment(fileid)
      
      read(unit=fileid, fmt=*, iostat=ierr) r
      
      if (present(ranges)) then
        if (r < ranges(1) .or. r > ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          ierr = -1
        end if
      end if
      
      
      if (ierr /= 0) then
        if (.not. present(noexit)) then
          terminate = .true.
        else
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if
      end if
      
      
      
      if (terminate) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
      

    end subroutine read_real
    
    
    subroutine read_real_quad(r, fileid, ranges, errmsg, noexit)
      use typy
      use globals
      real(kind=qprec), intent(out) :: r
      integer, intent(in) :: fileid
      real(kind=qprec), dimension(:), optional :: ranges
      character(len=*), intent(in), optional :: errmsg
      logical, intent(in), optional :: noexit
      
  
      integer :: ierr
      logical :: terminate = .false.
      
      call comment(fileid)
      
      read(unit=fileid, fmt=*, iostat=ierr) r
      
      if (present(ranges)) then
        if (r < ranges(1) .or. r > ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          ierr = -1
        end if
      end if
      
      
      if (ierr /= 0) then
        if (.not. present(noexit)) then
          terminate = .true.
        else
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if
      end if
      
      
      
      if (terminate) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
      

    end subroutine read_real_quad
    

    subroutine read_real_array(r, fileid, ranges, errmsg, checklen, noexit, eof)
      use typy
      use globals
      real(kind=rkind), dimension(:), intent(out) :: r
      integer, intent(in) :: fileid
      real(kind=rkind), dimension(:), optional :: ranges
      character(len=*), intent(in), optional :: errmsg
      !> checks if the array length is equal to the length of line in file
      logical, intent(in), optional :: checklen
      logical, intent(in), optional :: noexit
      logical, intent(out), optional :: eof
      
            !logical vars
      integer :: ierr, ierr2, ierr3
      integer(kind=ikind) :: i, i1, i2, arraybound, current_pos, chpos
      real(kind=rkind), dimension(:), allocatable :: tmpdata
      logical :: terminate = .false.
      logical :: noexit_local
      
      call comment(fileid)
      
      if (present(noexit)) then
        noexit_local = noexit
      else
        noexit_local = .false.
      end if

      
      arraybound=1
      
      allocate(tmpdata(arraybound))
      
      if (present(checklen)) then
        if (checklen) then
          current_pos = ftell(fileid)
          do 
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tmpdata(1:arraybound-1)
            i1=ftell(fileid)
            backspace fileid
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr3) tmpdata(1:arraybound)
            i2 = ftell(fileid)
            backspace fileid
           
            if (ierr /= 0 .or. ierr3 /=0) then
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
            
            
            if (i1 == i2) then
              arraybound = arraybound + 1

                
              
              if (ubound(tmpdata,1) < arraybound) then
                deallocate(tmpdata)
                allocate(tmpdata(2*arraybound))
              end if    
            else 
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
          end do
  
          if (arraybound /= ubound(r,1) ) then
            if (.not. noexit_local) then
              write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "the line in your input file has &
                 incorrect number of values, check your inputs" //achar(27)//'[0m'
              call file_error(fileid, errmsg)
            else
              if (present(eof)) then
                eof = .true.
              end if
              RETURN
            end if
         end if
        end if
      end if
      
      call comment(fileid)
      read(unit=fileid, fmt=*, iostat=ierr) r
      if (present(eof)) then
        eof = .false.
      end if
    
      
      if (ierr /= 0) then
         terminate = .true.
      end if
      
      
      if (terminate) then
        if (present(errmsg)) then
          if (.not. noexit_local) call file_error(fileid,errmsg)
        else
           if (.not. noexit_local) call file_error(fileid)
        end if
      end if
      
      if (present(ranges)) then
        do i=1, ubound(r,1)
          if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
            write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
            if (.not. noexit_local) then
              call file_error(fileid, errmsg)
            else
              if (present(eof)) eof = .true.
            end if
          end if
        end do
      end if
      
      
    end subroutine read_real_array
    
    subroutine read_real_quad_array(r, fileid, ranges, errmsg, checklen, noexit, eof)
      use typy
      use globals
      real(kind=qprec), dimension(:), intent(out) :: r
      integer, intent(in) :: fileid
      real(kind=qprec), dimension(:), optional :: ranges
      character(len=*), intent(in), optional :: errmsg
      !> checks if the array length is equal to the length of line in file
      logical, intent(in), optional :: checklen
      logical, intent(in), optional :: noexit
      logical, intent(out), optional :: eof
      
            !logical vars
      integer :: ierr, ierr2, ierr3
      integer(kind=ikind) :: i, i1, i2, arraybound, current_pos, chpos
      real(kind=rkind), dimension(:), allocatable :: tmpdata
      logical :: terminate = .false.
      logical :: noexit_local
      
      call comment(fileid)
      
      if (present(noexit)) then
        noexit_local = noexit
      else
        noexit_local = .false.
      end if

      
      arraybound=1
      
      allocate(tmpdata(arraybound))
      
      if (present(checklen)) then
        if (checklen) then
          current_pos = ftell(fileid)
          do 
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tmpdata(1:arraybound-1)
            i1=ftell(fileid)
            backspace fileid
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr3) tmpdata(1:arraybound)
            i2 = ftell(fileid)
            backspace fileid
           
            if (ierr /= 0) then
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
            
            
            if (i1 == i2) then
              arraybound = arraybound + 1

                
              
              if (ubound(tmpdata,1) < arraybound) then
                deallocate(tmpdata)
                allocate(tmpdata(2*arraybound))
              end if    
            else 
              arraybound = arraybound - 1
              do
                chpos = ftell(fileid)
                if (chpos == current_pos) then
                  EXIT
                else
                  backspace(unit=fileid, iostat=ierr2)
                end if
              end do
              deallocate(tmpdata)
              EXIT
            end if
          end do
  
          if (arraybound /= ubound(r,1) ) then
            if (.not. noexit_local) then
              write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "the line in your input file has &
                 incorrect number of values, check your inputs" //achar(27)//'[0m'
              call file_error(fileid, errmsg)
            else
              if (present(eof)) then
                eof = .true.
              end if
              RETURN
            end if
         end if
        end if
      end if
      
      call comment(fileid)
      read(unit=fileid, fmt=*, iostat=ierr) r
      if (present(eof)) then
        eof = .false.
      end if
    
      
      if (ierr /= 0) then
         terminate = .true.
      end if
      
      
      if (terminate) then
        if (present(errmsg)) then
          if (.not. noexit_local) call file_error(fileid,errmsg)
        else
           if (.not. noexit_local) call file_error(fileid)
        end if
      end if
      
      if (present(ranges)) then
        do i=1, ubound(r,1)
          if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
            write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
            if (.not. noexit_local) then
              call file_error(fileid, errmsg)
            else
              if (present(eof)) eof = .true.
            end if
          end if
        end do
      end if
      
      
    end subroutine read_real_quad_array
    
    subroutine read_char(ch, fileid, errmsg, options, noexit)
      use debug_tools
      use core_tools
      
      character(len=*), intent(out) :: ch
      integer, intent(in) :: fileid
      character(len=*), intent(in), optional :: errmsg
      character(len=*), dimension(:), intent(in), optional :: options
      logical, intent(in), optional :: noexit

      integer :: ierr, i
      logical :: ok = .true.
      logical :: terminate = .false.
      
      call comment(fileid)
      
      read(unit=fileid, fmt="(a)", iostat=ierr) ch
      
      if (present(options)) then
        ok = .false.
        do i=1, ubound(options, 1)
          if (cut(ch) == cut(options(i))) then
            ok = .true.
            EXIT
          end if
        end do
      end if
      

      if (ierr /= 0 .or. .not.(ok)) then
        if (.not. present(noexit)) then
          terminate = .true.
        else
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if
      end if

      if (terminate) then
        if (.not. ok) then
          print *, "the value in your input file was: ", trim(ch)
          print *, "however the allowed options for this field are:"
          do i=1, ubound(options,1)
            print *, "-  ", cut(options(i))
          end do
        end if
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
      
    end subroutine read_char
    
    
    subroutine read_char_array(r, fileid, options, errmsg, noexit)
      use typy
      use globals
      character(len=*), dimension(:), intent(out) :: r
      integer, intent(in) :: fileid
      character(len=*), dimension(:), optional :: options
      character(len=*), intent(in), optional :: errmsg
      logical, intent(in), optional :: noexit
      
      !logical vars
      integer :: ierr, ierr2
      integer(kind=ikind) :: i, j
      real, dimension(:), allocatable :: tmpdata
      logical :: ok
      logical :: terminate = .false. 
      
      call comment(fileid)
 
      read(unit=fileid, fmt=*, iostat=ierr) r
      
      if (ierr /= 0) then
        terminate = .true.
        if (present(noexit)) then
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if
      end if

      if (terminate) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
      
      
      if (present(options)) then
        do i=1, ubound(r,1)
          ok = .false.
          optcheck: do j=1, ubound(options,1)
            if (r(i) == options(j)) then 
              ok = .true.
              EXIT optcheck
            end if
          end do optcheck
          if (.not. ok) then
            call file_error(fileid, errmsg)
          end if
        end do
      end if
      
      
    end subroutine read_char_array
    
    subroutine read_logical(l, fileid, errmsg, noexit, defaultval, success)
      use globals
      logical, intent(out) :: l
      integer, intent(in) :: fileid
      character(len=*), intent(in), optional :: errmsg
      logical, intent(in), optional :: noexit
      logical, intent(in), optional :: defaultval
      logical, intent(out), optional :: success

      integer :: ierr
      character(len=1) :: ch
      logical :: terminate = .false.
      
      call comment(fileid)
      
      read(unit=fileid, fmt=*, iostat=ierr) ch

      if (ierr == 0) then 
        if (present(success)) success = .true.
        select case(ch)
          case("y")
            l = .true.
          case("n")
            l = .false.
          case default
            ierr = -1
            write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "You have defined incorrect value for logical parameter" &
             //achar(27)//'[0m'
         end select
       end if
       
      if  (ierr /= 0 ) then
        if (.not. present(noexit)) then
          terminate = .true.
        else
          if (noexit) then
            terminate = .false.
          else
            terminate = .true.
          end if
        end if

       
        
        if (.not. present(defaultval)) then
          if (terminate) then
            if (present(errmsg)) then
              call file_error(fileid,errmsg)
            else
              call file_error(fileid)
            end if
          end if
        else
          l = defaultval
          if (present(success)) success = .false.
        end if
      end if
      
    end subroutine read_logical
    
    
    subroutine read_logical_array(yes, fileid,  errmsg, noexit)
      use typy
      use globals
      logical, dimension(:), intent(out) :: yes
      integer, intent(in) :: fileid
      character(len=*), intent(in), optional :: errmsg
      logical, intent(in), optional :: noexit
      
      !logical vars
      integer(kind=ikind) :: i
      character(len=1), dimension(:), allocatable :: tmpdata
      logical :: noexit_loc
      
      if (present(noexit)) then
        noexit_loc = noexit
      else
        noexit_loc = .false.
      end if
      
      allocate(tmpdata(ubound(yes,1)))
      
      call read_char_array(tmpdata, fileid, NOEXIT=.true.)
      
    
      
      do i=1, ubound(tmpdata,1)
        if (tmpdata(i) /= "y" .and. tmpdata(i) /= "n") then
          if (.not. noexit_loc) then
            if (present(errmsg)) then
              call file_error(fileid, errmsg)
            else
              call file_error(fileid, errmsg="Incorrect inputs, have you set all required [y/n] values?")
            end if
          end if
        else
          if (tmpdata(i) == "y") yes(i)=.true.
          if (tmpdata(i) == "n") yes(i)=.false.
        end if
      end do
        

      
    end subroutine read_logical_array
    
    
    subroutine read_sep(fileid)
    
      integer, intent(in) :: fileid
      character(len=3) :: separator
      
      call fileread(separator, fileid, options=(/"---"/), errmsg="Missing block separator. Check your inputs.")
    
    end subroutine read_sep
      
      

    subroutine file_error(iunit, errmsg)
      use core_tools
      use globals

      integer, intent(in) :: iunit
      character(len=*), intent(in), optional :: errmsg

      character(len=512) :: filename
      character(len=256) :: iaction, numero
      integer :: line, i, i_err, i3, i4, i5, fileid, err_read
      integer(4) :: i1, i2
      character(len=4096) :: string 

      string = "last value"
      i1=-100
      i2=-100
      inquire(unit=iunit, name=filename, action=iaction) 
      line = 1
      backspace(unit=iunit, iostat = i_err)

      read(unit=iunit, fmt=*, iostat = err_read) string
      
      
      do
        i1 = ftell(iunit)
        backspace (unit=iunit, iostat=i_err)
        line = line + 1
        i2 = ftell(iunit)
        if (i1 == i2) then
          EXIT
        end if
      end do

      if (line <= 2) then
        print *, "-------------------------------------------------------------------"
        print *, "WARNING: the line number was identified incorrectly, "
        print *, "likely it is a compiler error in ftell function, "
        print *, "find the input error on your own. :("
      end if

      print *, "-------------------------------------------------------------------"

      print *, "  "
      print *, " " //achar(27)//'[43m', "!!ERROR!!" //achar(27)//'[0m', &
                  "  in reading from file: ", trim(filename), " near line: ", line-1, &
                      " opened with status: ", trim(iaction),  " -> exiting DRUtES"
      print *, "  "


      if (err_read == 0) write(unit=terminal, fmt=*) "the value you have typed is: ", trim(string)
	    write(unit=terminal, fmt=*) "--------------------------------"

      
      if (present(errmsg)) then
        write(unit=terminal, fmt=*) " " //achar(27)//'[43m', cut(errmsg) //achar(27)//'[0m'
      end if
	
      
      STOP


    end subroutine file_error

    subroutine comment(Unit, mark)
          
      integer, intent(in) :: Unit
      character(len=1), intent(in), optional :: mark
      character(len=1) :: symbol
      character(len=1) :: String
      integer :: i_err
      
          
      if (present(mark)) then
        symbol = mark
      else
        symbol = "#"
      end if
        
      do
        read(unit=Unit,fmt = *, iostat = i_err ) String
        if (i_err /= 0) then
          RETURN
        end if
        if (String == symbol) then
          CONTINUE
        else
          backspace Unit
          RETURN
        endif
      end do
          
    end subroutine comment
    
    
    subroutine reverse_comment(Unit,mark)
      use debug_tools
      integer, intent(in) :: Unit
      character(len=1), intent(in), optional :: mark
      character(len=1) :: symbol
      character(len=1) :: String
      integer :: i_err
      
      if (present(mark)) then
        symbol = mark
      else
        symbol = "#"
      end if
    
      do
        read(unit=Unit,fmt = *, iostat = i_err ) String
        print *, String , i_err
        print *, ftell(unit) ; call wait()
        
        if (i_err /= 0) then
          RETURN
        end if
        
        if (String == symbol) then
          print *, "vifu", String, symbol
          backspace Unit
          backspace Unit
        else
          backspace Unit
          RETURN
        end if
      end do
      
    end subroutine reverse_comment
      


    !> this procedure set up an anisothropy tensor, the local anisothrophy values are supllied in values array, angle is the angle between the local and global system, tensor is the resulting secodn order tensor
    subroutine set_tensor(values, angle, tensor)
      use typy
      use globals
      use global_objs
      use globals1D
      use debug_tools
      use core_tools

      !>local anisothoropy values with respect to local x, local y and local z
      real(kind=rkind), dimension(:), intent(in) :: values
      !> angle between the local and global system of coordinates
      real(kind=rkind), dimension(:), intent(in) :: angle
      !> resulting second order tensor with respect to the global system of coordinates
      real(kind=rkind), dimension(:,:), intent(out) :: tensor
      real(kind=rkind), dimension(:,:), allocatable :: T
      integer(kind=ikind) :: i,j
      real(kind=rkind), dimension(3,3) :: Ry, Rz
      real(kind=rkind) :: tilt, azimuth


      allocate(T(drutes_config%dimen, drutes_config%dimen))


      select case(drutes_config%dimen)
        case(1)
          tensor(1,1) = values(1)
          angle_1D = angle(1)
          RETURN
        case(2)

          T(1,1) = cos(4.0_dprec*atan(1.0_dprec)/180.0_rkind*angle(1))
          T(1,2) = cos(4.0_dprec*atan(1.0_dprec)/180.0_rkind*(90-angle(1)))
          T(2,1) = cos(4.0_dprec*atan(1.0_dprec)/180.0_rkind*(90+angle(1)))
          T(2,2) = cos(4.0_dprec*atan(1.0_dprec)/180.0_rkind*(angle(1)))

        case(3)
          ! angle(1): tilt of the local axes in the vertical x-z plane, the same convention as in 2D
          !           (with angle(2) = 0 the x-z block of the tensor equals the 2D tensor)
          ! angle(2): azimuth, rotation of the tilted axes about the vertical (z) axis, optional (0 if not given)
          ! tensor = Rz(angle(2)) Ry(angle(1)) diag(values) Ry^T Rz^T
          tilt = 4.0_dprec*atan(1.0_dprec)/180.0_rkind*angle(1)
          if (ubound(angle,1) >= 2) then
            azimuth = 4.0_dprec*atan(1.0_dprec)/180.0_rkind*angle(2)
          else
            azimuth = 0.0_rkind
          end if

          Ry = 0
          Ry(1,1) = cos(tilt)
          Ry(1,3) = sin(tilt)
          Ry(2,2) = 1
          Ry(3,1) = -sin(tilt)
          Ry(3,3) = cos(tilt)

          Rz = 0
          Rz(1,1) = cos(azimuth)
          Rz(1,2) = sin(azimuth)
          Rz(2,1) = -sin(azimuth)
          Rz(2,2) = cos(azimuth)
          Rz(3,3) = 1

          T = matmul(Rz, Ry)
      end select            

      tensor = 0
      do i=1, ubound(tensor,1)
        tensor(i,i) = values(i)
      end do

      tensor = matmul(matmul(T, tensor), transpose(T))
      
!       call printmtx(tensor) ; stop

      deallocate(T)

    end subroutine  set_tensor


    subroutine readbcvals(unitW, struct, dimen, dirname, highest_boundary_id, picard_tol, external_data_codes)
      use typy
      use globals
      use global_objs
      use pde_objs
      use core_tools
      use debug_tools
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan


      integer, intent(in) :: unitW
      type(boundary_vals), dimension(:), allocatable, intent(out) :: struct
      integer(kind=ikind), intent(in) :: dimen
      !> optional: the boundary IDs must be exactly 101..highest_boundary_id and listed in this order;
      !! used by models that reserve a boundary ID not present in the mesh (e.g. an inactive-domain mask)
      integer(kind=ikind), intent(in), optional :: highest_boundary_id
      !> directory name, where data with boundary condition are stored
      character(len=*), intent(in) :: dirname
      !> optional: Picard tolerance of the equation, read from the line before the boundary records
      real(kind=rkind), intent(out), optional :: picard_tol
      !> optional: boundary codes whose time-dependent data are read by the model itself (e.g. the atmospheric
      !! conditions of REevap from drutes.conf/evaporation/); for these codes no ID.bc file is read, even if
      !! the record says [y]
      integer(kind=ikind), dimension(:), intent(in), optional :: external_data_codes
      integer(kind=ikind) :: i, j, n
      character(len=3) :: ch
      character(len=1) :: y_file, y_cond
      integer :: ierr, fileid
      integer(kind=ikind) :: counter, counter2
      character(len=256) :: filename
      real(kind=rkind) :: tmp
      character(len=1024) :: msg
      real(kind=rkind), dimension(:), allocatable :: tester
      !> the Picard tolerance read before the boundary records
      real(kind=rkind), dimension(1) :: tol1
      
      
      if (.not. allocated(struct)) then
        allocate(struct(101:101+dimen-1))
      else
	     print *, "W: strange bc struct already allocated with bounds:", lbound(struct,1), ":", ubound(struct,1)
      end if
      
      if (present(highest_boundary_id)) then
        if (highest_boundary_id /= ubound(struct,1) .or. maxval(nodes%edge) > highest_boundary_id) &
          error stop "Inconsistent boundary ID range: the mesh uses an ID above the reserved range"
      else if (maxval(nodes%edge) /= ubound(struct,1)) then
       inquire(unit=unitW, name=filename)
        if (maxval(nodes%edge)-100 - dimen == ubound(measured_pts,1) ) then
          write(unit=msg, fmt="(a)") "There is an inconsistent boundary description, it seems like you have forgot & 
               to include the points with measurement into boundary definition"
        else if (maxval(nodes%edge) < 100) then
          write(unit=msg, fmt=*) "Your mesh does not define any boundaries, you are completely wrong!!"
        else 			!a,I3,a,I3,a,I3,a,I3,a,I3,a
          write(unit=msg, fmt="(a,I3,a,I3,a,I3,a,a,a,I3,a)")  "There is an inconsistent boundary description, &
                        the mesh configuration defines "& 
          , maxval(nodes%edge)-100 - ubound(measured_pts,1) , " boundary(ies), your measurement points define an extra", &
          ubound(measured_pts,1), " boundary(ies), thus in total you need:", &
          maxval(nodes%edge)-100, " boundary(ies), however the input model file: ", &
          trim(filename), " defines ", dimen, " boundary(ies)."

        end if
        call file_error(unitW, trim(msg))
      end if


      if (present(picard_tol)) then

        call read_picard_tol(unitW, tol1)

        picard_tol = tol1(1)

      end if

      do i = lbound(struct,1), ubound(struct,1)
        call comment(unitW)
        read(unit=unitW, fmt=*, iostat=ierr) struct(i)%ID, struct(i)%code, y_file, struct(i)%value

        select case(y_file)
          case("y")
            struct(i)%file = .true.
          case("n")
            struct(i)%file = .false.
          case default
            call file_error(unitW, &
            "set [y/n] value for file in boundary condition description, see file info bellow")
        end select

        if (ierr /= 0) then
          inquire(unit=unitW, name=filename)
          write(unit=msg, fmt=*) "HINT: check number of boundary records in file: ", trim(filename)
          call file_error(unitW, trim(msg))
        end if

        ! Robin condition: ID  type  n  alpha  u_ext  (transfer coefficient and external value)
        struct(i)%robin = (struct(i)%code == robin_bc_code)
        if (struct(i)%code == robin_bc_code .and. .not. struct(i)%file) then
          backspace(unitW)
          read(unit=unitW, fmt=*, iostat=ierr) struct(i)%ID, struct(i)%code, y_file, struct(i)%alpha, struct(i)%value
          if (ierr /= 0) then
            call file_error(unitW, "the Robin boundary condition (type 20) requires two values: alpha  u_ext")
          end if
          if (struct(i)%alpha < 0) call file_error(unitW, "the Robin transfer coefficient alpha must not be negative")
        end if

        if (present(external_data_codes)) then

          if (any(external_data_codes == struct(i)%code)) then

            if (struct(i)%file) then

              call write_log("boundary", int1=int(struct(i)%ID, ikind), &
                text2="has time-dependent data read by the model, no .bc file is read for it")

            end if

            struct(i)%file = .false.

          end if

        end if

        if (present(highest_boundary_id)) then
          if (struct(i)%ID /= i) then
            write(*,*) "Boundary records must be ordered from 101; expected ID", i
            error stop "Incorrect boundary ID order"
          end if
        end if

        if (struct(i)%file) then
          call find_unit(fileid)
          !write(unit=filename, fmt="(a, I3, a)") trim(dirname), i, ".bc"
          write(unit=filename, fmt="(a, I3, a)") trim(dirname), struct(i)%ID, ".bc"
          open(unit=fileid, file=adjustl(trim(filename)), action="read", status="old",  iostat=ierr)
          if (ierr /= 0) then
            write(unit=msg, fmt=*) "ERROR: if using unsteady boundary value data, you must supply the file with data!", &
            "ERROR: file required:", trim(filename)
            call file_error(unitW, msg)
          end if
          counter = 0
          do 
            counter = counter + 1
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tmp
            if (ierr /= 0) then
              EXIT
            end if
          end do

          
          close(fileid)

          counter = counter - 1
          
          counter2=0
          
          n=2
          do 
            open(unit=fileid, file=trim(filename), action="read", status="old",  iostat=ierr)
            if (.not. allocated(tester)) then
              allocate(tester(n))
            else
              deallocate(tester)
              allocate(tester(n))
            end if
             
            ! a quiet NaN marks the entries not read from the file (the number of columns is counted below);
            ! sqrt(-1) raised an invalid floating point exception (a SIGFPE with -ffpe-trap=invalid)
            tester = ieee_value(tester, ieee_quiet_nan)
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) tester
            if (isnan(tester(ubound(tester,1))) ) then
              close(fileid)
              EXIT
            else
              deallocate(tester)
              n=n*2
              close(fileid)
            end if
          end do
           
          open(unit=fileid, file=trim(filename), action="read", status="old",  iostat=ierr)
   
          
          
          do j=1, ubound(tester,1)
            if (isnan(tester(j))) then
              EXIT
            else
              counter2=counter2+1
            end if
          end do
          
          allocate(struct(i)%series(counter,counter2/counter))

          do j=1, counter
            call comment(fileid)
            read(unit=fileid, fmt=*, iostat=ierr) struct(i)%series(j,:)
            if (ierr /= 0) then
              write(unit=msg, fmt="(a,a,a,i4)") "incorrect data in file:  ", trim(filename), "    at line:", j
              call file_error(fileid, msg)
            end if

          end do

          struct(i)%series_pos = 1

          if (struct(i)%code == robin_bc_code .and. ubound(struct(i)%series,2) < 3) then
            call file_error(fileid, "the Robin boundary data file requires the columns: time  alpha  u_ext")
          end if
       
          if (struct(i)%series(counter,1) < end_time) then
            call file_error(fileid, &
            "ERROR: end time in unsteady boundary data must be equal or higher than the simulation end time" )
          end if


          close(fileid)
        end if

      end do

    end subroutine readbcvals


    !> Reads the tolerance(s) of the Picard method from the next non-comment line of a model configuration
    !! file: exactly as many positive real values as the size of tol (one per equation), the largest change of
    !! the solution between two iterations in the units of the solution. readbcvals reads it on the line just
    !! before the boundary records; a boundary record there (a configuration file written before the tolerance
    !! was moved from global.conf in December 2026) has more values and stops DRUtES with an explanation.
    subroutine read_picard_tol(fileid, tol)
      use typy

      !> opened configuration file
      integer, intent(in) :: fileid
      !> tolerance(s) of the Picard method
      real(kind=rkind), dimension(:), intent(out) :: tol

      character(len=1024) :: line, msg
      character(len=256) :: tokens(64)
      integer :: ierr, ntok, pos, nl
      integer(kind=ikind) :: i
      logical :: ok


      call comment(fileid)

      read(unit=fileid, fmt="(a)", iostat=ierr) line

      ntok = 0

      if (ierr == 0) then

        do

          line = adjustl(line)

          nl = len_trim(line)

          if (nl == 0 .or. ntok == ubound(tokens,1)) EXIT

          pos = scan(line(1:nl), " "//achar(9)//",")

          if (pos == 0) pos = nl + 1

          ntok = ntok + 1

          tokens(ntok) = line(1:pos-1)

          line = line(min(pos+1, len(line)):)

        end do

      end if

      ok = (ierr == 0 .and. ntok == ubound(tol,1))

      if (ok) then

        do i=1, ubound(tol,1)

          read(tokens(i), fmt=*, iostat=ierr) tol(i)

          if (ierr /= 0) then

            ok = .false.

          else if (.not. (tol(i) > 0)) then

            ok = .false.

          end if

        end do

      end if

      if (.not. ok) then

        write(unit=msg, fmt="(a,i0,a)") "expected the tolerance of the Picard method (", ubound(tol,1), &
          " positive value(s), one per equation: the largest change of the solution between two iterations in its &
          &units, e.g. pressure head [m], temperature [K], concentration). Since December 2026 the tolerance is &
          &defined in the model configuration files, on the line just before the boundary conditions, and no &
          &longer in drutes.conf/global.conf. Add it before the line reported above, see the configuration files &
          &shipped with DRUtES for an example."

        call file_error(fileid, trim(msg))

      end if

    end subroutine read_picard_tol
    
    
 
     

end module readtools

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


!> \file csrmatrix.f90
!! \brief Sparse matrix in the compressed sparse row (CSR) format with a persistent sparsity pattern.
!<


!> Sparse matrix in the compressed sparse row (CSR) format, the global matrix of DRUtES (globals::spmatrix).
!!
!! Each row keeps its column indices sorted, an entry is located by a binary search within its row. A row has a
!! capacity, an entry that is not in the pattern yet is inserted into the free capacity of its row; if the row is
!! full, all rows get a larger capacity (the arrays are rebuilt, this happens only while the pattern grows,
!! typically twice during the first assembly).
!!
!! The pattern (the positions of the stored entries) is kept: init with the same dimensions only sets the values to
!! zero, and an entry set to zero stays stored. The assembly of the following Picard iterations and time steps
!! therefore never inserts and only adds to existing positions. Stored zeros are invisible through the matrix
!! interface (get, getrow, nonzero, print and write behave as for a matrix without them).
!!
!! compress removes the free capacity, the arrays then form the standard CSR structure, which the Krylov solvers
!! (krylov_precond) use directly through csr_pointers, without a copy of the matrix.
!<
module csrmatrix

  use typy
  use mtx, only : matrix, initmatrix

  implicit none

  private


  !> initial capacity of a row (entries)
  integer(kind=ikind), parameter, private :: initial_row_capacity = 8


  !> sparse matrix in the compressed sparse row format with a persistent pattern
  type, public, extends(matrix) :: csrmtx

    !> start of each row in ja and va, ia(n+1) = total capacity + 1; the capacity of row i is ia(i+1) - ia(i)
    integer(kind=ikind), dimension(:), allocatable, private :: ia

    !> number of stored entries of each row
    integer(kind=ikind), dimension(:), allocatable, private :: rlen

    !> column indices, sorted within each row (0 in the free capacity)
    integer(kind=ikind), dimension(:), allocatable, private :: ja

    !> values (0 in the free capacity)
    real(kind=rkind), dimension(:), allocatable, private :: va

    !> .true. if no row has free capacity (standard CSR structure)
    logical, private :: compact = .true.

    contains

      !> initialization, keeps the pattern if the dimensions do not change
      procedure :: init => init_csr

      !> the same as init
      procedure :: resize => init_csr

      !> sets all values to zero, keeps the pattern
      procedure :: clear => clear_csr

      !> returns an entry
      procedure :: get => get_csr

      !> sets an entry
      procedure, pass(a) :: set => set_csr

      !> adds a number to an entry
      procedure :: add => add_csr

      !> returns the nonzero entries of a row
      procedure :: getrow => getrow_csr

      !> returns the nonzero entries of a column
      procedure :: getcol => getcol_csr

      !> number of nonzero entries
      procedure :: nonzero => nonzero_csr

      !> matrix times vector
      procedure :: mul => mul_csr

      !> transposed matrix times vector
      procedure :: mult => mult_csr

      !> prints the nonzero entries
      procedure :: print => print_csr

      !> prints the whole structure, the stored zeros and the free capacity included
      procedure :: dump => dump_csr

      !> writes the nonzero entries into a file (n m nonzero, then lines i j value)
      procedure :: write => write_csr

      !> number of stored entries (the pattern, stored zeros included)
      procedure :: stored => stored_csr

      !> removes the free capacity, the arrays then form the standard CSR structure
      procedure :: compress => compress_csr

      !> compresses the matrix and points to its CSR arrays
      procedure :: csr_pointers

      !> position of an entry in ja and va, 0 if it is not stored
      procedure, private :: find => find_csr

      !> inserts an entry that is not stored yet
      procedure, private :: insert => insert_csr

      !> enlarges the capacity of all rows
      procedure, private :: regrow => regrow_csr

  end type csrmtx


  contains


    !> initialization: if the matrix already has the dimensions n x m, its values are set to zero and the pattern
    !! is kept, otherwise an empty matrix with the initial row capacity is allocated
    subroutine init_csr(a, n, m)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a
      !> number of rows
      integer(kind=ikind), intent(in) :: n
      !> number of columns
      integer(kind=ikind), intent(in) :: m

      integer(kind=ikind) :: i


      if (n < 0 .or. m < 0) then

        print *, "negative matrix dimension, called from csrmatrix::init_csr"

        ERROR STOP

      end if

      if (allocated(a%ia)) then

        if (a%getn() == n .and. a%getm() == m) then

          a%va = 0.0_rkind

          RETURN

        end if

        deallocate(a%ia)

        deallocate(a%rlen)

        deallocate(a%ja)

        deallocate(a%va)

      end if

      call initmatrix(a, n, m)

      allocate(a%ia(n+1))

      allocate(a%rlen(n))

      allocate(a%ja(n*initial_row_capacity))

      allocate(a%va(n*initial_row_capacity))

      do i=1, n+1

        a%ia(i) = (i-1)*initial_row_capacity + 1

      end do

      a%rlen = 0

      a%ja = 0

      a%va = 0.0_rkind

      a%compact = (n == 0)

    end subroutine init_csr


    !> sets all values to zero, the pattern is kept
    subroutine clear_csr(a)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a


      if (allocated(a%va)) then

        a%va = 0.0_rkind

      end if

    end subroutine clear_csr


    !> position of the entry (i,j) in ja and va, 0 if it is not stored (binary search within the row)
    pure function find_csr(a, i, j) result(pos)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j
      !> position, 0 if the entry is not stored
      integer(kind=ikind) :: pos

      integer(kind=ikind) :: lo, hi, mid


      pos = 0

      lo = a%ia(i)

      hi = a%ia(i) + a%rlen(i) - 1

      do while (lo <= hi)

        mid = (lo + hi)/2

        if (a%ja(mid) == j) then

          pos = mid

          RETURN

        else if (a%ja(mid) < j) then

          lo = mid + 1

        else

          hi = mid - 1

        end if

      end do

    end function find_csr


    !> stops if (i,j) is outside the matrix
    subroutine check_index(a, i, j)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j


      if (.not. allocated(a%ia)) then

        print *, "the matrix was not initialized, called from csrmatrix"

        ERROR STOP

      end if

      if (i < 1 .or. i > a%getn() .or. j < 1 .or. j > a%getm()) then

        print *, "index (", i, ",", j, ") outside the matrix of dimensions", a%getn(), "x", a%getm(), &
          ", called from csrmatrix"

        ERROR STOP

      end if

    end subroutine check_index


    !> returns the entry (i,j)
    function get_csr(a, i, j) result(r)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j
      !> value
      real(kind=rkind) :: r

      integer(kind=ikind) :: pos


      call check_index(a, i, j)

      pos = a%find(i, j)

      if (pos > 0) then

        r = a%va(pos)

      else

        r = 0.0_rkind

      end if

    end function get_csr


    !> sets the entry (i,j) to r, a zero is stored only if the entry already is in the pattern
    subroutine set_csr(r, a, i, j)
      use typy

      !> value
      real(kind=rkind), intent(in) :: r
      !> matrix
      class(csrmtx), intent(in out) :: a
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j

      integer(kind=ikind) :: pos


      call check_index(a, i, j)

      pos = a%find(i, j)

      if (pos > 0) then

        a%va(pos) = r

      else if (r /= 0.0_rkind) then

        call a%insert(r, i, j)

      end if

    end subroutine set_csr


    !> adds r to the entry (i,j)
    subroutine add_csr(a, r, i, j)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a
      !> value added
      real(kind=rkind), intent(in) :: r
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j

      integer(kind=ikind) :: pos


      call check_index(a, i, j)

      pos = a%find(i, j)

      if (pos > 0) then

        a%va(pos) = a%va(pos) + r

      else if (r /= 0.0_rkind) then

        call a%insert(r, i, j)

      end if

    end subroutine add_csr


    !> inserts the entry (i,j) = r, which is not stored yet, keeps the columns of the row sorted
    subroutine insert_csr(a, r, i, j)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a
      !> value
      real(kind=rkind), intent(in) :: r
      !> row
      integer(kind=ikind), intent(in) :: i
      !> column
      integer(kind=ikind), intent(in) :: j

      integer(kind=ikind) :: first, last, k


      if (a%ia(i) + a%rlen(i) >= a%ia(i+1)) then

        call a%regrow()

      end if

      first = a%ia(i)

      last = a%ia(i) + a%rlen(i) - 1

      k = last

      do while (k >= first)

        if (a%ja(k) < j) EXIT

        a%ja(k+1) = a%ja(k)

        a%va(k+1) = a%va(k)

        k = k - 1

      end do

      a%ja(k+1) = j

      a%va(k+1) = r

      a%rlen(i) = a%rlen(i) + 1

      a%compact = .false.

    end subroutine insert_csr


    !> doubles the capacity of every row (at least the initial row capacity), the arrays are rebuilt
    subroutine regrow_csr(a)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a

      integer(kind=ikind), dimension(:), allocatable :: ia_new, ja_new
      real(kind=rkind), dimension(:), allocatable :: va_new
      integer(kind=ikind) :: i, n, cap


      n = a%getn()

      allocate(ia_new(n+1))

      ia_new(1) = 1

      do i=1, n

        cap = max(2*(a%ia(i+1) - a%ia(i)), a%rlen(i) + 1, initial_row_capacity)

        ia_new(i+1) = ia_new(i) + cap

      end do

      allocate(ja_new(ia_new(n+1) - 1))

      allocate(va_new(ia_new(n+1) - 1))

      ja_new = 0

      va_new = 0.0_rkind

      do i=1, n

        ja_new(ia_new(i):ia_new(i)+a%rlen(i)-1) = a%ja(a%ia(i):a%ia(i)+a%rlen(i)-1)

        va_new(ia_new(i):ia_new(i)+a%rlen(i)-1) = a%va(a%ia(i):a%ia(i)+a%rlen(i)-1)

      end do

      call move_alloc(ia_new, a%ia)

      call move_alloc(ja_new, a%ja)

      call move_alloc(va_new, a%va)

      a%compact = .false.

    end subroutine regrow_csr


    !> removes the free capacity of the rows, the stored entries (zeros included) are kept
    subroutine compress_csr(a)
      use typy

      !> matrix
      class(csrmtx), intent(in out) :: a

      integer(kind=ikind), dimension(:), allocatable :: ia_new, ja_new
      real(kind=rkind), dimension(:), allocatable :: va_new
      integer(kind=ikind) :: i, n


      if (a%compact .or. .not. allocated(a%ia)) RETURN

      n = a%getn()

      allocate(ia_new(n+1))

      ia_new(1) = 1

      do i=1, n

        ia_new(i+1) = ia_new(i) + a%rlen(i)

      end do

      allocate(ja_new(max(ia_new(n+1) - 1, 1_ikind)))

      allocate(va_new(max(ia_new(n+1) - 1, 1_ikind)))

      ja_new = 0

      va_new = 0.0_rkind

      do i=1, n

        ja_new(ia_new(i):ia_new(i+1)-1) = a%ja(a%ia(i):a%ia(i)+a%rlen(i)-1)

        va_new(ia_new(i):ia_new(i+1)-1) = a%va(a%ia(i):a%ia(i)+a%rlen(i)-1)

      end do

      call move_alloc(ia_new, a%ia)

      call move_alloc(ja_new, a%ja)

      call move_alloc(va_new, a%va)

      a%compact = .true.

    end subroutine compress_csr


    !> compresses the matrix and points to its CSR arrays: row i is stored in ja(ia(i):ia(i+1)-1) and
    !! va(ia(i):ia(i+1)-1), columns sorted, stored zeros included. The pointers are valid until the pattern of the
    !! matrix changes (an insertion, init with other dimensions); the actual argument must have the target attribute.
    subroutine csr_pointers(a, ia, ja, va)
      use typy

      !> matrix
      class(csrmtx), intent(in out), target :: a
      !> row starts, dimension n+1
      integer(kind=ikind), dimension(:), pointer, contiguous, intent(out) :: ia
      !> column indices
      integer(kind=ikind), dimension(:), pointer, contiguous, intent(out) :: ja
      !> values
      real(kind=rkind), dimension(:), pointer, contiguous, intent(out) :: va


      call a%compress()

      ia => a%ia

      ja => a%ja

      va => a%va

    end subroutine csr_pointers


    !> returns the nonzero entries of row i, stored zeros are skipped
    subroutine getrow_csr(a, i, v, jj, nelem, mask)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> row
      integer(kind=ikind), intent(in) :: i
      !> nonzero values of the row
      real(kind=rkind), dimension(:), allocatable, intent(in out) :: v
      !> their column indices
      integer(kind=ikind), dimension(:), allocatable, intent(in out) :: jj
      !> number of the nonzero entries
      integer(kind=ikind), intent(out) :: nelem
      !> optional: only the columns with mask(j) = .true. are returned
      logical, dimension(:), optional, intent(in) :: mask

      integer(kind=ikind) :: k, cap


      cap = max(a%rlen(i), 1_ikind)

      if (allocated(v)) then

        if (size(v) < cap) deallocate(v)

      end if

      if (.not. allocated(v)) allocate(v(cap))

      if (allocated(jj)) then

        if (size(jj) < cap) deallocate(jj)

      end if

      if (.not. allocated(jj)) allocate(jj(cap))

      nelem = 0

      do k=a%ia(i), a%ia(i)+a%rlen(i)-1

        if (a%va(k) == 0.0_rkind) CYCLE

        if (present(mask)) then

          if (.not. mask(a%ja(k))) CYCLE

        end if

        nelem = nelem + 1

        v(nelem) = a%va(k)

        jj(nelem) = a%ja(k)

      end do

    end subroutine getrow_csr


    !> returns the nonzero entries of column j (a binary search in every row)
    subroutine getcol_csr(a, j, v, ii, nelem, mask)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> column
      integer(kind=ikind), intent(in) :: j
      !> nonzero values of the column
      real(kind=rkind), dimension(:), allocatable, intent(in out) :: v
      !> their row indices
      integer(kind=ikind), dimension(:), allocatable, intent(in out) :: ii
      !> number of the nonzero entries
      integer(kind=ikind), intent(out) :: nelem
      !> optional: only the rows with mask(i) = .true. are returned
      logical, dimension(:), optional, intent(in) :: mask

      integer(kind=ikind) :: i, pos


      if (allocated(v)) then

        if (size(v) < a%getn()) deallocate(v)

      end if

      if (.not. allocated(v)) allocate(v(max(a%getn(), 1_ikind)))

      if (allocated(ii)) then

        if (size(ii) < a%getn()) deallocate(ii)

      end if

      if (.not. allocated(ii)) allocate(ii(max(a%getn(), 1_ikind)))

      nelem = 0

      do i=1, a%getn()

        if (present(mask)) then

          if (.not. mask(i)) CYCLE

        end if

        pos = a%find(i, j)

        if (pos == 0) CYCLE

        if (a%va(pos) == 0.0_rkind) CYCLE

        nelem = nelem + 1

        v(nelem) = a%va(pos)

        ii(nelem) = i

      end do

    end subroutine getcol_csr


    !> number of nonzero entries (stored zeros are not counted)
    function nonzero_csr(a) result(res)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> number of nonzero entries
      integer(kind=ikind) :: res


      res = 0

      if (allocated(a%va)) then

        res = count(a%va /= 0.0_rkind)

      end if

    end function nonzero_csr


    !> number of stored entries, the pattern (stored zeros included)
    function stored_csr(a) result(res)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> number of stored entries
      integer(kind=ikind) :: res


      res = 0

      if (allocated(a%rlen)) then

        res = sum(a%rlen)

      end if

    end function stored_csr


    !> matrix times vector, y = A x
    function mul_csr(a, x, count) result(y)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> vector
      real(kind=rkind), dimension(:), intent(in) :: x
      !> result
      real(kind=rkind), dimension(:), allocatable :: y
      !> operation count
      type(tcount), intent(in out), optional :: count

      integer(kind=ikind) :: i, k
      real(kind=rkind) :: s


      allocate(y(a%getn()))

      do i=1, a%getn()

        s = 0.0_rkind

        do k=a%ia(i), a%ia(i)+a%rlen(i)-1

          s = s + a%va(k)*x(a%ja(k))

        end do

        y(i) = s

      end do

      if (present(count)) then

        count%ad = count%ad + a%stored()

        count%mul = count%mul + a%stored()

      end if

    end function mul_csr


    !> transposed matrix times vector, y = A^T x
    function mult_csr(a, x, count) result(y)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> vector
      real(kind=rkind), dimension(:), intent(in) :: x
      !> result
      real(kind=rkind), dimension(:), allocatable :: y
      !> operation count
      type(tcount), intent(in out), optional :: count

      integer(kind=ikind) :: i, k


      allocate(y(a%getm()))

      y = 0.0_rkind

      do i=1, a%getn()

        do k=a%ia(i), a%ia(i)+a%rlen(i)-1

          y(a%ja(k)) = y(a%ja(k)) + a%va(k)*x(i)

        end do

      end do

      if (present(count)) then

        count%ad = count%ad + a%stored()

        count%mul = count%mul + a%stored()

      end if

    end function mult_csr


    !> prints the nonzero entries row by row
    subroutine print_csr(a, ncol, width, caption)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> not used, kept for the interface of matrix%print
      integer(kind=ikind), intent(in), optional :: ncol
      !> not used, kept for the interface of matrix%print
      integer(kind=ikind), intent(in), optional :: width
      !> optional caption
      character(len=*), intent(in), optional :: caption

      integer(kind=ikind) :: i, k, nelem


      if (present(caption)) then

        print *, trim(adjustl(caption))

      else

        print *, "sparse matrix (CSR)"

      end if

      if (.not. allocated(a%ia)) then

        print *, "matrix not initialized"

        RETURN

      end if

      do i=1, a%getn()

        nelem = count(a%va(a%ia(i):a%ia(i)+a%rlen(i)-1) /= 0.0_rkind)

        if (nelem == 0) then

          print *, "row ", i, " is empty"

        else

          print *, "row ", i, " has ", nelem, " entries"

          do k=a%ia(i), a%ia(i)+a%rlen(i)-1

            if (a%va(k) /= 0.0_rkind) print *, a%va(k), a%ja(k)

          end do

        end if

      end do

      print *, " rows=", a%getn(), " columns=", a%getm(), " nonzero entries=", a%nonzero(), &
        " stored entries=", a%stored()

    end subroutine print_csr


    !> prints the whole structure: dimensions, capacity, and every row with its stored entries (zeros included)
    subroutine dump_csr(a)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a

      integer(kind=ikind) :: i, k


      print *, "CSR matrix: rows=", a%getn(), " columns=", a%getm()

      if (.not. allocated(a%ia)) then

        print *, "matrix not initialized"

        RETURN

      end if

      print *, "stored entries=", a%stored(), " nonzero entries=", a%nonzero(), " capacity=", size(a%ja), &
        " compact=", a%compact

      do i=1, a%getn()

        print *, "row ", i, " start ", a%ia(i), " stored ", a%rlen(i), " capacity ", a%ia(i+1) - a%ia(i)

        do k=a%ia(i), a%ia(i)+a%rlen(i)-1

          print *, "   ", a%ja(k), a%va(k)

        end do

      end do

    end subroutine dump_csr


    !> writes the nonzero entries into the file name: the first line n m nonzero, then lines i j value
    !! (the format of matrix%read)
    subroutine write_csr(a, name)
      use typy

      !> matrix
      class(csrmtx), intent(in) :: a
      !> file name
      character(len=*), intent(in) :: name

      integer :: fil
      integer(kind=ikind) :: i, k


      open(newunit=fil, file=name, action="write", status="replace")

      write(unit=fil, fmt=*) a%getn(), a%getm(), a%nonzero()

      if (allocated(a%ia)) then

        do i=1, a%getn()

          do k=a%ia(i), a%ia(i)+a%rlen(i)-1

            if (a%va(k) /= 0.0_rkind) write(unit=fil, fmt=*) i, a%ja(k), a%va(k)

          end do

        end do

      end if

      close(fil)

    end subroutine write_csr


end module csrmatrix

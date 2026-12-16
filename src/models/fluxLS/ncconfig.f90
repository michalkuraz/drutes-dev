! Shared input records for the NetCDF transport model.

module ncconfig

  use typy, only: ikind
  implicit none
  private
  public :: open_transport_config, config_flag, config_end, reject_old_config
  public :: config_record, read_adenc_stabilization

contains

  subroutine reject_old_config(path)

    character(len=*), intent(in) :: path
    logical :: exists

    inquire (file=path, exist=exists)

    if (exists) then

      print *, 'Obsolete configuration file: ', trim(path)
      error stop 'Use the netcdf.conf transport block and stabilization.conf; separate legacy files are no longer supported'

    end if

  end subroutine

  subroutine config_record(unit, line, status)

    integer(kind=ikind), intent(in) :: unit
    character(len=*), intent(out) :: line
    integer(kind=ikind), intent(out) :: status
    integer(kind=ikind) :: marker

    do

      read (unit, '(A)', iostat=status) line

      if (status /= 0) then

        return

      end if

      marker = index(line, '#')

      if (marker > 0) then

        line = line(:marker - 1)

      end if

      if (len_trim(line) > 0) then

        return

      end if


    end do

  end subroutine

  subroutine config_flag(unit, value)

    integer(kind=ikind), intent(in) :: unit
    logical, intent(out) :: value
    integer(kind=ikind) :: status
    character(len=1024) :: line

    call config_record(unit, line, status)

    if (status /= 0) then

      error stop 'Missing y/n flag in combined NetCDF configuration'

    end if


    select case (trim(adjustl(line)))

    case ('y')

      value = .true.

    case ('n')

      value = .false.

    case default

      error stop 'Combined NetCDF configuration flags must be a single y or n'

    end select

  end subroutine

  subroutine config_end(unit)

    integer(kind=ikind), intent(in) :: unit
    integer(kind=ikind) :: status
    character(len=1024) :: line

    call config_record(unit, line, status)

    if (status == 0) then

      error stop 'Unexpected trailing combined NetCDF configuration record'

    end if

    if (status > 0) then

      error stop 'Error reading combined NetCDF configuration'

    end if


  end subroutine

  ! The caller owns the open unit, positioned after the three flags.

  subroutine open_transport_config(unit, exists, banks, conservative, audit, hydro)

    integer(kind=ikind), intent(out) :: unit
    logical, intent(out) :: exists, banks, conservative, audit, hydro
    integer(kind=ikind) :: status

    call reject_old_config('drutes.conf/netcdf/riverbank.conf')
    call reject_old_config('drutes.conf/netcdf/conservative.conf')
    call reject_old_config('drutes.conf/netcdf/hydroflow.conf')
    banks = .false.
    conservative = .false.
    audit = .false.
    hydro = .false.
    unit = 0
    inquire (file='drutes.conf/netcdf/transport.conf', exist=exists)

    if (.not. exists) then

      return

    end if

    open (newunit=unit, file='drutes.conf/netcdf/transport.conf', status='old', action='read', iostat=status)

    if (status /= 0) then

      error stop 'Cannot open drutes.conf/netcdf/transport.conf'

    end if

    call config_flag(unit, banks)
    call config_flag(unit, conservative)
    call config_flag(unit, audit)
    ! Old fourth y/n flags must not be misread as a hydraulic parameter.
    block
      character(len=1024) :: line
      call config_record(unit, line, status)
      if (is_iostat_end(status)) then

        return

      end if

      if (status /= 0) error stop 'Unable to read hydraulic settings in transport.conf'
      if (adjustl(line) == 'n' .or. adjustl(line) == 'y') &
        error stop 'Remove the obsolete hydraulic switch; supply hydraulic settings to enable reconstruction'
      backspace(unit)
      hydro = .true.
    end block


  end subroutine


  ! ADEnc stabilization settings (drutes.conf/netcdf/stabilization.conf) -> pde(1)%stab
  subroutine read_adenc_stabilization()

    use typy
    use pde_objs, only: pde
    use readtools, only: fileread
    use core_tools, only: write_log
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer(kind=ikind) :: unit
    logical :: LSsupg, LSshock
    real(kind=rkind) :: LSsupg_factor, LSshock_factor
    integer :: ierr
    logical :: exists
    character(len=256) :: message

    LSsupg = .false.
    LSsupg_factor = 1.0_rkind
    LSshock = .false.
    LSshock_factor = 1.0_rkind
    call reject_old_config('drutes.conf/netcdf/supg.conf')
    call reject_old_config('drutes.conf/netcdf/shock.conf')
    inquire (file='drutes.conf/netcdf/stabilization.conf', exist=exists)

    if (exists) then

      open (newunit=unit, file='drutes.conf/netcdf/stabilization.conf', status='old', action='read', iostat=ierr)

      if (ierr /= 0) then

        error stop 'Unable to open ADEnc stabilization.conf'

      end if

      call config_flag(unit, LSsupg)
      call fileread(LSsupg_factor, int(unit))
      call config_flag(unit, LSshock)
      call fileread(LSshock_factor, int(unit))

      if (.not. ieee_is_finite(LSsupg_factor)) then

        error stop 'SUPG factor must be finite'

      end if

      if (LSsupg_factor < 0) then

        error stop 'SUPG factor must be nonnegative'

      end if

      if (.not. ieee_is_finite(LSshock_factor)) then

        error stop 'Shock factor must be finite'

      end if

      if (LSshock_factor < 0) then

        error stop 'Shock factor must be nonnegative'

      end if

      call config_end(unit)
      close (unit)

    end if

    ! the stabilizations themselves are in femtools/stabilization.f90
    pde(1)%stab%supg = LSsupg
    pde(1)%stab%supg_factor = LSsupg_factor
    pde(1)%stab%shock = LSshock
    pde(1)%stab%shock_factor = LSshock_factor

    write (message, *) 'ADEnc SUPG enabled=', LSsupg, ' factor=', LSsupg_factor
    call write_log(trim(message))
    write (message, *) 'ADEnc shock capturing enabled=', LSshock, ' factor=', LSshock_factor
    call write_log(trim(message))

  end subroutine read_adenc_stabilization

end module ncconfig

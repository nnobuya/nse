module mod_set
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use, intrinsic :: iso_fortran_env, only: error_unit, iostat_end
  implicit none
  private

  public :: na, nz, ra, rz, name, be, qm, spin, npt, cpt, ct9, i_neutron, i_proton
  public :: neu, ndt, n_in, nfreq0, nfreq, rti, rrh, rte, rye, rrd
  public :: temp_lim, t_min, dt_init, dt_max, ti_init, ye_init, t_neu, r_neu
  public :: nucleon_statistics, nuclear_data, weak_data, nel
  public :: set_nuclei, set_rhot, set_init, set_neutrino, grid_interval

  character(len=11) :: nucleon_statistics
  integer :: ndt, n_in, neu, nfreq0, nfreq
  real(8) :: ti_init, dt_init, dt_max, ye_init, temp_lim, t_min
  real(8), allocatable :: rti(:), rrh(:), rte(:), rye(:), rrd(:)
  real(8), allocatable :: t_neu(:), r_neu(:,:)

  character(len=1024) :: nuclear_data, weak_data
  integer, protected :: nel
  integer :: i_neutron, i_proton, npt
  integer, allocatable :: na(:), nz(:)
  real(8), allocatable :: ra(:), rz(:), be(:), qm(:), spin(:)
  real(8), allocatable :: cpt(:,:), ct9(:)
  character(len=14), allocatable :: name(:)

contains

  subroutine next_record(io, line, status)
    integer, intent(in) :: io
    character(len=*), intent(out) :: line
    integer, intent(out) :: status
    integer :: comment

    do
       read(io,'(a)',iostat=status) line
       if (status /= 0) return
       comment = scan(line, '#!')
       if (comment /= 0) line(comment:) = ' '
       if (len_trim(line) /= 0) return
    end do
  end subroutine next_record

  integer function count_records(io) result(rows)
    integer, intent(in) :: io
    character(len=1024) :: line
    integer :: status

    rows = 0
    do
       call next_record(io, line, status)
       if (status == iostat_end) exit
       if (status /= 0) error stop 'Cannot read input file'
       rows = rows + 1
    end do
    rewind(io)
  end function count_records

  subroutine set_rhot(io)
    integer, intent(in) :: io
    character(len=1024) :: line
    integer :: i, status
    real(8) :: values(4), missing

    ndt = count_records(io)
    if (ndt == 0) error stop 'The thermodynamic input is empty'
    if (n_in == 0 .and. ndt < 2) error stop 'A trajectory needs at least two times'
    allocate(rti(ndt), rrh(ndt), rte(ndt), rye(ndt), rrd(ndt))
    missing = ieee_value(0.d0, ieee_quiet_nan)

    do i = 1, ndt
       call next_record(io, line, status)
       if (status /= 0) error stop 'Cannot read thermodynamic input'
       values = missing
       if (n_in == 0) then
          read(line,*,iostat=status) values
          if (status /= 0 .or. .not. all(ieee_is_finite(values))) call invalid_row(i)
          if (any(values(2:3) <= 0.d0) .or. values(4) < 0.d0) call invalid_row(i)
          rti(i) = values(1)
          rrh(i) = values(2)
          rte(i) = values(3)
          rrd(i) = values(4)
       else
          if (n_in == 2) then
             read(line,*,iostat=status) values(2:3)
          else
             read(line,*,iostat=status) values(1:3)
             if (.not. ieee_is_finite(values(1))) call invalid_row(i)
             if (values(1) <= 0.d0 .or. values(1) >= 1.d0) call invalid_row(i)
             rye(i) = values(1)
          end if
          if (status /= 0 .or. .not. all(ieee_is_finite(values(2:3)))) call invalid_row(i)
          if (values(2) <= 0.d0 .or. values(2) >= huge(0.d0)/1.d9) call invalid_row(i)
          if (values(3) <= log10(tiny(0.d0)) .or. values(3) >= log10(huge(0.d0))) call invalid_row(i)
          rte(i) = values(2) * 1.d9
          rrh(i) = 10.d0 ** values(3)
       end if
    end do
    close(io)

    if (n_in == 0) then
       if (any(rti(2:) <= rti(:ndt-1))) error stop 'Trajectory times must strictly increase'
       if (ti_init < rti(1) .or. ti_init > rti(ndt)) error stop 'Initial time is outside the trajectory'
    end if

  contains

    subroutine invalid_row(row)
      integer, intent(in) :: row
      write(error_unit,'(a,i0)') 'Invalid thermodynamic input at data row ', row
      error stop 1
    end subroutine invalid_row

  end subroutine set_rhot

  subroutine set_neutrino(io)
    integer, intent(in) :: io
    character(len=1024) :: line
    integer :: rows, i, status
    real(8) :: values(7)

    rows = count_records(io)
    if (rows < 2) error stop 'Neutrino data need at least two times'
    allocate(t_neu(rows), r_neu(rows,6))
    do i = 1, rows
       call next_record(io, line, status)
       if (status /= 0) error stop 'Cannot read neutrino input'
       values = ieee_value(0.d0, ieee_quiet_nan)
       read(line,*,iostat=status) values
       if (status /= 0 .or. .not. all(ieee_is_finite(values))) error stop 'Invalid neutrino data row'
       if (any(values(2:) < 0.d0)) error stop 'Neutrino radii, luminosities and energies must be nonnegative'
       if (any(values(4:5) > 0.d0 .and. values(6:7) <= 0.d0)) error stop 'Positive luminosity needs positive energy'
       t_neu(i) = values(1)
       r_neu(i,:) = values(2:)
    end do
    close(io)
    if (any(t_neu(2:) <= t_neu(:rows-1))) error stop 'Neutrino times must strictly increase'
    if (ti_init < t_neu(1) .or. ti_init > t_neu(rows)) error stop 'Initial time is outside the neutrino data'
  end subroutine set_neutrino

  subroutine set_init(io)
    integer, intent(in) :: io
    character(len=1024) :: line
    integer :: nbet, status
    character(len=*), parameter :: data_key = 'nuclear_data=', weak_key = 'weak_data='
    logical :: got_nuclear_data, got_weak_data

    nbet = integer_setting()
    neu = integer_setting()
    n_in = integer_setting()
    call next_record(io, line, status)
    if (status /= 0) error stop 'Missing output frequency'
    nfreq0 = 0
    nfreq = 0
    read(line,*,iostat=status) nfreq0, nfreq
    if (status == iostat_end .and. nfreq0 > 0) then
       nfreq = nfreq0
    else if (status /= 0) then
       error stop 'Invalid output frequency'
    end if
    temp_lim = real_setting()
    t_min = real_setting()
    ye_init = real_setting()
    ti_init = real_setting()
    dt_init = real_setting()
    dt_max = 1.d-3
    nucleon_statistics = 'classical'
    nuclear_data = 'dat/part.ame.fz4421'
    weak_data = ''
    got_nuclear_data = .false.
    got_weak_data = .false.
    call next_record(io, line, status)
    if (status == 0) then
       line = adjustl(line)
       if (line /= 'classical' .and. line /= 'fermi_dirac' .and. &
            index(line,data_key) /= 1 .and. index(line,weak_key) /= 1) then
          dt_max = ieee_value(0.d0, ieee_quiet_nan)
          read(line,*,iostat=status) dt_max
          if (status /= 0 .or. .not. ieee_is_finite(dt_max)) error stop 'Invalid maximum time step'
          call next_record(io, line, status)
       end if
    end if
    if (status == 0) then
       line = adjustl(line)
       if (line == 'classical' .or. line == 'fermi_dirac') then
          nucleon_statistics = line
          call next_record(io, line, status)
       end if
    end if
    do while (status == 0)
       line = adjustl(line)
       if (index(line,data_key) == 1) then
          if (got_nuclear_data) error stop 'Duplicate nuclear_data setting'
          got_nuclear_data = .true.
          nuclear_data = adjustl(line(len(data_key)+1:))
          if (len_trim(nuclear_data) == 0) error stop 'Missing path after nuclear_data='
       else if (index(line,weak_key) == 1) then
          if (got_weak_data) error stop 'Duplicate weak_data setting'
          got_weak_data = .true.
          weak_data = adjustl(line(len(weak_key)+1:))
          if (len_trim(weak_data) == 0) error stop 'Missing path after weak_data='
       else
          error stop 'Expected nuclear_data=PATH, weak_data=PATH or end of nse.in'
       end if
       call next_record(io, line, status)
    end do
    if (status /= iostat_end) error stop 'Cannot read nse.in'
    close(io)

    if (nbet /= 0) error stop 'Only nbet=0 is supported. Select extended rates with weak_data=PATH'
    if (neu < 0 .or. neu > 1 .or. n_in < 0 .or. n_in > 2) error stop 'Invalid neu or n_in'
    if (n_in /= 0 .and. neu == 1) error stop 'Neutrino irradiation requires a time trajectory (n_in=0)'
    if (n_in == 2 .and. nucleon_statistics /= 'fermi_dirac') error stop 'Beta equilibrium requires fermi_dirac'
    if (nfreq0 <= 0 .or. nfreq <= 0) error stop 'Output frequencies must be positive'
    if (n_in == 0) then
       if (ye_init <= 0.d0 .or. ye_init >= 1.d0) error stop 'Initial Ye must be between zero and one'
       if (dt_init <= 0.d0 .or. dt_max <= 0.d0) error stop 'Time steps must be positive'
    end if

  contains

    integer function integer_setting() result(value)
      call next_record(io, line, status)
      if (status /= 0) error stop 'Missing integer setting in nse.in'
      value = -1
      read(line,*,iostat=status) value
      if (status /= 0) error stop 'Invalid integer setting in nse.in'
    end function integer_setting

    real(8) function real_setting() result(value)
      call next_record(io, line, status)
      if (status /= 0) error stop 'Missing real setting in nse.in'
      value = ieee_value(0.d0, ieee_quiet_nan)
      read(line,*,iostat=status) value
      if (status /= 0 .or. .not. ieee_is_finite(value)) error stop 'Invalid real setting in nse.in'
    end function real_setting

  end subroutine set_init

  subroutine set_nuclei(input_unit)
    integer, optional, intent(in) :: input_unit
    integer :: i, j, k, neutrons, status, input

    input = 40
    if (present(input_unit)) input = input_unit
    read(input,*,iostat=status) npt
    if (status /= 0) error stop 'Cannot read partition temperature count'
    if (npt < 2) error stop 'The partition table needs at least two temperatures'
    allocate(ct9(npt))
    do i = 1, npt, 12
       read(input,*) (ct9(j), j=i,min(i+11,npt))
    end do
    if (.not. all(ieee_is_finite(ct9))) error stop 'Nonfinite partition temperature'
    if (ct9(1) <= 0.d0 .or. any(ct9(2:) <= ct9(:npt-1))) error stop 'Invalid partition temperature grid'

    read(input,*,iostat=status) nel
    if (status /= 0) error stop 'Cannot read nuclide count'
    if (nel < 2) error stop 'Partition table must contain at least two nuclides'
    allocate(na(nel), nz(nel), name(nel), ra(nel), rz(nel), be(nel), &
         qm(nel), spin(nel), cpt(npt,nel), stat=status)
    if (status /= 0) error stop 'Cannot allocate nuclear data'
    i_neutron = 0
    i_proton = 0
    do i = 1, nel
       read(input,*) name(i), na(i), nz(i), neutrons, spin(i), qm(i)
       if (na(i) < 1 .or. nz(i) < 0 .or. nz(i) > na(i) .or. neutrons /= na(i)-nz(i)) error stop 'Invalid nuclide'
       if (any(na(:i-1) == na(i) .and. nz(:i-1) == nz(i))) error stop 'Duplicate nuclide in partition table'
       if (.not. all(ieee_is_finite([spin(i), qm(i)]))) error stop 'Nonfinite nuclear spin or mass'
       if (spin(i) < 0.d0) error stop 'Negative nuclear spin'
       do k = 1, npt, 8
          read(input,*) (cpt(j,i), j=k,min(k+7,npt))
       end do
       if (na(i) == 1 .and. nz(i) == 0) i_neutron = i
       if (na(i) == 1 .and. nz(i) == 1) i_proton = i
    end do
    close(input)
    if (i_neutron == 0 .or. i_proton == 0) error stop 'Partition table must include free neutrons and protons'
    if (.not. all(ieee_is_finite(cpt))) error stop 'Nonfinite partition function'
    if (any(cpt <= 0.d0)) error stop 'Nonpositive partition function'
    cpt = log10(cpt)
    ra = real(na,8)
    rz = real(nz,8)
    be = (ra-rz)*qm(i_neutron) + rz*qm(i_proton) - qm
  end subroutine set_nuclei

  integer function grid_interval(grid, value) result(lo)
    real(8), intent(in) :: grid(:), value
    integer :: hi, mid

    lo = 1
    hi = size(grid)
    do while (hi-lo > 1)
       mid = (lo+hi)/2
       if (value < grid(mid)) then
          hi = mid
       else
          lo = mid
       end if
    end do
  end function grid_interval

end module mod_set

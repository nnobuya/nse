module mod_weak_extended
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use mod_beta, only: solve_electron_mu
  use mod_const, only: rm_u, beta
  use mod_set, only: nel, na, nz, name, qm, ra, grid_interval, n_in
  use mod_weak_phase, only: langanke_phase, lepton_phase
  implicit none
  private
  public :: extended_weak_init, extended_weak_state, extended_weak_output, extended_weak_close
  public :: weak_budget, weak_numeric_failed, load_extended_weak, evaluate_weak_channels

  integer, parameter :: channels = 4, ec = 1, beta_plus = 2, pc = 3, beta_minus = 4
  integer, parameter :: dz(channels) = [-1,-1,1,1], weak_numeric_failed = 8
  character(len=10), parameter :: channel_name(channels) = [character(len=10) :: &
       'ec', 'beta_plus', 'pc', 'beta_minus']
  integer, parameter :: table_bin = 1, fallback_bin = 2, closed_bin = 3, missing_bin = 4, unbound_bin = 5
  character(len=11), parameter :: bin_name(5) = [character(len=11) :: &
       'table', 'fallback', 'closed', 'missing', 'unbound']
  real(8), parameter :: mev_per_baryon_to_erg_per_g = 1.602176634d-6/rm_u

  type :: rate_table
     character(len=32) :: source
     integer :: next
     real(8), allocatable :: t(:), d(:), lograte(:,:)
     integer, allocatable :: ids(:,:)
  end type rate_table

  type :: transition
     character(len=32) :: model
     real(8) :: q, scale
  end type transition

  type :: weak_budget
     real(8) :: mu_e, qmean, energy(channels), dye(channels), free_dye(channels), mass_by_source(5,channels)
  end type weak_budget

  type(transition), allocatable :: transitions(:,:)
  type(rate_table), allocatable :: tables(:)
  integer, allocatable :: first_table(:,:)
  real(8), allocatable :: ec_threshold(:)
  integer :: summary_unit, detail_unit

contains

  subroutine load_extended_weak(chart_io, chart_path)
    integer, intent(in) :: chart_io
    character(len=*), intent(in) :: chart_path
    character(len=64) :: header
    integer :: i, ch, a, z, count, io, k, nt, nd, row, col, slash, has_threshold
    integer, allocatable :: nucleus(:,:)
    real(8) :: mass
    logical :: valid

    read(chart_io,'(a)') header
    if (header /= 'NSE_WEAK_CHART_V1') error stop 'Invalid weak_data chart format'
    read(chart_io,*) count
    if (count /= nel) error stop 'Weak data and NSE chart have different nuclide counts'
    allocate(transitions(channels,nel), first_table(channels,nel), ec_threshold(nel))
    do i = 1, nel
       read(chart_io,*) a, z, mass, has_threshold, ec_threshold(i)
       if (a /= na(i) .or. z /= nz(i) .or. .not. ieee_is_finite(mass)) error stop 'Weak data do not match NSE chart'
       if (abs(mass-qm(i)) > 2.d-9) error stop 'Weak data and NSE chart masses disagree'
       if (has_threshold == 0) ec_threshold(i) = ieee_value(0.d0,ieee_quiet_nan)
       do ch = 1, channels
          associate(tr => transitions(ch,i))
            read(chart_io,*) tr%model, tr%q, tr%scale
            if (.not. all(ieee_is_finite([tr%q,tr%scale]))) error stop 'Nonfinite weak transition parameter'
            if (tr%scale < 0.d0) error stop 'Negative weak transition strength'
          end associate
       end do
    end do
    close(chart_io)

    allocate(nucleus(0:maxval(nz),maxval(na)))
    nucleus = 0
    do i = 1, nel
       nucleus(nz(i),na(i)) = i
    end do

    slash = index(chart_path,'/',back=.true.)
    open(newunit=io,file=chart_path(:slash)//'weak_tables.dat',status='old',action='read')
    read(io,'(a)') header
    if (header /= 'NSE_WEAK_TABLES_V1') error stop 'Invalid weak table format'
    read(io,*) count
    if (count < 0) error stop 'Negative weak table count'
    allocate(tables(count))
    first_table = 0
    do k = 1, count
       associate(table => tables(k))
         read(io,*) a, z, ch, table%source, nt, nd
         if (min(nt,nd,a) < 1 .or. ch < 1 .or. ch > channels .or. z < 0 .or. z > a) &
              error stop 'Invalid weak table header'
         allocate(table%t(nt), table%d(nd), table%lograte(nt,nd), table%ids(nt,nd))
         read(io,*) table%t
         read(io,*) table%d
         do row = 1, nd
            read(io,*) (table%ids(col,row), table%lograte(col,row), col=1,nt)
         end do
         valid = all(ieee_is_finite(table%t)) .and. all(ieee_is_finite(table%d)) .and. &
              all(ieee_is_finite(table%lograte))
         if (.not. valid) error stop 'Nonfinite weak rate grid'
         if (any(table%t(2:) <= table%t(:nt-1)) .or. any(table%d(2:) <= table%d(:nd-1))) &
              error stop 'Weak rate grid is not strictly increasing'
         if (a > ubound(nucleus,2) .or. z > ubound(nucleus,1)) cycle
         i = nucleus(z,a)
         if (i == 0) cycle
         table%next = first_table(ch,i)
         first_table(ch,i) = k
       end associate
    end do
    close(io)

  end subroutine load_extended_weak

  subroutine extended_weak_init(chart_io, chart_path, output_dir)
    integer, intent(in) :: chart_io
    character(len=*), intent(in) :: chart_path, output_dir
    integer :: ch, k

    call load_extended_weak(chart_io, chart_path)
    open(newunit=summary_unit,file=trim(output_dir)//'weak_summary.csv',status='replace',action='write')
    write(summary_unit,'(a)',advance='no') 'step,time_s,mu_e_MeV,dYe_dt_s_1'
    do ch = 1, channels
       write(summary_unit,'(4a)',advance='no') ',dYe_',trim(channel_name(ch)),',dYe_free_',trim(channel_name(ch))
       do k = 1, size(bin_name)
          write(summary_unit,'(4a)',advance='no') ',X_',trim(bin_name(k)),'_',trim(channel_name(ch))
       end do
    end do
    write(summary_unit,*)
    if (n_in == 1) then
       open(newunit=detail_unit,file=trim(output_dir)//'weak_rates.csv',status='replace',action='write')
       write(detail_unit,'(a)') 'step,parent,A,Z,X,channel,daughter_Z,status,source,upstream_id,rate_s_1,signed_dYe_dt_s_1'
    end if
  end subroutine extended_weak_init

  subroutine extended_weak_state(step, t9, rho, ye, x, budget, status)
    integer, intent(in) :: step
    real(8), intent(in) :: t9, rho, ye, x(nel)
    type(weak_budget), intent(out) :: budget
    integer, intent(out) :: status
    real(8) :: kt, log_t, log_d, charge_error, y, rate, mu, energy, contribute
    real(8) :: missing, heavy_y, weighted_threshold
    integer :: i, ch, id, bin
    character(len=32) :: source
    logical :: converged, unknown_energy(channels)

    kt = t9/beta
    log_t = log10(t9)
    log_d = log10(rho) + log10(ye)
    status = weak_numeric_failed
    call solve_electron_mu(kt, rho*ye/(rm_u*1.d39), mu, charge_error, converged)
    if (.not. converged) return
    budget%mu_e = mu
    budget%energy = 0.d0
    budget%dye = 0.d0
    budget%free_dye = 0.d0
    budget%mass_by_source = 0.d0
    unknown_energy = .false.
    missing = ieee_value(0.d0,ieee_quiet_nan)
    heavy_y = 0.d0
    weighted_threshold = 0.d0
    do i = 1, nel
       if (x(i) <= 0.d0) cycle
       y = x(i)/ra(i)
       do ch = 1, channels
          call channel_rate(i,ch,kt,mu,log_t,log_d,rate,energy,bin,source,id)
          if (bin == table_bin .or. bin >= missing_bin) unknown_energy(ch) = .true.
          if (ch == ec .and. nz(i) >= 6 .and. bin <= fallback_bin .and. ieee_is_finite(ec_threshold(i))) then
             heavy_y = heavy_y+y
             weighted_threshold = weighted_threshold+ec_threshold(i)*y
          end if
          contribute = dz(ch)*rate*y
          budget%mass_by_source(bin,ch) = budget%mass_by_source(bin,ch) + x(i)
          budget%dye(ch) = budget%dye(ch) + contribute
          budget%energy(ch) = budget%energy(ch) + energy*y
          if (na(i) == 1) budget%free_dye(ch) = budget%free_dye(ch) + contribute
          if (n_in == 1) then
             write(detail_unit,'(i0,2a,2(a,i0),a,es24.16e3,2a,a,i0,4a,a,i0,2(a,es24.16e3))') &
                  step, ',', trim(name(i)), ',', na(i), ',', nz(i), ',', x(i), ',', trim(channel_name(ch)), &
                  ',', nz(i)+dz(ch), ',', trim(bin_name(bin)), ',', trim(source), ',', id, &
                  ',', merge(missing,rate,bin>=missing_bin), ',', merge(missing,contribute,bin>=missing_bin)
          end if
       end do
    end do
    budget%qmean = missing
    if (heavy_y > 0.d0) budget%qmean = weighted_threshold/heavy_y
    where (unknown_energy) budget%energy = missing
    budget%energy = budget%energy*mev_per_baryon_to_erg_per_g
    if (all(ieee_is_finite(budget%dye))) status = 0
  end subroutine extended_weak_state

  subroutine evaluate_weak_channels(t9, rho, ye, rates, status)
    real(8), intent(in) :: t9, rho, ye
    real(8), intent(out) :: rates(channels,nel)
    integer, intent(out) :: status
    real(8) :: kt, mu, charge_error, log_t, log_d, energy
    integer :: i, ch, bin, id
    character(len=32) :: source
    logical :: converged

    rates = 0.d0
    status = weak_numeric_failed
    if (.not. all(ieee_is_finite([t9,rho,ye]))) return
    if (min(t9,rho,ye) <= 0.d0) return
    kt = t9/beta
    log_t = log10(t9)
    log_d = log10(rho) + log10(ye)
    call solve_electron_mu(kt, rho*ye/(rm_u*1.d39), mu, charge_error, converged)
    if (.not. converged) return
    do i = 1, nel
       do ch = 1, channels
          call channel_rate(i,ch,kt,mu,log_t,log_d,rates(ch,i),energy,bin,source,id)
       end do
    end do
    if (all(ieee_is_finite(rates))) status = 0
  end subroutine evaluate_weak_channels

  subroutine channel_rate(i,ch,kt,mu,log_t,log_d,rate,energy,bin,source,id)
    integer, intent(in) :: i,ch
    real(8), intent(in) :: kt,mu,log_t,log_d
    real(8), intent(out) :: rate,energy
    integer, intent(out) :: bin,id
    character(len=32), intent(out) :: source
    integer :: tab,charge
    real(8) :: phase,energy_phase
    logical :: capture

    energy = 0.d0
    tab = first_table(ch,i)
    do while (tab /= 0)
       if (interpolate(tables(tab),log_t,log_d,rate,id)) exit
       tab = tables(tab)%next
    end do
    associate(tr => transitions(ch,i))
      if (tab /= 0) then
         bin = table_bin
         source = tables(tab)%source
      else
         rate = 0.d0
         id = 0
         source = tr%model
         select case (tr%model)
         case ('closed_ground_state','closed_charge')
            bin = closed_bin
         case ('unbound_parent')
            bin = unbound_bin
         case default
            bin = missing_bin
            if (tr%scale > 0.d0) then
               bin = fallback_bin
               if (tr%model == 'Langanke2003') then
                  call langanke_phase(tr%q,kt,mu,phase,energy_phase)
               else
                  capture = ch == pc .or. ch == ec
                  select case (ch)
                  case (ec)
                     charge = nz(i)
                  case (pc)
                     charge = -nz(i)
                  case (beta_minus)
                     charge = nz(i)+1
                  case (beta_plus)
                     charge = 1-nz(i)
                  end select
                  call lepton_phase(tr%q,kt,merge(-mu,mu,ch == pc .or. ch == beta_plus), &
                       na(i),charge,capture,phase,energy_phase)
               end if
               rate = tr%scale*phase
               energy = tr%scale*energy_phase
            end if
         end select
      end if
    end associate
  end subroutine channel_rate

  subroutine extended_weak_output(step, time, budget)
    integer, intent(in) :: step
    real(8), intent(in) :: time
    type(weak_budget), intent(in) :: budget
    integer :: ch
    write(summary_unit,'(i0,*(a,es24.16e3))') step, ',', time, ',', budget%mu_e, ',', sum(budget%dye), &
         (',', budget%dye(ch), ',', budget%free_dye(ch), &
         ',', budget%mass_by_source(1,ch), ',', budget%mass_by_source(2,ch), ',', budget%mass_by_source(3,ch), &
         ',', budget%mass_by_source(4,ch), ',', budget%mass_by_source(5,ch), ch=1,channels)
  end subroutine extended_weak_output

  subroutine extended_weak_close()
    close(summary_unit)
    if (n_in == 1) close(detail_unit)
  end subroutine extended_weak_close

  logical function interpolate(table, t, d, rate, id) result(found)
    type(rate_table), intent(in) :: table
    real(8), intent(in) :: t, d
    real(8), intent(out) :: rate
    integer, intent(out) :: id
    integer :: it(2), ir(2), ni, nj, i, j, corner
    real(8) :: wt(2), wr(2), lograte

    found = .false.
    call bracket(table%t,t,it,wt,ni)
    if (ni == 0) return
    call bracket(table%d,d,ir,wr,nj)
    if (nj == 0) return
    id = table%ids(it(1),ir(1))
    if (id == 0) return
    lograte = 0.d0
    do j = 1, nj
       do i = 1, ni
          corner = table%ids(it(i),ir(j))
          if (corner /= id) return
          lograte = lograte + wt(i)*wr(j)*table%lograte(it(i),ir(j))
       end do
    end do
    rate = 10.d0**lograte
    found = .true.
  end function interpolate

  subroutine bracket(axis, value, points, weights, count)
    real(8), intent(in) :: axis(:), value
    integer, intent(out) :: points(2), count
    real(8), intent(out) :: weights(2)
    integer :: right, left

    left = grid_interval(axis,value)
    right = min(size(axis),left+1)
    ! Use only the exact node on a grid line (including single-coordinate series).
    if (abs(value-axis(left)) <= 2.d-14*max(1.d0,abs(axis(left)))) then
       points(1) = left
    else if (abs(value-axis(right)) <= 2.d-14*max(1.d0,abs(axis(right)))) then
       points(1) = right
    else if (value > axis(left) .and. value < axis(right)) then
       points = [left,right]
       weights(2) = (value-axis(left))/(axis(right)-axis(left))
       weights(1) = 1.d0-weights(2)
       count = 2
       return
    else
       count = 0
       return
    end if
    weights(1) = 1.d0
    count = 1
  end subroutine bracket

end module mod_weak_extended

program nse
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use mod_set, only: nel, ndt, neu, n_in, temp_lim, t_min, ti_init, dt_init, dt_max, ye_init, &
       rti, t_neu, rrh, rte, na, nz, name, set_nuclei, set_rhot, set_neutrino, nfreq, weak_data
  use mod_beta, only: beta_state, solve_beta_nse
  use mod_out, only: out_headers, out_sample, out_final
  use mod_ffn, only: ffn_init, weak_coordinates, weak_not_evaluated
  use mod_weak_extended, only: extended_weak_init, extended_weak_state, extended_weak_output, &
       extended_weak_close, weak_budget
  implicit none

  character(len=7) :: output_dir

  call ofile(output_dir)
  call set_rhot(51)
  if (neu == 1) call set_neutrino(52)
  call set_nuclei
  if (n_in == 2) then
     call run_beta_table()
  else
     call run_nse()
  end if

contains

subroutine run_nse()
  integer, parameter :: max_steps = 10000000
  integer :: step, nse_status, weak_status, last_step, last_status, nse_flagged, weak_outside
  integer :: nse_flagged_here, weak_outside_here
  real(8) :: time, ye, rho, t9, radius, end_time, next_time, next_neu, target_time
  real(8) :: next_temp, freeze_time, temp, rho_nse, t9_nse, log_t9_weak, log_rhoye_weak
  real(8) :: dtime, dyedt, dye_neu, dye(4), enu(4), qv_ave
  type(weak_budget) :: budget
  real(8) :: x(nel), last_x(nel), last_time, last_rho, last_t9, last_ye, missing
  logical :: final, trajectory_failed, frozen, neutrino_gap, complete_table, extended, weak_sampled

  extended = weak_data /= ''
  if (extended) then
     call extended_weak_init(44,trim(weak_data),output_dir)
  else
     call ffn_init(42,43)
  end if
  call open_outputs(output_dir)
  call logo
  call out_headers()
  complete_table = n_in == 1

  missing = ieee_value(0.d0, ieee_quiet_nan)
  time = 0.d0
  ye = ye_init
  end_time = 0.d0
  if (n_in == 0) then
     time = ti_init
     end_time = rti(ndt)
     if (neu == 1) end_time = min(end_time, t_neu(size(t_neu)))
  end if

  step = 0
  last_step = 0
  nse_flagged = 0
  weak_outside = 0
  trajectory_failed = .false.
  neutrino_gap = .false.
  do
     step = step+1
     call therm(step, time, rho, t9, ye, radius, next_time, next_temp)
     call eq_nse(t9, ye, rho, complete_table, x, nse_status, t9_nse, rho_nse)
     nse_flagged_here = merge(1,0,nse_status /= 0)
     nse_flagged = nse_flagged+nse_flagged_here

     weak_status = weak_not_evaluated
     weak_outside_here = 0
     log_t9_weak = missing
     log_rhoye_weak = missing
     enu = [missing, 0.d0, missing, 0.d0]
     dye = [missing, 0.d0, missing, 0.d0]
     if (extended) then
        enu = missing
        dye = missing
     end if
     weak_sampled = .false.
     qv_ave = missing
     dye_neu = 0.d0
     dyedt = missing
     next_neu = end_time

     if (nse_status == 0 .or. complete_table) then
        last_step = step
        last_status = nse_status
        last_time = time
        last_rho = rho_nse
        last_t9 = t9_nse
        last_ye = ye
        last_x = x

        if (extended) then
           if (nse_status == 0) then
              log_t9_weak = log10(t9)
              log_rhoye_weak = log10(rho) + log10(ye)
              call extended_weak_state(step, t9, rho, ye, x, budget, weak_status)
              if (weak_status == 0) then
                 enu = budget%energy
                 dye = budget%dye
                 qv_ave = budget%qmean
                 weak_sampled = .true.
              end if
           end if
        else
           call weak_coordinates(t9, rho, ye, log_t9_weak, log_rhoye_weak, weak_status)
           weak_outside_here = merge(1,0,weak_status /= 0)
           weak_outside = weak_outside+weak_outside_here
           if (weak_status == 0 .or. complete_table) then
              call sstate(log_t9_weak, log_rhoye_weak, x, enu(1), enu(3), dye(1), dye(3), qv_ave)
           end if
        end if
        if (all(ieee_is_finite(dye))) then
           if (neu == 1) call neutrino(time, radius, x, dye_neu, next_neu)
           dyedt = sum(dye) + dye_neu
        end if
     else
        x = missing
     end if

     dtime = 0.d0
     if (n_in == 1) then
        final = step == ndt
     else
        trajectory_failed = nse_status /= 0 .or. weak_status /= 0 .or. .not. ieee_is_finite(dyedt)
        temp = t9*1.d9
        frozen = time >= t_min .and. temp <= temp_lim*(1.d0+8.d0*epsilon(temp))
        neutrino_gap = neu == 1 .and. time >= end_time .and. end_time < rti(ndt) .and. .not. frozen
        trajectory_failed = trajectory_failed .or. neutrino_gap
        final = trajectory_failed .or. time >= end_time .or. frozen
        if (.not. final) then
           trajectory_failed = step >= max_steps
           if (.not. trajectory_failed) then
              dtime = dt_max
              if (step == 1) dtime = min(dtime,dt_init)
              ! Bound changes relative to the remaining distance from Ye=0 or Ye=1.
              if (dyedt < -0.005d0*ye/dtime) dtime = 0.005d0*ye/(-dyedt)
              if (dyedt > 0.005d0*(1.d0-ye)/dtime) dtime = 0.005d0*(1.d0-ye)/dyedt
              target_time = min(time+dtime,next_time,next_neu,end_time)
              if (time < t_min) then
                 target_time = min(target_time,t_min)
              else if (temp > temp_lim .and. next_temp < temp_lim) then
                 freeze_time = time + (next_time-time)*((temp-temp_lim)/(temp-next_temp))
                 target_time = min(target_time,freeze_time)
              end if
              dtime = target_time-time
              trajectory_failed = dtime <= 0.d0
           end if
           final = trajectory_failed
        end if
     end if

     if (weak_sampled .and. (complete_table .or. step == 1 .or. final .or. mod(step,nfreq) == 0)) &
          call extended_weak_output(step,time,budget)
     call out_sample(step, time, rho, t9, ye, x, nse_status, weak_status, final, dtime, &
          dyedt, dye_neu, enu, dye, qv_ave, rho_nse, t9_nse, log_t9_weak, log_rhoye_weak, &
          nse_flagged_here, weak_outside_here)
     if (final) exit
     if (n_in == 0) then
        time = target_time
        ye = ye + dyedt*dtime
     end if
  end do

  if (last_step /= 0) call out_final(last_step, last_status, last_time, last_rho, last_t9, last_ye, last_x)
  close(60)
  close(61)
  close(64)
  close(65)
  close(66)
  close(70)
  close(71)
  if (extended) call extended_weak_close()

  write(*,'(a,i0,a,i0,a,i0)') 'Points: ', step, ', NSE flagged: ', nse_flagged, ', weak outside grid: ', weak_outside
  if (neutrino_gap) error stop 'Neutrino data ended before the trajectory or temperature cutoff'
  if (trajectory_failed) error stop 'Trajectory stopped before completion. See res/nse.log'
end subroutine run_nse

subroutine run_beta_table()
  type(beta_state) :: state
  character(len=*), parameter :: row_format = '(i0,13(1x,es24.16e3),1x,i0)'
  integer :: row, status, table_unit, composition_unit, failures, last_row, column
  real(8) :: t9, rho, x(nel), last_x(nel), last_ye, unavailable

  unavailable = ieee_value(0.d0, ieee_quiet_nan)
  failures = 0
  last_row = 0
  open(newunit=table_unit,file=trim(output_dir)//'beta.tbl',status='replace',action='write')
  open(newunit=composition_unit,file=trim(output_dir)//'nse.dat',status='replace',action='write',form='unformatted')
  open(64,file=trim(output_dir)//'x_end.dat',status='replace',action='write')
  write(table_unit,'(a)') '# step T9 rho[g/cm3] Ye eta_n eta_p mu_n[MeV] mu_p[MeV] mu_e_ideal[MeV] ' // &
       'mu_e_coul[MeV] residual[MeV] baryon_error charge_error electron_charge_error status'
  write(composition_unit) nel
  write(composition_unit) na, nz, name

  do row = 1, ndt
     t9 = rte(row)/1.d9
     rho = rrh(row)
     call solve_beta_nse(t9, rho, x, state, status)
     if (status == 0) then
        write(table_unit,row_format) row, t9, rho, state%ye, state%eta, state%mu_n, state%mu_p, &
             state%mu_e, state%mu_e_coulomb, state%residual, state%baryon_error, state%charge_error, &
             state%lepton_error, status
        write(composition_unit) 0.d0, state%ye+state%charge_error, rho, t9, state%ye, rho, t9, x
        last_row = row
        last_ye = state%ye
        last_x = x
     else
        failures = failures+1
        write(table_unit,row_format) row, t9, rho, (unavailable,column=1,11), status
     end if
  end do
  if (last_row /= 0) call out_final(last_row, 0, 0.d0, rrh(last_row), rte(last_row)/1.d9, last_ye, last_x)
  close(64)
  close(composition_unit)
  close(table_unit)
  write(*,'(a,i0,a,i0)') 'Beta NSE points: ', ndt, ', failed: ', failures
  if (failures /= 0) error stop 'Beta equilibrium failed for one or more rows. See res/beta.tbl'
end subroutine run_beta_table

end program nse

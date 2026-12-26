module mod_out
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_const, only: nel
  use mod_set, only: n_in, nfreq0, nfreq, na, nz, ra, rz, name, i_neutron, i_proton, &
       nucleon_statistics
  implicit none
  private
  public :: out_headers, out_sample, out_final

contains

  subroutine out_headers()
    write(60,'(a)') '# step time[s] Ye T9 log10(rho) nse_status weak_status ' // &
         'nse_flagged weak_outside_grid (bit masks: nse_status weak_status) nucleon_statistics=' // &
         trim(nucleon_statistics)
    write(70,'(a)') '# step Ye T9 log10(rho) nse_status'
    write(71,'(a)') '# step Ye T9 log10(rho) nse_status'
    write(66) nel
    write(66) na, nz, name
    if (n_in == 0) then
       write(61,'(a)') '# time[s] rho[g/cm3] T[K] Ye dYe/dt[1/s] dt[s] neutrino_loss[erg/g/s] irradiation_dYe/dt[1/s]'
    else
       write(65,'(a)') '# Ye T[K] log10(rho[g/cm3]) <Z> <Z^2> <A> <A^2> <Q>[MeV] ' // &
            'dE(Z-1) dE(beta+) dE(Z+1) dE(beta-) dYe(Z-1) dYe(beta+) dYe(Z+1) dYe(beta-) ' // &
            'X(n) X(p) X(light) X(heavy) nse_status weak_status ' // &
            'T_nse[K] log10(rho_nse) T_weak[K] log10(rhoYe_weak) summary_status nse_flagged weak_outside_grid'
    end if
  end subroutine out_headers

  subroutine out_sample(step, time, rho, t9, ye, x, nse_status, weak_status, final, dtime, &
       dyedt, dye_neu, enu_ec, enu_pc, dye_ec, dye_pc, qv_ave, rho_nse, t9_nse, log_t9_weak, log_rhoye_weak, &
       nse_flagged, weak_outside_grid)
    integer, intent(in) :: step, nse_status, weak_status, nse_flagged, weak_outside_grid
    real(8), intent(in) :: time, rho, t9, ye, x(nel), dtime, dyedt, dye_neu, enu_ec, enu_pc, dye_ec, dye_pc, qv_ave
    real(8), intent(in) :: rho_nse, t9_nse, log_t9_weak, log_rhoye_weak
    logical, intent(in) :: final
    real(8) :: log_rho

    log_rho = log10(rho)
    write(60,'(i0,4(1x,es17.9e3),4(1x,i0))') &
         step, time, ye, t9, log_rho, nse_status, weak_status, nse_flagged, weak_outside_grid
    if (nse_status == 0) then
       write(70,'(i0,3(1x,es17.9e3),1x,i0)') step, ye, t9, log_rho, nse_status
    else
       write(71,'(i0,3(1x,es17.9e3),1x,i0)') step, ye, t9, log_rho, nse_status
    end if

    if (n_in == 1 .or. nse_status == 0) then
       if (n_in == 1 .or. step == 1 .or. final .or. mod(step,nfreq0) == 0) then
          ! State of the composition followed by the requested input state.
          write(66) time, sum(rz/ra*x), rho_nse, t9_nse, ye, rho, t9, x
       end if
    end if

    if (n_in == 1) then
       call out_table(log_rho, t9, ye, x, nse_status, weak_status, enu_ec, enu_pc, dye_ec, dye_pc, qv_ave, &
            rho_nse, t9_nse, log_t9_weak, log_rhoye_weak, nse_flagged, weak_outside_grid)
    else if (step == 1 .or. final .or. mod(step,nfreq) == 0) then
       write(61,'(8(1x,es24.16e3))') time, rho, t9*1.d9, ye, dyedt, dtime, enu_ec+enu_pc, dye_neu
    end if
  end subroutine out_sample

  subroutine out_final(step, nse_status, time, rho, t9, ye, x)
    integer, intent(in) :: step, nse_status
    real(8), intent(in) :: time, rho, t9, ye, x(nel)
    integer :: i

    write(64,'(a,i0,a,i0)') '# step ', step, ' nse_status ', nse_status
    write(64,'(a)') '# Time[s] Dens[g/cm3] Temp[K] Ye'
    write(64,'(a,4(1x,es24.16e3))') '#', time, rho, t9*1.d9, ye
    do i = 1, nel
       write(64,'(a14,3i5,2(1x,es24.16e3))') trim(name(i)), na(i)-nz(i), nz(i), na(i), x(i), x(i)/ra(i)
    end do
  end subroutine out_final

  subroutine out_table(log_rho, t9, ye, x, nse_status, weak_status, enu_ec, enu_pc, dye_ec, dye_pc, qv_ave, &
       rho_nse, t9_nse, log_t9_weak, log_rhoye_weak, nse_flagged, weak_outside_grid)
    real(8), intent(in) :: log_rho, t9, ye, x(nel), enu_ec, enu_pc, dye_ec, dye_pc, qv_ave
    real(8), intent(in) :: rho_nse, t9_nse, log_t9_weak, log_rhoye_weak
    integer, intent(in) :: nse_status, weak_status, nse_flagged, weak_outside_grid
    real(8) :: y(nel), heavy_y, means(4), fractions(4), q_value
    logical :: heavy(nel), light(nel)
    integer :: summary_status

    y = x/ra
    heavy = nz >= 6
    light = .not. heavy
    light(i_neutron) = .false.
    light(i_proton) = .false.
    heavy_y = sum(y, mask=heavy)
    summary_status = 0
    means = 0.d0
    if (heavy_y > 0.d0) then
       means = [sum(rz*y,mask=heavy), sum(rz**2*y,mask=heavy), &
            sum(ra*y,mask=heavy), sum(ra**2*y,mask=heavy)] / heavy_y
    else
       summary_status = ior(summary_status, 1)
    end if
    fractions = [x(i_neutron), x(i_proton), sum(x,mask=light), sum(x,mask=heavy)]
    q_value = qv_ave
    if (.not. ieee_is_finite(q_value)) then
       q_value = 0.d0
       summary_status = ior(summary_status, 2)
    end if

    ! Individual beta rates are unavailable from the combined rates.
    ! Their columns are zero placeholders for every row, independent of its status.
    write(65,'(20(1x,es17.9e3),2(1x,i0),4(1x,es17.9e3),3(1x,i0))') &
         ye, t9*1.d9, log_rho, means, q_value, enu_ec, 0.d0, enu_pc, 0.d0, dye_ec, 0.d0, dye_pc, 0.d0, &
         fractions, nse_status, weak_status, t9_nse*1.d9, log10(rho_nse), 10.d0**log_t9_weak*1.d9, &
         log_rhoye_weak, summary_status, nse_flagged, weak_outside_grid
  end subroutine out_table

end module mod_out

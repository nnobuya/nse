subroutine eq_nse(t9, ye, rho, complete_table, x, status, t9_nse, rho_nse)
  use mod_const, only: nel, rm_u, h, rkb, pi, nse_solver_failed, nse_degenerate
  use mod_set, only: i_neutron, i_proton, nucleon_statistics
  implicit none

  real(8), intent(in) :: t9, ye, rho
  logical, intent(in) :: complete_table
  real(8), intent(out) :: x(nel), t9_nse, rho_nse
  integer, intent(out) :: status
  real(8) :: gel(nel), thermal_wavelength, eta(2)
  logical :: converged

  call nse_coordinates(t9, rho, complete_table, status, t9_nse, rho_nse)
  if (status /= 0 .and. .not. complete_table) return

  call part_func(ye, rho_nse, t9_nse, gel)
  if (nucleon_statistics == 'fermi_dirac') then
     call solve_fermi_nse(gel, rho_nse, ye, x, converged, eta)
  else
     call new_raph(gel, rho_nse, ye, x, converged)
  end if
  if (.not. converged) then
     status = ior(status, nse_solver_failed)
     if (complete_table) then
        ! A finite, charge-conserving placeholder for a numerical failure.
        x = 0.d0
        x(i_neutron) = 1.d0-ye
        x(i_proton) = ye
     end if
     return
  end if

  if (nucleon_statistics == 'fermi_dirac') return

  ! The table keeps the classical solution here and marks its extrapolation.
  thermal_wavelength = h / sqrt(2.d0*pi*rm_u*rkb*t9_nse*1.d9)
  if (rho_nse/rm_u * thermal_wavelength**3 * max(x(i_neutron),x(i_proton)) / 2.d0 >= 1.d0) then
     status = ior(status, nse_degenerate)
  end if
end subroutine eq_nse

subroutine nse_coordinates(t9, rho, complete_table, status, t9_nse, rho_nse)
  use mod_const, only: rm_u, nse_density_limit, nse_temp_limit
  use mod_set, only: ct9
  implicit none

  real(8), intent(in) :: t9, rho
  logical, intent(in) :: complete_table
  integer, intent(out) :: status
  real(8), intent(out) :: t9_nse, rho_nse
  real(8), parameter :: saturation_density = 0.16d0 * 1.d39 * rm_u

  status = 0
  t9_nse = t9
  rho_nse = rho
  if (rho >= saturation_density) then
     status = ior(status, nse_density_limit)
     if (complete_table) rho_nse = saturation_density
  end if
  if (t9 < ct9(1) .or. t9 > ct9(size(ct9))) then
     status = ior(status, nse_temp_limit)
     if (complete_table) t9_nse = max(ct9(1), min(ct9(size(ct9)), t9))
  end if
end subroutine nse_coordinates

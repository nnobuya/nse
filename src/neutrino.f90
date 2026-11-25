subroutine neutrino(time, rad, x, dyedt, next_time)
  use mod_const, only: nel
  use mod_set, only: t_neu, r_neu, i_neutron, i_proton, grid_interval
  use mod_neu, only: capture_rate
  implicit none

  real(8), intent(in) :: time, rad, x(nel)
  real(8), intent(out) :: dyedt, next_time
  real(8) :: weight, state(6), nu_capture, antinu_capture
  integer :: i

  i = grid_interval(t_neu, time)
  next_time = t_neu(i+1)
  weight = (time-t_neu(i)) / (next_time-t_neu(i))
  state = (1.d0-weight)*r_neu(i,:) + weight*r_neu(i+1,:)

  nu_capture = capture_rate(1, state(1), state(3), state(5), rad)
  antinu_capture = capture_rate(-1, state(2), state(4), state(6), rad)
  dyedt = nu_capture*x(i_neutron) - antinu_capture*x(i_proton)
end subroutine neutrino

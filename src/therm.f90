subroutine therm(istp, ti, de, t9, ye, rd, next_time, next_temp)
  use mod_set, only: n_in, rti, rrh, rte, rye, rrd, grid_interval
  implicit none

  integer, intent(in) :: istp
  real(8), intent(in) :: ti
  real(8), intent(inout) :: ye
  real(8), intent(out) :: de, t9, rd, next_time, next_temp
  real(8) :: weight
  integer :: i

  if (n_in == 0) then
     i = grid_interval(rti, ti)
     next_time = rti(i+1)
     next_temp = rte(i+1)
     weight = (ti-rti(i)) / (next_time-rti(i))
     de = (1.d0-weight)*rrh(i) + weight*rrh(i+1)
     t9 = ((1.d0-weight)*rte(i) + weight*rte(i+1)) / 1.d9
     rd = (1.d0-weight)*rrd(i) + weight*rrd(i+1)
  else
     de = rrh(istp)
     t9 = rte(istp) / 1.d9
     ye = rye(istp)
     rd = 0.d0
     next_time = ti
     next_temp = rte(istp)
  end if
end subroutine therm

subroutine new_raph(gel, rho, ye, x, converged)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_const, only: nel
  use mod_set, only: ra, rz
  implicit none

  real(8), intent(in) :: gel(nel), rho, ye
  real(8), intent(out) :: x(nel)
  logical, intent(out) :: converged
  real(8), parameter :: tolerance = 1.d-11, ln10 = log(10.d0)
  real(8) :: background(nel), za(nel), lo, hi, v, charge, slope, mass_error, trial
  integer :: i

  converged = .false.
  if (.not. all(ieee_is_finite(gel))) return
  background = gel - log10(rho)
  za = rz / ra

  ! At fixed v = log activity(p) - log activity(n), solve for baryon density.
  ! The resulting charge fraction increases monotonically with v.
  lo = -1.d0
  hi = 1.d0
  do i = 1, 32
     call composition(lo, charge, slope, mass_error)
     if (charge <= ye) exit
     lo = 2.d0 * lo
  end do
  if (i > 32) return
  do i = 1, 32
     call composition(hi, charge, slope, mass_error)
     if (charge >= ye) exit
     hi = 2.d0 * hi
  end do
  if (i > 32) return

  v = 0.d0
  do i = 1, 90
     call composition(v, charge, slope, mass_error)
     if (abs(charge - ye) <= tolerance .and. abs(mass_error) <= tolerance) then
        converged = .true.
        return
     end if
     if (charge < ye) then
        lo = v
     else
        hi = v
     end if
     trial = (lo + hi) * 0.5d0
     if (slope > tiny(slope)) then
        ! Test the Newton step without allowing a nearly singular slope to overflow.
        if (abs(ye-charge) < slope * (hi-lo)) then
           v = v + (ye-charge)/slope
           if (v > lo .and. v < hi) cycle
        end if
     end if
     v = trial
  end do

contains

  subroutine composition(v, charge, slope, mass_error)
    real(8), intent(in) :: v
    real(8), intent(out) :: charge, slope, mass_error
    real(8) :: base(nel), lower, upper, u, du, trial, mass_derivative, weighted_za
    integer :: iter

    base = background + rz * v
    ! At the upper bound the largest term is one. At the lower bound
    ! every term is at most 1/nel. No exponential can overflow in the bracket.
    upper = minval(-base / ra)
    lower = minval((-log10(real(nel,8)) - base) / ra)
    u = upper
    do iter = 1, 72
       x = exp(ln10 * (base + ra*u))
       mass_error = sum(x) - 1.d0
       if (abs(mass_error) <= 0.1d0*tolerance) exit
       if (mass_error > 0.d0) then
          upper = u
       else
          lower = u
       end if
       mass_derivative = ln10 * sum(ra*x)
       trial = (lower+upper) * 0.5d0
       if (mass_derivative > tiny(mass_derivative)) then
          du = mass_error/mass_derivative
          if (u-du > lower .and. u-du < upper) trial = u-du
       end if
       if (trial == u) exit
       u = trial
    end do
    charge = sum(za*x)
    weighted_za = sum(rz*x) / sum(ra*x)
    slope = ln10 * sum(ra*x*(za-weighted_za)**2)
  end subroutine composition

end subroutine new_raph

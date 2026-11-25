module mod_neu
  implicit none
  private
  public :: capture_rate

contains

  real(8) function capture_rate(direction, r_nu, luminosity, energy, radius) result(rate)
    integer, intent(in) :: direction
    real(8), intent(in) :: r_nu, luminosity, energy, radius
    real(8), parameter :: delta = 1.293d0
    real(8) :: rad, geometry

    rate = 0.d0
    if (luminosity == 0.d0) return
    if (radius <= 0.d0 .or. radius < r_nu .or. energy <= 0.d0) then
       error stop 'Neutrino absorption needs positive energy and a fluid radius outside the emitting surface'
    end if
    ! Qian-Woosley spectral-moment approximation for free streaming.
    ! radius and r_nu are in cm, luminosity in erg/s, energy in MeV.
    rad = radius * 1.d-6
    geometry = 2.d0 / (1.d0 + sqrt(max(0.d0, 1.d0-(r_nu/radius)**2)))
    rate = 4.83d0 * (luminosity*1.d-51) * geometry / rad**2 &
         * (energy + direction*2.d0*delta + 1.2d0*delta**2/energy)
  end function capture_rate

end module mod_neu

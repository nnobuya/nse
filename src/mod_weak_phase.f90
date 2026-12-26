module mod_weak_phase
  use mod_beta, only: electron_mass, occupation
  use mod_const, only: pi
  implicit none
  private
  public :: langanke_phase, lepton_phase

  real(8), parameter :: alpha = 1.d0/137.035999084d0
  ! Positive nodes and weights of the 16-point Gauss-Legendre rule.
  real(8), parameter :: nodes(8) = [0.09501250983763744d0, 0.28160355077925891d0, &
       0.45801677765722739d0, 0.61787624440264375d0, 0.75540440835500303d0, &
       0.86563120238783174d0, 0.94457502307323258d0, 0.98940093499164993d0]
  real(8), parameter :: weights(8) = [0.18945061045506850d0, 0.18260341504492359d0, &
       0.16915651939500254d0, 0.14959598881657673d0, 0.12462897125553387d0, &
       0.09515851168249278d0, 0.06225352393864789d0, 0.02715245941175409d0]
  real(8), parameter :: panels(*) = [-64.d0, -40.d0, -24.d0, -16.d0, -8.d0, -4.d0, 0.d0, &
                                      4.d0, 8.d0, 16.d0, 24.d0, 40.d0, 64.d0]

contains

  subroutine langanke_phase(q_effective, kt, mu, phase, energy_phase)
    real(8), intent(in) :: q_effective, kt, mu
    real(8), intent(out) :: phase, energy_phase
    real(8) :: chi, eta, split, left, right, hi, center, half_width, pair(2)
    integer :: i, j

    chi = q_effective/kt
    eta = chi + mu/kt
    split = max(0.d0,eta)
    hi = split + 64.d0
    left = 0.d0
    pair = 0.d0
    do i = 1, size(panels)
       right = min(hi,split+panels(i))
       if (right <= left) cycle
       center = (left+right)*0.5d0
       half_width = (right-left)*0.5d0
       do j = 1, size(nodes)
          pair = pair + half_width*weights(j)* &
               (integrand(center-half_width*nodes(j)) + integrand(center+half_width*nodes(j)))
       end do
       left = right
    end do
    phase = (kt/electron_mass)**5*pair(1)
    energy_phase = (kt/electron_mass)**5*kt*pair(2)
  contains
    function integrand(x) result(value)
      real(8), intent(in) :: x
      real(8) :: value(2)
      value(1) = (x*(x-chi))**2*occupation(x-eta)
      value(2) = value(1)*x
    end function integrand
  end subroutine langanke_phase

  subroutine lepton_phase(q_effective, kt, mu, a, charge, capture, phase, energy_phase)
    real(8), intent(in) :: q_effective, kt, mu
    integer, intent(in) :: a, charge
    logical, intent(in) :: capture
    real(8), intent(out) :: phase, energy_phase
    real(8) :: lo, hi, split, q, theta, potential, az, gamma, radius, coefficient
    real(8) :: left, right, center, half_width, pair(2), edges(size(panels)+1)
    integer :: i, j

    phase = 0.d0
    energy_phase = 0.d0
    q = q_effective/electron_mass
    theta = kt/electron_mass
    potential = mu/electron_mass
    if (capture) then
       lo = max(1.d0,-q)
       split = max(lo,potential)
       hi = split + 64.d0*theta
    else
       lo = 1.d0
       hi = q
       split = min(hi,max(lo,potential))
    end if
    if (hi <= lo) return
    az = alpha*charge
    gamma = sqrt(1.d0-az*az)
    radius = 2.908d-3*real(a,8)**(1.d0/3.d0)
    coefficient = log(2.d0*(1.d0+gamma))-2.d0*log_gamma(2.d0*gamma+1.d0)
    pair = 0.d0
    left = sqrt(lo-1.d0)
    edges(:size(panels)) = min(hi,split+panels*theta)
    edges(size(edges)) = hi
    do i = 1, size(edges)
       if (edges(i) <= lo) cycle
       right = sqrt(edges(i)-1.d0)
       if (right <= left) cycle
       center = (left+right)*0.5d0
       half_width = (right-left)*0.5d0
       do j = 1, size(nodes)
          pair = pair + half_width*weights(j)* &
               (integrand(center-half_width*nodes(j)) + integrand(center+half_width*nodes(j)))
       end do
       left = right
    end do
    phase = pair(1)
    energy_phase = electron_mass*pair(2)
  contains
    function integrand(u) result(value)
      real(8), intent(in) :: u
      real(8) :: value(2), w, p, nu, fd
      w = 1.d0+u*u
      p = u*sqrt(2.d0+u*u)
      if (capture) then
         nu = w+q
         fd = occupation((w-potential)/theta)
      else
         nu = q-w
         fd = occupation((potential-w)/theta)
      end if
      value(1) = 2.d0*u*w*p*nu**2*fd
      if (charge /= 0 .and. fd > 0.d0) value(1) = value(1)* &
           exp(coefficient + 2.d0*(gamma-1.d0)*log(2.d0*p*radius) + coulomb_gamma(gamma,az*w/p))
      value(2) = value(1)*nu
    end function integrand
  end subroutine lepton_phase

  ! pi*y + 2*log(abs(Gamma(gamma+i*y))). This Lanczos form cancels the
  ! large exponential analytically for an attractive Coulomb potential.
  real(8) function coulomb_gamma(gamma, y) result(value)
    real(8), intent(in) :: gamma, y
    real(8), parameter :: coefficients(*) = [676.5203681218851d0, -1259.1392167224028d0, &
         771.32342877765313d0, -176.61502916214059d0, 12.507343278686905d0, &
         -0.13857109526572012d0, 9.9843695780195716d-6, 1.5056327351493116d-7]
    complex(8) :: series, t
    real(8) :: angle_term
    integer :: i

    series = 0.99999999999980993d0
    do i = 1, size(coefficients)
       series = series + coefficients(i)/cmplx(gamma+i-1.d0,y,kind=8)
    end do
    t = cmplx(gamma+6.5d0,y,kind=8)
    angle_term = 2.d0*abs(y)*atan2(real(t,8),abs(y)) + 2.d0*pi*min(0.d0,y)
    value = log(2.d0*pi) + (2.d0*gamma-1.d0)*log(abs(t)) - 2.d0*real(t,8) + &
         2.d0*log(abs(series)) + angle_term
  end function coulomb_gamma
end module mod_weak_phase

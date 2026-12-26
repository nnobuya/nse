module mod_beta
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_const, only: rm_u, pi, beta, nse_solver_failed
  use mod_set, only: nel, qm, ra, rz, nz, i_neutron, i_proton
  implicit none
  private
  public :: beta_state, solve_beta_nse, solve_electron_mu, occupation, electron_mass

  integer, parameter :: beta_not_bracketed = 16
  real(8), parameter :: electron_mass = 0.510998950d0, atomic_mass_unit = 931.49410242d0 ! MeV
  real(8), parameter :: hbar_c = 197.3269804d0 ! MeV fm

  type :: beta_state
     real(8) :: ye, eta(2), mu_n, mu_p, mu_e, mu_e_coulomb, residual
     real(8) :: baryon_error, charge_error, lepton_error
  end type beta_state

contains

  subroutine solve_beta_nse(t9, rho, x, state, status)
    real(8), intent(in) :: t9, rho
    real(8), intent(out) :: x(nel)
    type(beta_state), intent(out) :: state
    integer, intent(out) :: status

    real(8), parameter :: tolerance = 1.d-8 ! MeV
    real(8) :: t9_nse, rho_nse, lower, upper, residual_lower, trial
    real(8) :: kt, baryon_density
    logical :: converged
    integer :: iteration

    call nse_coordinates(t9, rho, .false., status, t9_nse, rho_nse)
    if (status /= 0) return

    kt = t9 / beta
    baryon_density = rho / (rm_u*1.d39) ! fm^-3
    status = nse_solver_failed
    lower = 1.d-8
    upper = 1.d0 - lower
    call evaluate(lower)
    if (.not. converged) return
    residual_lower = state%residual
    if (abs(residual_lower) <= tolerance) then
       status = 0
       return
    end if
    call evaluate(upper)
    if (.not. converged) return
    if (abs(state%residual) <= tolerance) then
       status = 0
       return
    end if
    if ((residual_lower > 0.d0) .eqv. (state%residual > 0.d0)) then
       status = beta_not_bracketed
       return
    end if

    do iteration = 1, 64
       trial = 0.5d0*(lower+upper)
       if (trial <= lower .or. trial >= upper) return
       call evaluate(trial)
       if (.not. converged) return
       if (abs(state%residual) <= tolerance) then
          status = 0
          return
       end if
       if ((state%residual > 0.d0) .eqv. (residual_lower > 0.d0)) then
          lower = trial
       else
          upper = trial
       end if
    end do

  contains

    subroutine evaluate(ye)
      real(8), intent(in) :: ye
      real(8) :: gel(nel), energy, derivative, proton_coulomb
      integer :: i

      call part_func(ye, rho_nse, t9_nse, gel)
      call solve_fermi_nse(gel, rho_nse, ye, x, converged, state%eta)
      if (.not. converged) return

      call solve_electron_mu(kt, baryon_density*ye, state%mu_e, state%lepton_error, converged)
      if (.not. converged) return

      state%ye = ye
      state%baryon_error = sum(x)-1.d0
      state%charge_error = sum(rz/ra*x)-ye
      state%lepton_error = state%lepton_error/baryon_density
      state%mu_e_coulomb = 0.d0
      do i = 1, nel
         if (x(i) == 0.d0 .or. nz(i) == 0) cycle
         call coulomb_terms(nz(i), ye, rho_nse, t9_nse, .true., energy, derivative)
         state%mu_e_coulomb = state%mu_e_coulomb + x(i)/ra(i)*derivative
      end do
      ! d(sum_i n_i F_i^C)/dn_e at fixed ion densities.
      state%mu_e_coulomb = state%mu_e_coulomb/ye
      call coulomb_terms(1, ye, rho_nse, t9_nse, .false., proton_coulomb, derivative)
      ! The mass table uses atomic mass excesses. Remove the H electron mass
      ! to obtain the proton rest mass, neglecting the atomic binding energy.
      state%mu_n = atomic_mass_unit + qm(i_neutron) + kt*state%eta(1)
      state%mu_p = atomic_mass_unit + qm(i_proton) - electron_mass + kt*state%eta(2) + proton_coulomb
      state%residual = state%mu_n - state%mu_p - state%mu_e - state%mu_e_coulomb
      converged = ieee_is_finite(state%residual)
    end subroutine evaluate

  end subroutine solve_beta_nse

  subroutine solve_electron_mu(kt, target, mu, error, converged)
    real(8), intent(in) :: kt, target ! MeV, fm^-3
    real(8), intent(out) :: mu, error
    logical, intent(out) :: converged
    real(8) :: lower, upper, p_fermi
    integer :: i

    converged = .false.
    if (target <= 0.d0) return
    p_fermi = hbar_c*(3.d0*pi*pi*target)**(1.d0/3.d0)
    lower = 0.d0
    upper = sqrt(p_fermi**2 + electron_mass**2) + 4.d0*kt
    do i = 1, 16
       if (net_electron_density(kt, upper) >= target) exit
       upper = 2.d0*upper
    end do
    if (i > 16) return

    do i = 1, 100
       mu = 0.5d0*(lower+upper)
       error = net_electron_density(kt, mu)-target
       if (abs(error) <= 1.d-12*target) then
          converged = .true.
          return
       end if
       if (error > 0.d0) then
          upper = mu
       else
          lower = mu
       end if
    end do
  end subroutine solve_electron_mu

  real(8) function net_electron_density(kt, mu) result(density)
    real(8), intent(in) :: kt, mu
    real(8), parameter :: tail = 44.d0
    ! Positive nodes and weights of the 16-point Gauss-Legendre rule.
    real(8), parameter :: nodes(8) = [0.09501250983763744d0, 0.28160355077925891d0, &
         0.45801677765722739d0, 0.61787624440264375d0, 0.75540440835500303d0, &
         0.86563120238783174d0, 0.94457502307323258d0, 0.98940093499164993d0]
    real(8), parameter :: weights(8) = [0.18945061045506850d0, 0.18260341504492359d0, &
         0.16915651939500254d0, 0.14959598881657673d0, 0.12462897125553387d0, &
         0.09515851168249278d0, 0.06225352393864789d0, 0.02715245941175409d0]
    real(8) :: eta, lower, upper, left, right, width, center, half_width, factor, b, p_lower
    integer :: panels, i, j

    eta = (mu-electron_mass)/kt
    lower = max(0.d0,eta-tail)
    upper = max(0.d0,eta)+tail
    panels = ceiling((upper-lower)/4.d0)
    width = (upper-lower)/panels

    ! Integrate the filled Fermi sea analytically below eta-tail. Above
    ! that point use y=sqrt((E-m_e)/kT) to remove the threshold square root.
    p_lower = sqrt(lower*kt*(lower*kt+2.d0*electron_mass))
    density = p_lower**3/3.d0
    b = mu/kt
    if (b < 1.d-8) then
       factor = 2.d0*b*(1.d0-b)
    else
       factor = 1.d0-exp(-2.d0*b)
    end if
    left = sqrt(lower)
    do i = 1, panels
       right = sqrt(lower+i*width)
       center = (right+left)*0.5d0
       half_width = (right-left)*0.5d0
       do j = 1, size(nodes)
          density = density + half_width*weights(j)* &
               (integrand(center-half_width*nodes(j)) + integrand(center+half_width*nodes(j)))
       end do
       left = right
    end do
    density = density/(pi*pi*hbar_c**3)

  contains

    real(8) function integrand(y)
      real(8), intent(in) :: y
      real(8) :: kinetic, momentum, f_minus, empty_plus

      kinetic = kt*y*y
      momentum = sqrt(kinetic*(kinetic+2.d0*electron_mass))
      f_minus = occupation(y*y-eta)
      empty_plus = occupation(-y*y-(mu+electron_mass)/kt)
      ! f(e-) - f(e+) = f(e-)*(1-f(e+))*(1-exp(-2*mu/kT)).
      integrand = 2.d0*kt*y*momentum*(kinetic+electron_mass)*f_minus*empty_plus*factor
    end function integrand

  end function net_electron_density

  real(8) function occupation(exponent)
    real(8), intent(in) :: exponent
    real(8) :: fugacity

    fugacity = exp(-abs(exponent))
    if (exponent >= 0.d0) then
       occupation = fugacity/(1.d0+fugacity)
    else
       occupation = 1.d0/(1.d0+fugacity)
    end if
  end function occupation

end module mod_beta

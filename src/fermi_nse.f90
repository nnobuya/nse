! Nonrelativistic ideal Fermi gas for free neutrons and protons.
subroutine solve_fermi_nse(gel, rho, ye, x, converged, eta)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_const, only: nel
  use mod_set, only: ra, rz, i_neutron, i_proton
  implicit none

  real(8), intent(in) :: gel(nel), rho, ye
  real(8), intent(out) :: x(nel), eta(2)
  logical, intent(out) :: converged
  real(8), parameter :: ln10 = log(10.d0), tolerance = 1.d-11
  real(8) :: background(nel), za(nel), fn, fp, cap_n, cap_p, u
  real(8) :: lo, hi, v, charge, slope, mass_error, trial
  integer :: i

  converged = .false.
  if (.not. all(ieee_is_finite(gel))) return
  background = gel - log10(rho)
  za = rz / ra
  if (max(background(i_neutron), background(i_proton)) >= log10(huge(0.d0))) return
  fn = 10.d0**background(i_neutron)
  fp = 10.d0**background(i_proton)
  if (min(fn, fp) <= 0.d0) return
  cap_n = fugacity_cap(fn)
  cap_p = fugacity_cap(fp)

  ! At fixed log activity difference, first solve the baryon constraint.
  ! The resulting charge is monotone in that activity difference.
  lo = -1.d0
  hi = 1.d0
  do i = 1, 32
     call composition(lo,charge,slope,mass_error,u)
     if (charge <= ye) exit
     lo = 2.d0*lo
  end do
  if (i > 32) return
  do i = 1, 32
     call composition(hi,charge,slope,mass_error,u)
     if (charge >= ye) exit
     hi = 2.d0*hi
  end do
  if (i > 32) return
  v = 0.d0
  do i = 1, 90
     call composition(v,charge,slope,mass_error,u)
     if (abs(charge-ye) <= tolerance .and. abs(mass_error) <= tolerance .and. all(ieee_is_finite(x))) then
        eta = ln10*[u, u+v]
        converged = .true.
        return
     end if
     if (charge < ye) then
        lo = v
     else
        hi = v
     end if
     trial = (lo+hi)*0.5d0
     if (slope > tiny(slope)) then
        if (abs(ye-charge) < slope*(hi-lo)) then
           v = v + (ye-charge)/slope
           if (v > lo .and. v < hi) cycle
        end if
     end if
     v = trial
  end do

contains

  subroutine composition(v,charge,slope,mass_error,u)
    real(8), intent(in) :: v
    real(8), intent(out) :: charge,slope,mass_error,u
    real(8) :: base(nel), bounds(nel), derivative(nel)
    real(8) :: lower, upper, trial, value, change, derivative_sum, center
    integer :: iter

    base = background + rz*v
    ! Classical particle densities give a lower bound. At the upper
    ! bound, one species saturates the baryon density.
    lower = minval((-log10(real(nel,8))-base)/ra)
    bounds = -base/ra
    bounds(i_neutron) = cap_n
    bounds(i_proton) = cap_p-v
    upper = minval(bounds)
    u = upper
    do iter = 1, 72
       x = exp(ln10*min(base+ra*u,0.d0))
       derivative = ra*x
       call fermi_half(ln10*u,value,change)
       x(i_neutron) = fn*value
       derivative(i_neutron) = fn*change
       call fermi_half(ln10*(u+v),value,change)
       x(i_proton) = fp*value
       derivative(i_proton) = fp*change
       mass_error = sum(x)-1.d0
       derivative_sum = sum(derivative)
       if (abs(mass_error) <= 0.1d0*tolerance .or. iter == 72) exit
       if (mass_error > 0.d0) then
          upper = u
       else
          lower = u
       end if
       trial = (lower+upper)*0.5d0
       if (derivative_sum > tiny(derivative_sum)) then
          change = u - mass_error/(ln10*derivative_sum)
          if (change > lower .and. change < upper) trial = change
       end if
       if (trial == u) exit
       u = trial
    end do
    charge = sum(za*x)
    center = sum(za*derivative)/derivative_sum
    slope = ln10*sum(derivative*(za-center)**2)
  end subroutine composition

  real(8) function fugacity_cap(scale) result(cap)
    real(8), intent(in) :: scale
    real(8) :: lower,upper,mid,value,change
    integer :: k
    lower = -log(scale)
    upper = max(1.d0,lower+1.d0)
    do k = 1, 32
       call fermi_half(upper,value,change)
       if (scale*value >= 1.d0) exit
       upper = upper*2.d0
    end do
    do k = 1, 44
       mid = (lower+upper)*0.5d0
       call fermi_half(mid,value,change)
       if (scale*value >= 1.d0) then
          upper = mid
       else
          lower = mid
       end if
    end do
    cap = upper/ln10
  end function fugacity_cap

end subroutine solve_fermi_nse

subroutine fermi_half(eta,value,derivative)
  use mod_const, only: pi
  implicit none
  real(8), intent(in) :: eta
  real(8), intent(out) :: value,derivative
  real(8) :: end_point, y(80), occupation(80), kernel(80)
  ! 80-point Gauss-Legendre quadrature on [0,1], rescaled below.
  real(8), parameter :: nodes(80) = [ &
       2.2308867418469047d-04, 1.1750678008811688d-03, 2.8862295171558916d-03, &
       5.3543487501222509d-03, 8.5757136306854886d-03, 1.2545429707136124d-02, &
       1.7257455478100370d-02, 2.2704616828182533d-02, 2.8878619345063639d-02, &
       3.5770061413777088d-02, 4.3368448714121155d-02, 5.1662210280614684d-02, &
       6.0638716160893114d-02, 7.0284296668444435d-02, 8.0584263209872387d-02, &
       9.1522930659268253d-02, 1.0308364124769726d-01, 1.1524878993247933d-01, &
       1.2799985120820134d-01, 1.4131740731895004d-01, 1.5518117782898622d-01, &
       1.6957005050694007d-01, 1.8446211347656405d-01, 1.9983468858512415d-01, &
       2.1566436593864513d-01, 2.3192703955143401d-01, 2.4859794405560753d-01, &
       2.6565169241472775d-01, 2.8306231458412195d-01, 3.0080329705901537d-01, &
       3.1884762325025634d-01, 3.3716781462614903d-01, 3.5573597255774408d-01, &
       3.7452382080386393d-01, 3.9350274857116696d-01, 4.1264385408367660d-01, &
       4.3191798859542807d-01, 4.5129580077920772d-01, 4.7074778142378965d-01, &
       4.9024430837160299d-01, 5.0975569162839696d-01, 5.2925221857621030d-01, &
       5.4870419922079228d-01, 5.6808201140457193d-01, 5.8735614591632346d-01, &
       6.0649725142883304d-01, 6.2547617919613607d-01, 6.4426402744225597d-01, &
       6.6283218537385102d-01, 6.8115237674974360d-01, 6.9919670294098468d-01, &
       7.1693768541587799d-01, 7.3434830758527225d-01, 7.5140205594439247d-01, &
       7.6807296044856599d-01, 7.8433563406135487d-01, 8.0016531141487590d-01, &
       8.1553788652343595d-01, 8.3042994949305993d-01, 8.4481882217101378d-01, &
       8.5868259268104996d-01, 8.7200014879179866d-01, 8.8475121006752067d-01, &
       8.9691635875230280d-01, 9.0847706934073180d-01, 9.1941573679012767d-01, &
       9.2971570333155551d-01, 9.3936128383910689d-01, 9.4833778971938532d-01, &
       9.5663155128587885d-01, 9.6422993858622297d-01, 9.7112138065493636d-01, &
       9.7729538317181741d-01, 9.8274254452189957d-01, 9.8745457029286388d-01, &
       9.9142428636931457d-01, 9.9464565124987780d-01, 9.9711377048284411d-01, &
       9.9882493219911883d-01, 9.9977691132581525d-01 ]
  real(8), parameter :: weights(80) = [ &
       5.7247500159312789d-04, 1.3317667947567553d-03, 2.0901565623475198d-03, &
       2.8454612257018510d-03, 3.5964523840590029d-03, 4.3419726346306375d-03, &
       5.0808830205514733d-03, 5.8120570603987206d-03, 6.5343807962006794d-03, &
       7.2467540202543678d-03, 7.9480917918628990d-03, 8.6373260281347296d-03, &
       9.3134071041496083d-03, 9.9753054390708338d-03, 1.0622013057891096d-02, &
       1.1252545123166173d-02, 1.1865941432964948d-02, 1.2461267882057803d-02, &
       1.3037617883782463d-02, 1.3594113750243124d-02, 1.4129908028638477d-02, &
       1.4644184791633829d-02, 1.5136160879779054d-02, 1.5605087094057356d-02, &
       1.6050249336743934d-02, 1.6470969698822686d-02, 1.6866607492305737d-02, &
       1.7236560225876888d-02, 1.7580264522373778d-02, 1.7897196976708017d-02, &
       1.8186874952917941d-02, 1.8448857319137962d-02, 1.8682745119365220d-02, &
       1.8888182181000673d-02, 1.9064855657238776d-02, 1.9212496503479698d-02, &
       1.9330879887038188d-02, 1.9419825529525949d-02, 1.9479197981384724d-02, &
       1.9508906828153299d-02, 1.9508906828153299d-02, 1.9479197981384724d-02, &
       1.9419825529525949d-02, 1.9330879887038188d-02, 1.9212496503479698d-02, &
       1.9064855657238776d-02, 1.8888182181000673d-02, 1.8682745119365220d-02, &
       1.8448857319137962d-02, 1.8186874952917941d-02, 1.7897196976708017d-02, &
       1.7580264522373778d-02, 1.7236560225876888d-02, 1.6866607492305737d-02, &
       1.6470969698822686d-02, 1.6050249336743934d-02, 1.5605087094057356d-02, &
       1.5136160879779054d-02, 1.4644184791633829d-02, 1.4129908028638477d-02, &
       1.3594113750243124d-02, 1.3037617883782463d-02, 1.2461267882057803d-02, &
       1.1865941432964948d-02, 1.1252545123166173d-02, 1.0622013057891096d-02, &
       9.9753054390708338d-03, 9.3134071041496083d-03, 8.6373260281347296d-03, &
       7.9480917918628990d-03, 7.2467540202543678d-03, 6.5343807962006794d-03, &
       5.8120570603987206d-03, 5.0808830205514733d-03, 4.3419726346306375d-03, &
       3.5964523840590029d-03, 2.8454612257018510d-03, 2.0901565623475198d-03, &
       1.3317667947567553d-03, 5.7247500159312789d-04 ]

  ! F_{1/2}(eta), normalized to exp(eta) in the dilute limit.
  ! Substitute x=y**2 to remove the square-root behavior at x=0.
  if (eta < -24.d0) then
     value = exp(eta)
     derivative = value
     return
  end if
  end_point = sqrt(max(eta,0.d0)+44.d0)
  y = end_point*nodes
  occupation = 1.d0/(1.d0+exp(min(y*y-eta,700.d0)))
  kernel = weights*y*y*occupation
  value = 4.d0/sqrt(pi)*end_point*sum(kernel)
  derivative = 4.d0/sqrt(pi)*end_point*sum(kernel*(1.d0-occupation))
end subroutine fermi_half

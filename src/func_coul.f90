real(8) function func_coul(nz, ye, rho, t9)
  implicit none
  integer, intent(in) :: nz
  real(8), intent(in) :: ye, rho, t9
  real(8) :: unused

  call coulomb_terms(nz, ye, rho, t9, .false., func_coul, unused)
end function func_coul

subroutine coulomb_terms(nz, ye, rho, t9, with_derivative, energy, log_electron_derivative)

  use mod_const, only: rm_u, rkb, rkb_mev, e_esu, pi

  implicit none

  !..param.
  real*8, parameter:: a1 = - 0.898004d0
  real*8, parameter:: a2 =   0.96786d0
  real*8, parameter:: a3 =   0.220703d0
  real*8, parameter:: a4 = - 0.86097d0
  real*8, parameter:: a5 = - 2.52692d0
  real*8, parameter:: bet =  0.295614d0
  real*8, parameter:: r   =  1.98848d0

  !..io
  integer, intent(in):: nz
  real*8 , intent(in):: ye, rho, t9

  logical, intent(in) :: with_derivative
  real(8), intent(out) :: energy, log_electron_derivative
  real(8) :: fc, z, t, inv_a_e, gam


  z = dble(nz)
  t = t9 *1.d9


  inv_a_e = exp((log(4.d0*pi/(3.d0*rm_u)) + log(rho) + log(ye)) / 3.d0)
  gam = z**(5.d0/3.d0) * e_esu**2 * inv_a_e / (rkb*t)

  if ( gam > 1.d0 ) then
     fc = a1 *gam + 4.d0 *a2 *gam**0.25d0 &
          & - 4.d0 *a3 *gam**(-0.25d0) + a4 *log( gam ) + a5
  else
     fc = - 1.d0 /sqrt( 3.d0 ) *gam**1.5d0 + bet /r * gam**r
  end if

  energy = rkb_mev *t *fc

  if (.not. with_derivative) return
  ! Gamma is proportional to n_e^(1/3). Return dF_C/d(log n_e) in MeV.
  if (gam > 1.d0) then
     log_electron_derivative = a1*gam + a2*gam**0.25d0 + a3*gam**(-0.25d0) + a4
  else
     log_electron_derivative = -sqrt(3.d0)/2.d0*gam**1.5d0 + bet*gam**r
  end if
  log_electron_derivative = rkb_mev*t*log_electron_derivative/3.d0
end subroutine coulomb_terms

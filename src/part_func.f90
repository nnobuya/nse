subroutine part_func(ye, rho, t9, gel)
  use mod_const, only: pi, rm_u, rkb, h, beta
  use mod_set, only: nel, ra, rz, be, ct9, cpt, spin, nz, i_proton, grid_interval
  implicit none

  real(8), intent(in) :: t9, rho, ye
  real(8), intent(out) :: gel(nel)
  real(8), external :: func_coul
  real(8) :: fraction, coulomb(nel), thermal
  integer :: i, k

  k = grid_interval(ct9, t9)
  fraction = (t9-ct9(k)) / (ct9(k+1)-ct9(k))
  do i = 1, nel
     coulomb(i) = func_coul(nz(i), ye, rho, t9)
  end do
  thermal = 2.5d0*log10(rm_u) + 1.5d0*log10(t9*1.d9*rkb*2.d0*pi) - 3.d0*log10(h)
  gel = thermal + (1.d0-fraction)*cpt(k,:) + fraction*cpt(k+1,:) &
       + log10(2.d0*spin+1.d0) + 2.5d0*log10(ra) &
       + (be + rz*coulomb(i_proton)-coulomb) * beta / t9 / log(10.d0)
end subroutine part_func

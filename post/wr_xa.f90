program wr_xa
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_negative_inf
  use, intrinsic :: iso_fortran_env, only: iostat_end
  implicit none

  integer :: nel, status
  integer, allocatable :: na(:), nz(:)
  real(8), allocatable :: x(:)
  logical, allocatable :: other(:)
  real(8) :: time, ye, rho, t9, ye_in, rho_in, t9_in, fraction, log_fraction

  open(50,file='../res/nse.dat',status='old',form='unformatted',action='read')
  open(60,file='./xa.dat',status='replace',action='write')
  read(50) nel
  allocate(na(nel),nz(nel),x(nel),other(nel))
  read(50) na,nz
  other = na /= 1 .and. (na /= 4 .or. nz /= 2)

  do
     read(50,iostat=status) time,ye,rho,t9,ye_in,rho_in,t9_in,x
     if (status == iostat_end) exit
     if (status /= 0) error stop 'Invalid NSE composition record'
     fraction = sum(x,mask=other)
     log_fraction = ieee_value(0.d0,ieee_negative_inf)
     if (fraction > 0.d0) log_fraction = log10(fraction)
     write(60,'(4(1x,es17.9e3))') ye,rho,t9,log_fraction
  end do
end program wr_xa

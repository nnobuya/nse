program rhoye
  use, intrinsic :: iso_fortran_env, only: iostat_end
  implicit none

  real(8) :: time, ye, t9, log_rho
  integer :: step, nse_status, weak_status, io, status, counts(0:4), bit

  character(len=128) :: header
  logical :: bit_masks

  open(50,file='../res/nse.log',status='old',action='read')
  open(60,file='./res/conv_not.dat',status='replace',action='write')
  open(61,file='./res/conv_good.dat',status='replace',action='write')
  open(62,file='./res/conv_bad.dat',status='replace',action='write')
  read(50,'(a)') header
  bit_masks = index(header,'bit masks') /= 0

  counts = 0
  do
     read(50,*,iostat=status) step,time,ye,t9,log_rho,nse_status,weak_status
     if (status == iostat_end) exit
     if (status /= 0) error stop 'Invalid NSE log record'
     if (.not. bit_masks) then
        select case (nse_status)
        case (3)
           nse_status = 4
        case (4)
           nse_status = 8
        end select
     end if
     if (nse_status < 0 .or. nse_status > 15) error stop 'Unknown NSE result status'
     if (nse_status == 0) then
        counts(0) = counts(0)+1
        io = 61
     else
        do bit = 0, 3
           if (btest(nse_status,bit)) counts(bit+1) = counts(bit+1)+1
        end do
        io = merge(60,62,btest(nse_status,0))
     end if
     write(io,'(4(1x,es17.9e3),1x,i0)') ye,log_rho,log10(t9),log_rho+log10(ye),nse_status
  end do

  write(*,'(a,5(1x,i0))') 'Accepted, solver failure, density outside, temperature outside, degenerate:', counts
end program rhoye

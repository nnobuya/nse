module mod_ffn
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_const, only: nel
  use mod_set, only: na, nz, grid_interval
  implicit none
  private
  public :: ibm, ifn, jfn, ffn_init, weak_coordinates, weak_not_evaluated, sffn

  integer, parameter :: weak_temp_limit = 1, weak_density_limit = 2, weak_not_evaluated = 4

  integer, parameter :: nt_ffn = 13, nrho_ffn = 11
  real(8), parameter :: t_ffn(nt_ffn) = log10([0.01d0, 0.10d0, 0.20d0, 0.40d0, 0.70d0, &
       1.d0, 1.5d0, 2.d0, 3.d0, 5.d0, 10.d0, 30.d0, 100.d0])
  real(8), parameter :: rho_ffn(nrho_ffn) = [1.d0, 2.d0, 3.d0, 4.d0, 5.d0, 6.d0, &
       7.d0, 8.d0, 9.d0, 10.d0, 11.d0]
  integer :: ibm
  integer, allocatable :: ifn(:), jfn(:)
  real(8), allocatable :: raef(:,:,:), ranf(:,:,:), rabf(:,:,:), rapf(:,:,:)

contains

  subroutine ffn_init(io_ecap, io_pcap)
    integer, intent(in) :: io_ecap, io_pcap
    integer :: i, j, k, count_pc, a_ec, z_ec, a_pc, z_pc
    character(len=3) :: type_ec, type_pc

    read(io_ecap,*) ibm
    read(io_pcap,*) count_pc
    if (ibm < 1 .or. ibm /= count_pc) error stop 'Weak tables have different or empty channel counts'
    allocate(ifn(ibm), jfn(ibm), raef(nt_ffn,nrho_ffn,ibm), ranf(nt_ffn,nrho_ffn,ibm), &
         rabf(nt_ffn,nrho_ffn,ibm), rapf(nt_ffn,nrho_ffn,ibm))

    do k = 1, ibm
       read(io_ecap,*) z_ec, a_ec, type_ec
       read(io_pcap,*) z_pc, a_pc, type_pc
       if (a_ec /= a_pc .or. z_ec /= z_pc+1 .or. z_pc < 0 .or. z_ec > a_ec) then
          error stop 'Weak table parent identifiers do not form an isobar pair'
       end if
       if (type_ec == 'ANA' .or. type_pc == 'ANA') error stop 'Unverified ANA weak rate record'
       ifn(k) = nuclide(a_ec,z_ec)
       jfn(k) = nuclide(a_pc,z_pc)
       if ((ifn(k) > 0 .and. any(ifn(:k-1) == ifn(k))) .or. &
           (jfn(k) > 0 .and. any(jfn(:k-1) == jfn(k)))) error stop 'Duplicate parent in the weak tables'
       read(io_ecap,'(11f8.3)') ((raef(i,j,k),j=1,nrho_ffn),i=1,nt_ffn)
       read(io_ecap,'(11f8.3)') ((ranf(i,j,k),j=1,nrho_ffn),i=1,nt_ffn)
       read(io_pcap,'(11f8.3)') ((rabf(i,j,k),j=1,nrho_ffn),i=1,nt_ffn)
       read(io_pcap,'(11f8.3)') ((rapf(i,j,k),j=1,nrho_ffn),i=1,nt_ffn)
    end do
    close(io_ecap)
    close(io_pcap)

    if (.not. all(ieee_is_finite(raef)) .or. .not. all(ieee_is_finite(ranf)) .or. &
        .not. all(ieee_is_finite(rabf)) .or. .not. all(ieee_is_finite(rapf))) error stop 'Nonfinite weak rate table'

  contains

    integer function nuclide(a, z) result(index)
      integer, intent(in) :: a, z
      integer :: i

      index = 0
      do i = 1, nel
         if (na(i) == a .and. nz(i) == z) then
            index = i
            return
         end if
      end do
    end function nuclide

  end subroutine ffn_init

  subroutine weak_coordinates(t9, rho, ye, log_t9, log_rhoye, status)
    real(8), intent(in) :: t9, rho, ye
    real(8), intent(out) :: log_t9, log_rhoye
    integer, intent(out) :: status

    log_t9 = log10(t9)
    log_rhoye = log10(rho) + log10(ye)
    status = 0
    if (log_t9 < t_ffn(1) .or. log_t9 > t_ffn(nt_ffn)) status = ior(status, weak_temp_limit)
    if (log_rhoye < rho_ffn(1) .or. log_rhoye > rho_ffn(nrho_ffn)) status = ior(status, weak_density_limit)
    log_t9 = max(t_ffn(1), min(t_ffn(nt_ffn), log_t9))
    log_rhoye = max(rho_ffn(1), min(rho_ffn(nrho_ffn), log_rhoye))
  end subroutine weak_coordinates

  subroutine sffn(t, d, recr, recn, rpcr, rpcn)
    real(8), intent(in) :: t, d
    real(8), intent(out) :: recr(ibm), recn(ibm), rpcr(ibm), rpcn(ibm)
    real(8) :: wt_local, wd_local, weights(2,2)
    integer :: i, it, id

    it = grid_interval(t_ffn, t)
    id = grid_interval(rho_ffn, d)
    wt_local = (t-t_ffn(it)) / (t_ffn(it+1)-t_ffn(it))
    wd_local = (d-rho_ffn(id)) / (rho_ffn(id+1)-rho_ffn(id))
    weights(:,1) = [1.d0-wt_local,wt_local] * (1.d0-wd_local)
    weights(:,2) = [1.d0-wt_local,wt_local] * wd_local

    do i = 1, ibm
       recr(i) = interpolate(raef(it:it+1,id:id+1,i))
       recn(i) = interpolate(ranf(it:it+1,id:id+1,i))
       rpcr(i) = interpolate(rabf(it:it+1,id:id+1,i))
       rpcn(i) = interpolate(rapf(it:it+1,id:id+1,i))
    end do

  contains

    real(8) function interpolate(values) result(rate)
      real(8), intent(in) :: values(:,:)
      logical :: available(2,2)

      ! Values near -99 encode a zero rate, not a finite log-rate.
      available = values > -90.d0
      if (all(available .or. weights == 0.d0)) then
         rate = 10.d0 ** sum(values*weights)
      else
         rate = sum(weights * merge(10.d0**values,0.d0,available))
      end if
    end function interpolate

  end subroutine sffn

end module mod_ffn

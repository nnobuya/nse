subroutine sstate(log_t9, log_rhoye, x, enu_ec, enu_pc, dyedt_ec, dyedt_pc, qv_ave)
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use mod_const, only: nel, rm_u
  use mod_set, only: ra, nz, qm
  use mod_ffn, only: ibm, ifn, jfn, sffn
  implicit none

  real(8), intent(in) :: log_t9, log_rhoye, x(nel)
  real(8), intent(out) :: enu_ec, enu_pc, dyedt_ec, dyedt_pc, qv_ave
  ! Tabulated energy loss is in MeV per target per second.
  real(8), parameter :: mev_per_baryon_to_erg_per_g = 1.602176634d-6 / rm_u
  real(8) :: recr(ibm), recn(ibm), rpcr(ibm), rpcn(ibm)
  real(8) :: y_ec, y_pc, q_sum, heavies
  integer :: k, i, j

  call sffn(log_t9, log_rhoye, recr, recn, rpcr, rpcn)
  dyedt_ec = 0.d0
  dyedt_pc = 0.d0
  enu_ec = 0.d0
  enu_pc = 0.d0
  heavies = 0.d0
  q_sum = 0.d0
  do k = 1, ibm
     i = ifn(k)
     j = jfn(k)
     ! The two directions have independent parent abundances.
     if (i > 0) then
        y_ec = x(i) / ra(i)
        dyedt_ec = dyedt_ec - recr(k)*y_ec
        enu_ec = enu_ec + recn(k)*y_ec
        if (j > 0 .and. nz(i) >= 6) then
           heavies = heavies + y_ec
           q_sum = q_sum + (qm(j)-qm(i)+0.511d0)*y_ec
        end if
     end if
     if (j > 0) then
        y_pc = x(j) / ra(j)
        dyedt_pc = dyedt_pc + rpcr(k)*y_pc
        enu_pc = enu_pc + rpcn(k)*y_pc
     end if
  end do
  enu_ec = enu_ec * mev_per_baryon_to_erg_per_g
  enu_pc = enu_pc * mev_per_baryon_to_erg_per_g
  qv_ave = ieee_value(0.d0, ieee_quiet_nan)
  if (heavies > 0.d0) qv_ave = q_sum / heavies
end subroutine sstate

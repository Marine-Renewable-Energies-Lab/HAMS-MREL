!> Unit tests for the finite-depth Green function (FinGreen3D.f90).
!>  1. G at the self point (R=0, z=z') must equal G at R=1e-4 m (LINTON SR->0 limit).
!>  2. G must be continuous across R/h = 0.03, where LINTON hands over to EIGENE_DIRECT (0.02 and PIDCOCK before
!>     December 2026).
!>  3. Below R/h = 0.02 and up to nu*h = 50, G and its derivatives must not scatter when R
!>     moves by rounding size. The epsilon algorithm in PIDCOCK did, by up to 1e5 in dG/dR*h^2.
!>  4. There they must match a direct sum of the eigenfunction series at any depth. LINTON
!>     run in metres had errors growing with h (G*h up to 1 at h = 1000), from its absolute
!>     tolerances; it is now run in units of h.
!>  5. The routine choice follows the limits R/h < 0.03 and nu*h <= 50 exactly (FIELD absent).
!>  6. With FIELD, EIGENE_DIRECT (R/h 0.05 to 0.5) must match a direct sum of the series with its early stop (TOL).
!>  7. With FIELD, EIGENE_DIRECT also takes R/h 0.03 to 0.05 at nu*h <= 50 and must match the direct sum there; the
!>     series choice of FIELD_SERIES follows its limits (LINTON below 0.03, with 40 terms above nu*h = 50; EIGENE_DIRECT
!>     from 0.03 at every nu*h and R/h).
!>  8. With FIELD, above nu*h = 50 (LINTON with 40 terms, EIGENE_DIRECT) and from R/h = 0.5 (EIGENE_DIRECT, not EIGEN)
!>     the values must match the direct sum.
!>  9. FIELD absent, FIELD, and FIELD with FIELD_DIPOLE give the same values to the bit (one series choice since
!>     December 2026).
!> 10. The reciprocal output (GRNP) of FINGREEN3D_R and FINGREEN3D matches the call with the two points swapped, and the
!>     direct output is the same to the bit with and without it (December 2026).
!> 11. ERFCC (the intrinsic erfc since December 2026) matches 1 - ERROR, and keeps its relative accuracy for large x.
!> 12. The per-thread caches of EIGENE_DIRECT do not change its values: the same call gives the same bits after calls
!>     at other frequencies, depths, points and distances.
module test_fingreen3d
  use testdrive, only : new_unittest, unittest_type, error_type, check
  use FinGreen3D_Open, only : DEEP_NUH, FINGREEN3D, FINGREEN3D_R, LINTON_SCALED, PIDCOCK, EIGENE_DIRECT, EIGEN, ERFCC
  use FinGrnExtSubs, only : ERF_SERIES => ERROR
  use direct_sum_green_mod, only : direct_sum_green
  use INFG3D_Open, only : INFGREEN3D
  use Const_mod, only : GRAV => G
  implicit none
  private
  public :: collect_fingreen3d, collect_deep_water_switch

  integer, parameter :: NK = 200
  real(8), parameter :: OMEGAS(3) = [0.3d0, 0.8d0, 1.5d0]
  real(8), parameter :: DEPTHS(2) = [70d0, 150d0]

  ! Grid for the small-R tests, in units of h. Depth pairs (zf/h, zp/h) near the surface,
  ! at the same depth, and deeper. nu*h = 0.018 is example 5 at 0.05 rad/s.
  real(8), parameter :: SR_DEPTHS(3) = [10d0, 100d0, 1000d0]
  real(8), parameter :: SR_NUH(4) = [0.018d0, 1d0, 20d0, 50d0]
  real(8), parameter :: SR_RH(5) = [0.0006d0, 0.002d0, 0.005d0, 0.01d0, 0.015d0]
  real(8), parameter :: SR_ZF(6) = [-0.003d0, -0.01d0, -0.03d0, -0.1d0, -0.3d0, -0.06d0]
  real(8), parameter :: SR_ZP(6) = [-0.03d0, -0.003d0, -0.03d0, -0.2d0, -0.5d0, -0.06d0]
  ! Irregular-frequency lid points lie on z = 0.
  real(8), parameter :: LID_ZF(2) = [0d0, 0d0]
  real(8), parameter :: LID_ZP(2) = [-0.03d0, 0d0]

contains

  subroutine collect_fingreen3d(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
      new_unittest("selfterm_continuity", test_selfterm_continuity), &
      new_unittest("linton_pidcock_continuity", test_linton_pidcock_continuity), &
      new_unittest("small_r_no_scatter", test_small_r_no_scatter), &
      new_unittest("small_r_matches_direct_sum", test_small_r_matches_direct_sum), &
      new_unittest("linton_limit", test_linton_limit), &
      new_unittest("field_eigene_matches_direct_sum", test_field_eigene_matches_direct_sum), &
      new_unittest("field_band_matches_direct_sum", test_field_band_matches_direct_sum), &
      new_unittest("field_series_choice", test_field_series_choice), &
      new_unittest("field_high_nuh_matches_direct_sum", test_field_high_nuh), &
      new_unittest("field_far_matches_direct_sum", test_field_far), &
      new_unittest("one_series_for_all_routes", test_field_dipole_ladder), &
      new_unittest("reciprocal_matches_swapped_call", test_reciprocal_r), &
      new_unittest("reciprocal_fingreen3d_flags", test_reciprocal_xyz), &
      new_unittest("erfc_matches_series", test_erfc), &
      new_unittest("eigene_cache_history_free", test_eigene_cache) ]
  end subroutine collect_fingreen3d

  !> DEEP_NUH is module state read by every FINGREEN3D call, so its test runs in a serial suite of its own.
  subroutine collect_deep_water_switch(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ new_unittest("deep_water_switch", test_deep_switch) ]
  end subroutine collect_deep_water_switch

  subroutine test_selfterm_continuity(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: WVN(NK), V, W, H
    complex(8) :: g0(3), g1(3)
    integer :: i, j
    external :: DISPERSION
    do j = 1, size(DEPTHS)
      do i = 1, size(OMEGAS)
        H = DEPTHS(j); W = OMEGAS(i); V = W*W/GRAV
        call DISPERSION(WVN, NK, W, H)
        call FINGREEN3D_R(0d0,  -20d0, -20d0, V, WVN, NK, H, g0, 1)
        call FINGREEN3D_R(1d-4, -20d0, -20d0, V, WVN, NK, H, g1, 1)
        call check(error, abs(g0(1) - g1(1)) < 1d-6*abs(g1(1)), &
                   "LINTON self-term (R=0) not continuous with R=1e-4")
        if (allocated(error)) return
      end do
    end do
  end subroutine test_selfterm_continuity

  subroutine test_linton_pidcock_continuity(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: WVN(NK), V, W, H
    complex(8) :: gl(3), gp(3)
    integer :: i, j
    external :: DISPERSION
    do j = 1, size(DEPTHS)
      do i = 1, size(OMEGAS)
        H = DEPTHS(j); W = OMEGAS(i); V = W*W/GRAV
        call DISPERSION(WVN, NK, W, H)
        call FINGREEN3D_R(0.99999d0*3d-2*H, -20d0, -24d0, V, WVN, NK, H, gl, 1)
        call FINGREEN3D_R(1.00001d0*3d-2*H, -20d0, -24d0, V, WVN, NK, H, gp, 1)
        call check(error, abs(gl(1) - gp(1)) < 1d-2*abs(gp(1)), &
                   "G jumps across R/h = 0.03 (LINTON -> EIGENE_DIRECT)")
        if (allocated(error)) return
      end do
    end do
  end subroutine test_linton_pidcock_continuity

  !> Set V and the wave numbers for a given nu*h and depth.
  subroutine set_frequency(nuh, H, V, WVN)
    real(8), intent(in) :: nuh, H
    real(8), intent(out) :: V, WVN(NK)
    external :: DISPERSION
    V = nuh/H
    call DISPERSION(WVN, NK, sqrt(V*GRAV), H)
  end subroutine set_frequency

  subroutine test_small_r_no_scatter(error)
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: NS = 20
    real(8) :: WVN(NK), V, H, R, s(4, NS), spread, zf(8), zp(8)
    complex(8) :: g(3)
    integer :: ih, iv, ir, iz, k
    character(len=160) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(SR_NUH)
        call set_frequency(SR_NUH(iv), H, V, WVN)
        do ir = 1, size(SR_RH)
          do iz = 1, size(zf)
            do k = 1, NS
              R = SR_RH(ir)*H*(1d0 + k*2d-11)
              call FINGREEN3D_R(R, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g, 1)
              s(:, k) = [real(g(2)), aimag(g(2)), real(g(3)), aimag(g(3))]*H**2
            end do
            spread = maxval(maxval(s, dim=2) - minval(s, dim=2))
            write(msg, '(A,ES9.2,A,F6.1,A,F7.4,A,2F7.3)') "dG/dR or dG/dz *h^2 scatters by ", &
              spread, " at h = ", H, ", R/h = ", SR_RH(ir), ", z/h = ", zf(iz), zp(iz)
            call check(error, spread < 1d0, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_small_r_no_scatter

  subroutine test_small_r_matches_direct_sum(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: WVN(NK), V, H, R, zf(8), zp(8), e(3)
    complex(8) :: g(3), ref(3)
    integer :: ih, iv, ir, iz
    character(len=200) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(SR_NUH)
        call set_frequency(SR_NUH(iv), H, V, WVN)
        do ir = 1, size(SR_RH)
          R = SR_RH(ir)*H
          do iz = 1, size(zf)
            call FINGREEN3D_R(R, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g, 1)
            call direct_sum_green(R, zf(iz)*H, zp(iz)*H, V, WVN(1), H, ref)
            e = [abs(g(1) - ref(1))*H, abs(g(2) - ref(2))*H**2, abs(g(3) - ref(3))*H**2]
            write(msg, '(A,3ES9.2,A,F6.1,A,F6.3,A,F7.4,A,2F7.3)') "error against direct sum (G*h, dG/dR*h^2, dG/dz*h^2) ", &
              e, " at h = ", H, ", nu*h = ", SR_NUH(iv), ", R/h = ", SR_RH(ir), ", z/h = ", zf(iz), zp(iz)
            ! Largest errors measured: 2.6e-5, 4e-4 and 1.1e-3 (at nu*h = 50), so the limits
            ! leave a margin of about 10. PIDCOCK misses them by up to 1e3.
            call check(error, e(1) < 1d-3 .and. e(2) < 5d-3 .and. e(3) < 1d-2, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_small_r_matches_direct_sum

  !> With FIELD, R/h from 0.05 to 0.5 takes EIGENE_DIRECT, which stops its evanescent sum early (TOL). Its G and
  !> derivatives must match a direct sum of the series, relative to the largest of each over the R/h of a row.
  subroutine test_field_eigene_matches_direct_sum(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: RH(5) = [0.05d0, 0.1d0, 0.2d0, 0.3d0, 0.45d0]
    real(8), parameter :: NUH(5) = [0.018d0, 1d0, 5d0, 20d0, 50d0]
    real(8) :: WVN(NK), V, H, zf(8), zp(8), e(3), emax(3), scale(3)
    complex(8) :: g(3, size(RH)), ref(3, size(RH))
    integer :: ih, iv, ir, iz
    character(len=220) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    emax = 0d0
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(NUH)
        call set_frequency(NUH(iv), H, V, WVN)
        do iz = 1, size(zf)
          do ir = 1, size(RH)
            call FINGREEN3D_R(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g(:, ir), 1, FIELD=.true.)
            call direct_sum_green(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN(1), H, ref(:, ir))
          end do
          scale = maxval(abs(ref), dim=2)
          do ir = 1, size(RH)
            e = abs(g(:, ir) - ref(:, ir))/scale
            emax = max(emax, e)
            write(msg, '(A,3ES9.2,A,F6.1,A,F6.3,A,F5.2,A,2F7.3)') "error against direct sum (G, dG/dR, dG/dz; " // &
              "relative to the row max) ", e, " at h = ", H, ", nu*h = ", NUH(iv), ", R/h = ", RH(ir), ", z/h = ", &
              zf(iz), zp(iz)
            ! Largest errors measured with TOL = 1e-8: 2.0e-8, 5.6e-5 and 2.3e-5, so the limits leave a margin of
            ! about 10; TOL = 1e-6 misses them (1.6e-3 in dG/dR at R/h = 0.05).
            call check(error, e(1) < 2d-7 .and. e(2) < 6d-4 .and. e(3) < 3d-4, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
    print '(A,3ES10.2)', "   field EIGENE_DIRECT, largest relative errors (G, dG/dR, dG/dz):", emax
  end subroutine test_field_eigene_matches_direct_sum

  !> With FIELD, R/h from 0.03 to 0.05 at nu*h <= 50 takes EIGENE_DIRECT over its 200 roots (LINTON before). In units of h
  !> as the small-R test: measured at most 8e-8, 5.5e-5 and 2.6e-5 (G*h, dG/dR*h^2, dG/dz*h^2); LINTON 6.7e-5, 5.5e-4, 1.1e-3.
  subroutine test_field_band_matches_direct_sum(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: RH(5) = [0.03d0, 0.035d0, 0.04d0, 0.045d0, 0.049d0]
    real(8), parameter :: NUH(5) = [0.018d0, 1d0, 5d0, 20d0, 50d0]
    real(8) :: WVN(NK), V, H, zf(8), zp(8), e(3)
    complex(8) :: g(3), ref(3)
    integer :: ih, iv, ir, iz
    character(len=220) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(NUH)
        call set_frequency(NUH(iv), H, V, WVN)
        do ir = 1, size(RH)
          do iz = 1, size(zf)
            call FINGREEN3D_R(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g, 1, FIELD=.true.)
            call direct_sum_green(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN(1), H, ref)
            e = [abs(g(1) - ref(1))*H, abs(g(2) - ref(2))*H**2, abs(g(3) - ref(3))*H**2]
            write(msg, '(A,3ES9.2,A,F6.1,A,F6.3,A,F6.3,A,2F7.3)') "field error against direct sum (G*h, dG/dR*h^2, " // &
              "dG/dz*h^2) ", e, " at h = ", H, ", nu*h = ", NUH(iv), ", R/h = ", RH(ir), ", z/h = ", zf(iz), zp(iz)
            call check(error, e(1) < 1d-6 .and. e(2) < 5d-4 .and. e(3) < 3d-4, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_field_band_matches_direct_sum

  !> FIELD_SERIES picks LINTON below R/h = 0.03 (with 40 terms above nu*h = 50) and EIGENE_DIRECT from R/h = 0.03 at
  !> every nu*h, also from R/h = 0.5 (no PIDCOCK and no EIGEN with FIELD).
  subroutine test_field_series_choice(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: NUHS(9) = [20d0, 20d0, 50d0, 60d0, 60d0, 60d0, 20d0, 20d0, 120d0]
    real(8), parameter :: RHS(9) = [0.029d0, 0.031d0, 0.031d0, 0.031d0, 0.01d0, 0.0002d0, 0.049d0, 0.6d0, 2d0]
    integer, parameter :: WANT(9) = [1, 2, 2, 2, 3, 3, 2, 2, 2]  ! 1 LINTON, 2 EIGENE_DIRECT, 3 LINTON with 40 terms
    real(8), parameter :: H = 100d0, ZF = -3d0, ZP = -6d0
    real(8) :: WVN(NK), V, d(3)
    complex(8) :: g(3), w(3, 3)
    integer :: i
    character(len=160) :: msg
    do i = 1, size(NUHS)
      call set_frequency(NUHS(i), H, V, WVN)
      call FINGREEN3D_R(RHS(i)*H, ZF, ZP, V, WVN, NK, H, g, 1, FIELD=.true.)
      call LINTON_SCALED(RHS(i)*H, ZF, ZP, V, WVN, NK, H, w(:, 1))
      call EIGENE_DIRECT(RHS(i)*H, ZF, ZP, WVN(1), WVN, NK, H, w(:, 2))
      call LINTON_SCALED(RHS(i)*H, ZF, ZP, V, WVN, NK, H, w(:, 3), NTERM=40)
      d = [maxval(abs(g - w(:, 1))), maxval(abs(g - w(:, 2))), maxval(abs(g - w(:, 3)))]
      write(msg, '(A,F6.1,A,F7.4,A,I0,A,3ES9.2)') "wrong field series at nu*h = ", NUHS(i), ", R/h = ", RHS(i), &
        ", expected ", WANT(i), ", differences ", d
      ! the series itself to round-off (FINGREEN3D_R may round once differently); 20 and 40 terms of LINTON differ where
      ! the 20-term sum has not converged (nu*h > 50)
      call check(error, d(WANT(i)) <= 1d-12*maxval(abs(g)), trim(msg))
      if (allocated(error)) return
      if (WANT(i) == 3) call check(error, d(1) > 1d-9*maxval(abs(g)), "20 and 40 terms agree: "//trim(msg))
      if (allocated(error)) return
    end do
  end subroutine test_field_series_choice

  !> Above nu*h = 50, with FIELD: LINTON with 40 terms below R/h = 0.03, EIGENE_DIRECT from 0.03. In units of h, measured at
  !> most 3.7e-5, 1.6e-3 and 5.3e-3 (G*h, dG/dR*h^2, dG/dz*h^2; up to nu*h = 100), so the limits leave a margin of about 10.
  !> PIDCOCK with Limes, used here before, was 1e4 to 1e6 off at R/h <= 0.005.
  subroutine test_field_high_nuh(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: RH(9) = [0.0002d0, 0.0006d0, 0.002d0, 0.005d0, 0.01d0, 0.02d0, 0.029d0, 0.035d0, 0.049d0]
    real(8), parameter :: NUH(5) = [50.1d0, 55d0, 62d0, 80d0, 100d0]
    real(8) :: WVN(NK), V, H, zf(8), zp(8), e(3)
    complex(8) :: g(3), ref(3)
    integer :: ih, iv, ir, iz
    character(len=220) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(NUH)
        call set_frequency(NUH(iv), H, V, WVN)
        do ir = 1, size(RH)
          do iz = 1, size(zf)
            call FINGREEN3D_R(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g, 1, FIELD=.true.)
            call direct_sum_green(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN(1), H, ref)
            e = [abs(g(1) - ref(1))*H, abs(g(2) - ref(2))*H**2, abs(g(3) - ref(3))*H**2]
            write(msg, '(A,3ES9.2,A,F6.1,A,F6.1,A,F7.4,A,2F7.3)') "field error above nu*h = 50 (G*h, dG/dR*h^2, " // &
              "dG/dz*h^2) ", e, " at h = ", H, ", nu*h = ", NUH(iv), ", R/h = ", RH(ir), ", z/h = ", zf(iz), zp(iz)
            call check(error, e(1) < 4d-4 .and. e(2) < 2d-2 .and. e(3) < 5d-2, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_field_high_nuh

  !> From R/h = 0.5, with FIELD: EIGENE_DIRECT, not EIGEN, whose stop is absolute (1e-6 m): EIGEN was 2e-3, 3e-2, 2e-1 off
  !> in dG/dz*h^2 at h = 10, 100, 1000 m, EIGENE_DIRECT 2e-9 (measured), so the limit is 1e-7 at every depth.
  subroutine test_field_far(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: RH(4) = [0.5d0, 1d0, 2d0, 4d0]
    real(8), parameter :: NUH(5) = [0.018d0, 0.2d0, 5d0, 20d0, 62d0]
    real(8) :: WVN(NK), V, H, zf(8), zp(8), e(3)
    complex(8) :: g(3), ref(3)
    integer :: ih, iv, ir, iz
    character(len=220) :: msg
    zf = [SR_ZF, LID_ZF]; zp = [SR_ZP, LID_ZP]
    do ih = 1, size(SR_DEPTHS)
      H = SR_DEPTHS(ih)
      do iv = 1, size(NUH)
        call set_frequency(NUH(iv), H, V, WVN)
        do ir = 1, size(RH)
          do iz = 1, size(zf)
            call FINGREEN3D_R(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN, NK, H, g, 1, FIELD=.true.)
            call direct_sum_green(RH(ir)*H, zf(iz)*H, zp(iz)*H, V, WVN(1), H, ref)
            e = [abs(g(1) - ref(1))*H, abs(g(2) - ref(2))*H**2, abs(g(3) - ref(3))*H**2]
            write(msg, '(A,3ES9.2,A,F7.1,A,F6.2,A,F5.2,A,2F7.3)') "field error from R/h = 0.5 (G*h, dG/dR*h^2, " // &
              "dG/dz*h^2) ", e, " at h = ", H, ", nu*h = ", NUH(iv), ", R/h = ", RH(ir), ", z/h = ", zf(iz), zp(iz)
            call check(error, all(e < 1d-7), trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_field_far

  !> Since December 2026 every caller takes the same series (FIELD_SERIES): the hull matrix (FIELD absent), the field
  !> passes (FIELD) and the dipole kernel (FIELD, FIELD_DIPOLE) give the same values, to the bit, at points in each range
  !> of the old ladders (LINTON, PIDCOCK below and above nu*h = 50, EIGENE, EIGEN).
  subroutine test_field_dipole_ladder(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: NUHS(8) = [20d0, 20d0, 60d0, 60d0, 20d0, 20d0, 60d0, 1.5d0]
    real(8), parameter :: RHS(8) = [0.01d0, 0.04d0, 0.01d0, 0.04d0, 0.2d0, 0.7d0, 0.0002d0, 0.58d0]
    real(8), parameter :: H = 100d0, ZF = -3d0, ZP = -6d0
    real(8) :: WVN(NK), V
    complex(8) :: g0(3), gf(3), gd(3)
    integer :: i
    character(len=160) :: msg
    do i = 1, size(NUHS)
      call set_frequency(NUHS(i), H, V, WVN)
      call FINGREEN3D_R(RHS(i)*H, ZF, ZP, V, WVN, NK, H, g0, 1)
      call FINGREEN3D_R(RHS(i)*H, ZF, ZP, V, WVN, NK, H, gf, 1, FIELD=.true.)
      call FINGREEN3D_R(RHS(i)*H, ZF, ZP, V, WVN, NK, H, gd, 1, FIELD=.true., FIELD_DIPOLE=.true.)
      write(msg, '(A,F6.1,A,F7.4,A,2ES9.2)') "routes differ at nu*h = ", NUHS(i), ", R/h = ", RHS(i), &
        ": hull - field, dipole - field ", maxval(abs(g0 - gf)), maxval(abs(gd - gf))
      call check(error, all(g0 == gf) .and. all(gd == gf), trim(msg))
      if (allocated(error)) return
    end do
  end subroutine test_field_dipole_ladder

  !> The series of each range: LINTON with 20 terms below R/h = 0.03 up to nu*h = 50, with 40 terms above (in place of
  !> PIDCOCK with Limes, which failed there), EIGENE_DIRECT from R/h = 0.03 (in place of PIDCOCK, EIGENE and EIGEN). The
  !> result must match the expected routine to rounding (inlining can change the last bits).
  subroutine test_linton_limit(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: H = 100d0, ZF = -1d0, ZP = -3d0
    real(8), parameter :: NUH(7) = [49.9d0, 50.1d0, 60d0, 60d0, 20d0, 20d0, 1.5d0]
    real(8), parameter :: RH(7) = [0.01d0, 0.01d0, 0.01d0, 0.0004d0, 0.0299d0, 0.0301d0, 0.58d0]
    integer, parameter :: WANT(7) = [1, 2, 2, 2, 1, 3, 3]   ! 1 LINTON (20), 2 LINTON (40), 3 EIGENE_DIRECT
    real(8) :: WVN(NK), V
    complex(8) :: g(3), w(3)
    integer :: i
    character(len=100) :: msg
    do i = 1, size(NUH)
      call set_frequency(NUH(i), H, V, WVN)
      call FINGREEN3D_R(RH(i)*H, ZF, ZP, V, WVN, NK, H, g, 1)
      select case (WANT(i))
      case (1); call LINTON_SCALED(RH(i)*H, ZF, ZP, V, WVN, NK, H, w)
      case (2); call LINTON_SCALED(RH(i)*H, ZF, ZP, V, WVN, NK, H, w, NTERM=40)
      case (3); call EIGENE_DIRECT(RH(i)*H, ZF, ZP, WVN(1), WVN, NK, H, w)
      end select
      write(msg, '(A,F5.1,A,F7.4,A,I0,A,ES9.2)') "wrong routine at nu*h = ", NUH(i), ", R/h = ", RH(i), &
        ", expected series ", WANT(i), ", difference ", maxval(abs(g - w)/abs(w))
      call check(error, maxval(abs(g - w)/abs(w)) < 1d-10, trim(msg))
      if (allocated(error)) return
    end do
  end subroutine test_linton_limit

  !> GRNP of FINGREEN3D_R is the call with ZF and ZP swapped, over both series (LINTON with 20 and 40 terms,
  !> EIGENE_DIRECT), with and without the Rankine terms (TAG 1, 2, 3), including R = 0 and ZF = ZP. The direct output
  !> must not change to the bit. The two directions sum the same terms in another order, so they agree to round-off;
  !> an adaptive split decided the other way at the AQUADF tolerance would show as up to 1e-6 of h*G (not seen).
  subroutine test_reciprocal_r(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: NUHS(6) = [0.018d0, 1d0, 20d0, 49.9d0, 60d0, 1.5d0]
    real(8), parameter :: RHS(8) = [0d0, 0.0006d0, 0.01d0, 0.0299d0, 0.0301d0, 0.2d0, 0.7d0, 2d0]
    real(8), parameter :: ZFS(5) = [-0.003d0, -0.03d0, -0.3d0, -0.06d0, -0.9d0]
    real(8), parameter :: ZPS(5) = [-0.03d0, -0.003d0, -0.5d0, -0.06d0, -0.1d0]
    real(8), parameter :: HS(2) = [10d0, 320d0]
    real(8) :: WVN(NK), V, H, rel, worst
    complex(8) :: g0(3), g(3), gp(3), gs(3)
    integer :: i, j, k, m, tag
    character(len=200) :: msg
    worst = 0d0
    do m = 1, size(HS)
      H = HS(m)
      do i = 1, size(NUHS)
        call set_frequency(NUHS(i), H, V, WVN)
        do j = 1, size(RHS)
          do k = 1, size(ZFS)
            if (RHS(j) == 0d0 .and. ZFS(k) /= ZPS(k)) cycle      ! R = 0 only at the self point of the hull matrix
            do tag = 1, 3
              if (tag == 3 .and. RHS(j) == 0d0) cycle
              call FINGREEN3D_R(RHS(j)*H, ZFS(k)*H, ZPS(k)*H, V, WVN, NK, H, g0, tag)
              call FINGREEN3D_R(RHS(j)*H, ZFS(k)*H, ZPS(k)*H, V, WVN, NK, H, g, tag, GRNP=gp)
              call FINGREEN3D_R(RHS(j)*H, ZPS(k)*H, ZFS(k)*H, V, WVN, NK, H, gs, tag)
              rel = maxval(abs(gp - gs))/maxval(abs(gs))
              worst = max(worst, rel)
              write(msg, '(A,F6.1,A,F7.4,A,2F7.3,A,I0,A,F6.1,A,ES9.2,L2)') "nu*h = ", NUHS(i), ", R/h = ", RHS(j), &
                ", z/h = ", ZFS(k), ZPS(k), ", tag ", tag, ", h = ", H, ": reciprocal off by ", rel, all(g == g0)
              call check(error, all(g == g0), "direct output changed with GRNP, "//trim(msg))
              if (allocated(error)) return
              call check(error, rel < 1d-10, trim(msg))
              if (allocated(error)) return
            end do
          end do
        end do
      end do
    end do
    print '(A,ES9.2)', "    reciprocal_matches_swapped_call: largest relative difference ", worst
  end subroutine test_reciprocal_r

  !> FINGREEN3D with GRNP and FLAGP: GRNP is the call FINGREEN3D(XP,XF,YP,YF,ZP,ZF,...,FLAGP), the horizontal
  !> derivatives included, for each pair of flags.
  subroutine test_reciprocal_xyz(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: H = 200d0
    real(8), parameter :: XA(3) = [3d0, -0.5d0, 25d0], YA(3) = [-1d0, 0.2d0, 40d0], ZA(3) = [-4d0, -12d0, -150d0]
    real(8), parameter :: XB(3) = [1d0, -0.4d0, -30d0], YB(3) = [2d0, 0.25d0, 10d0], ZB(3) = [-9d0, -12d0, -20d0]
    real(8), parameter :: NUHX(3) = [0.5d0, 20d0, 60d0]
    real(8) :: WVN(NK), V, rel
    complex(8) :: g0(4), g(4), gp(4), gs(4)
    integer :: i, k, fa, fb
    character(len=120) :: msg
    do k = 1, 3
      call set_frequency(NUHX(k), H, V, WVN)
      do i = 1, size(XA)
        do fa = 0, 1
          do fb = 0, 1
            call FINGREEN3D(XA(i), XB(i), YA(i), YB(i), ZA(i), ZB(i), V, WVN, NK, H, g0, fa)
            call FINGREEN3D(XA(i), XB(i), YA(i), YB(i), ZA(i), ZB(i), V, WVN, NK, H, g, fa, GRNP=gp, FLAGP=fb)
            call FINGREEN3D(XB(i), XA(i), YB(i), YA(i), ZB(i), ZA(i), V, WVN, NK, H, gs, fb)
            rel = maxval(abs(gp - gs))/maxval(abs(gs))
            write(msg, '(A,I0,A,I0,A,2I2,A,ES9.2)') "frequency ", k, ", pair ", i, ", flags", fa, fb, &
              ": reciprocal off by ", rel
            call check(error, all(g == g0), "direct output changed, "//trim(msg))
            if (allocated(error)) return
            call check(error, rel < 1d-10, trim(msg))
            if (allocated(error)) return
          end do
        end do
      end do
    end do
  end subroutine test_reciprocal_xyz

  !> Deep_water_switch: with DEEP_NUH = 20, FINGREEN3D at nu*h >= 20 returns INFGREEN3D exactly, including the reciprocal
  !> output (the swapped call) and both FLAG values; below 20, and with the switch off, the finite-depth series is unchanged.
  subroutine test_deep_switch(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: H = 200d0, NUHX(4) = [5d0, 19.99d0, 20d0, 45d0]
    real(8), parameter :: XA(2) = [3d0, 25d0], YA(2) = [-1d0, 40d0], ZA(2) = [-4d0, -150d0]
    real(8), parameter :: XB(2) = [1d0, -30d0], YB(2) = [2d0, 10d0], ZB(2) = [-9d0, -20d0]
    real(8) :: WVN(NK), V
    complex(8) :: g0(4), g(4), gp(4), gi(4), gs(4)
    integer :: i, k, f
    character(len=100) :: msg
    do k = 1, size(NUHX)
      call set_frequency(NUHX(k), H, V, WVN)
      do i = 1, size(XA)
        do f = 0, 1
          DEEP_NUH = 0d0
          call FINGREEN3D(XA(i), XB(i), YA(i), YB(i), ZA(i), ZB(i), V, WVN, NK, H, g0, f)
          DEEP_NUH = 20d0
          call FINGREEN3D(XA(i), XB(i), YA(i), YB(i), ZA(i), ZB(i), V, WVN, NK, H, g, f, GRNP=gp)
          DEEP_NUH = 0d0
          write(msg, '(A,F6.2,A,I0,A,I0)') "nu*h ", NUHX(k), ", pair ", i, ", flag ", f
          if (NUHX(k) >= 20d0) then
            call INFGREEN3D(XA(i), XB(i), YA(i), YB(i), ZA(i), ZB(i), V, gi, f)
            call INFGREEN3D(XB(i), XA(i), YB(i), YA(i), ZB(i), ZA(i), V, gs, f)
            call check(error, all(g == gi) .and. all(gp == gs), "switched call is not INFGREEN3D, "//trim(msg))
          else
            call check(error, all(g == g0), "finite-depth output changed below the switch, "//trim(msg))
          end if
          if (allocated(error)) return
        end do
      end do
    end do
  end subroutine test_deep_switch

  !> ERFCC against the series of ERROR it replaces (1 - erf), and against reference values for large x where 1 - erf
  !> has no relative accuracy left (erfc(5), erfc(10), erfc(26), from the continued fraction).
  subroutine test_erfc(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: x, e, d
    integer :: i
    character(len=100) :: msg
    do i = -300, 300
      x = i*0.01d0
      call ERF_SERIES(x, e)
      d = abs(ERFCC(x) - (1d0 - e))
      write(msg, '(A,F6.2,A,ES9.2)') "erfc differs from 1 - ERROR at x = ", x, " by ", d
      call check(error, d < 2d-15, trim(msg))
      if (allocated(error)) return
    end do
    call check(error, abs(ERFCC(5d0)/1.5374597944280349d-12 - 1d0) < 1d-14, "erfc(5)")
    if (allocated(error)) return
    call check(error, abs(ERFCC(10d0)/2.0884875837625447d-45 - 1d0) < 1d-14, "erfc(10)")
    if (allocated(error)) return
    call check(error, abs(ERFCC(26d0)/5.6631924088561428d-296 - 1d0) < 1d-13, "erfc(26)")
  end subroutine test_erfc

  !> EIGENE_DIRECT keeps PM of each root and the cosines and sines at ZP between calls (per thread). A call must give
  !> the same bits whatever came before: after other frequencies, depths, field points, a shorter series (large R)
  !> that filled fewer roots, and calls with GRNP that fill the sines.
  subroutine test_eigene_cache(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: W1(NK), W2(NK), V1, V2, Z(NK)
    complex(8) :: ref(3, 4), g(3), gp(3), refp(3)
    integer :: n
    ! reference values with the cache keyed on another root set (a fresh fill)
    call set_frequency(5d0, 100d0, V1, W1)
    call set_frequency(30d0, 100d0, V2, W2)
    Z = W1
    Z(NK) = Z(NK)*(1d0 + 1d-12)
    call EIGENE_DIRECT(1d0, -1d0, -2d0, Z(1), Z, NK, 100d0, g)      ! fills the cache with another key
    call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W1(1), W1, NK, 100d0, ref(:, 1))
    call EIGENE_DIRECT(1d0, -1d0, -2d0, Z(1), Z, NK, 100d0, g)
    call EIGENE_DIRECT(80d0, -10d0, -20d0, W1(1), W1, NK, 100d0, ref(:, 2))
    call EIGENE_DIRECT(1d0, -1d0, -2d0, Z(1), Z, NK, 100d0, g)
    call EIGENE_DIRECT(3.5d0, -10d0, -50d0, W1(1), W1, NK, 100d0, ref(:, 3))
    call EIGENE_DIRECT(1d0, -1d0, -2d0, Z(1), Z, NK, 100d0, g)
    call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W2(1), W2, NK, 100d0, ref(:, 4))
    call EIGENE_DIRECT(1d0, -1d0, -2d0, Z(1), Z, NK, 100d0, g)
    call EIGENE_DIRECT(3.5d0, -20d0, -10d0, W1(1), W1, NK, 100d0, refp)
    do n = 1, 2
      ! large R first: a short series, then the small R must extend the cached roots
      call EIGENE_DIRECT(80d0, -10d0, -20d0, W1(1), W1, NK, 100d0, g)
      call check(error, all(g == ref(:, 2)), "EIGENE_DIRECT cache: large R")
      if (allocated(error)) return
      call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W1(1), W1, NK, 100d0, g, GRNP=gp)
      call check(error, all(g == ref(:, 1)), "EIGENE_DIRECT cache: small R after large R")
      if (allocated(error)) return
      call check(error, maxval(abs(gp - refp))/maxval(abs(refp)) < 1d-13, "EIGENE_DIRECT cache: reciprocal")
      if (allocated(error)) return
      call EIGENE_DIRECT(3.5d0, -10d0, -50d0, W1(1), W1, NK, 100d0, g)
      call check(error, all(g == ref(:, 3)), "EIGENE_DIRECT cache: other ZP")
      if (allocated(error)) return
      call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W2(1), W2, NK, 100d0, g)
      call check(error, all(g == ref(:, 4)), "EIGENE_DIRECT cache: other frequency")
      if (allocated(error)) return
      call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W1(1), W1, NK, 50d0, g)   ! other depth, same roots: refilled
      call EIGENE_DIRECT(3.5d0, -10d0, -20d0, W1(1), W1, NK, 100d0, g)
      call check(error, all(g == ref(:, 1)), "EIGENE_DIRECT cache: after another depth")
      if (allocated(error)) return
    end do
  end subroutine test_eigene_cache

end module test_fingreen3d

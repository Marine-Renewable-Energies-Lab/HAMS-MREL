!> The total potential and its gradient at points in the fluid, by central differences of the Green-formula field potential
!> (FieldVelocity, Chen 2007 eq. 39 to 41). The rows are checked against the analytic panel gradient, the stencil against the
!> incident wave, and the whole route against the exact MacCamy-Fuchs field.
!> These tests set module globals, so the suite runs serially (see unit_tester.f90).
module test_field_velocity
  use testdrive, only : new_unittest, unittest_type, error_type, check
  use HAMS_mod, only : NTHREAD
  use WaveDyn_mod, only : BETA, H, NK, TP, V, W1, WK, WVN
  use Const_mod, only : grav => G
  use PanelMesh_mod, only : ISX, ISY
  use SecondOrderTypes, only : panel_mesh, first_order_state, cs_points, cs_fields, CS_WALL, CS_LINE
  use FirstOrderState, only : image_signs, incident_phi, incident_grad, wave_gravity
  use WaterlineField, only : field_influence_row, deep_rows_allowed, deep_rows_guarded
  use FinGreen3D_Open, only : FINGREEN3D
  use INFG3D_Open, only : INFGREEN3D
  use direct_sum_green_mod, only : direct_sum_green
  use SurfaceVelocity, only : source_panel_integrals, source_operator, build_source_operator, velocity_source
  use FieldVelocity, only : fields_green, fields_source
  use QTFFreeSurface, only : fs_point_field, fs_sample_phi, fs_inner_fields
  use second_order_fixtures, only : make_cylinder, maccamy_fuchs_state, maccamy_fuchs_phi, maccamy_fuchs_field
  use test_waterline_field, only : set_wave, load_single, load_panels
  implicit none
  private

  public :: collect_field_velocity

  real(8), parameter :: pi = 3.141592653589793d0
  ! The step of the stencil, as a fraction of the panel size, as the default cs_fd_step
  real(8), parameter :: step = 0.02d0
  ! Distances of the points off a panel, in panel sizes
  real(8), parameter :: distances(3) = [1d0, 3d0, 8d0]
  ! Differenced rows against the analytic panel gradient. Finite depth, 8 sizes off: G is smooth there, and the error falls as
  ! delta^2 (measured 6.4e-6). Finite depth, 1 and 3 sizes off: the value of FINGREEN3D jumps by about 1.5e-5 in z (measured,
  ! probe at R/h = 0.58), and the difference turns a jump into jump/delta (measured worst 7.7e-3). Inferred cause: EIGEN stops
  ! its series on an absolute rule (FinGreen3D.f90:373). Deep water: the value (GF) and the gradient (GFh) of INFGREEN3D are
  ! separate approximations, and they differ by up to 3% in the real part, the same for every step (measured worst 3.2e-2).
  ! test_source_velocity already allows 6e-3 nearer the hull.
  real(8), parameter :: row_limit = 1d-4, row_jump_limit = 2d-2, row_deep_limit = 5d-2
  real(8), parameter :: incident_grad_limit = 1d-5, incident_phi_limit = 1d-12
  real(8), parameter :: exact_phi_limit = 1d-12, exact_fd_limit = 1d-6
  real(8), parameter :: green_phi_limit = 1d-2, green_grad_limit = 2d-2
  real(8), parameter :: source_phi_limit = 2d-2, source_grad_limit = 3d-2
  ! Half mesh with its images against the whole mesh: the same sums in another order (half_mesh_y_matches_whole measured 7.35e-10)
  real(8), parameter :: source_half_limit = 1d-8
  ! The size given to the test points, a typical control-surface panel
  real(8), parameter :: point_size = 0.5d0

contains

  subroutine collect_field_velocity(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
      new_unittest("x_decide_sets_the_flag", test_x_decide), &
      new_unittest("stencil_takes_one_green_series", test_one_series), &
      new_unittest("field_green_is_smooth_in_z", test_green_smooth_in_z), &
      new_unittest("field_rows_match_analytic_gradient", test_rows_gradient), &
      new_unittest("incident_stencil", test_incident_stencil), &
      new_unittest("maccamy_fuchs_field_consistent", test_maccamy_fuchs_field), &
      new_unittest("green_field_matches_exact", test_green_field), &
      new_unittest("green_field_perturbation_only", test_green_perturbation_only), &
      new_unittest("source_field_matches_exact", test_source_field), &
      new_unittest("source_field_half_matches_full", test_source_field_half), &
      new_unittest("green_field_thread_invariant", test_green_threads), &
      new_unittest("field_row_deep_matches_inf", test_row_deep_matches_inf), &
      new_unittest("field_row_deep_within_tol", test_row_deep_within_tol), &
      new_unittest("field_row_deep_seabed", test_row_deep_seabed), &
      new_unittest("field_mode_beats_deep_above_nuh_50", test_deep_beats_limes), &
      new_unittest("field_deep_draft_guard", test_deep_draft_guard) &
      ]
  end subroutine collect_field_velocity

  ! ---------------------------------------------------------------------------------------------- rows

  !> x_decide = xp gives the row of xp. x_decide far from every panel gives the row of a mesh whose panel sizes make every
  !> panel far, which takes the one-point value everywhere; the point itself is 1 to 3 panel sizes from the hull, where every
  !> panel is near. Both comparisons are exact. x_decide also sets the series of FINGREEN3D, so the reference row passes the
  !> same far x_decide: on that mesh it changes only the series.
  subroutine test_x_decide(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: xp(3) = [6d0, 1d0, -2d0], far(3) = [400d0, 300d0, -2d0]
    type(panel_mesh) :: mesh, all_far
    complex(8), allocatable :: row_g(:, :), row_dg(:, :), same_g(:, :), same_dg(:, :), far_g(:, :), far_dg(:, :)
    complex(8), allocatable :: ref_g(:, :), ref_dg(:, :)
    real(8) :: separation

    call set_wave(10d0)
    call load_single(0, 1, mesh)
    allocate (row_g(mesh%nbase, mesh%nsys), row_dg(mesh%nbase, mesh%nsys), same_g(mesh%nbase, mesh%nsys), &
              same_dg(mesh%nbase, mesh%nsys), far_g(mesh%nbase, mesh%nsys), far_dg(mesh%nbase, mesh%nsys), &
              ref_g(mesh%nbase, mesh%nsys), ref_dg(mesh%nbase, mesh%nsys))
    call field_influence_row(mesh, xp, .false., row_g, row_dg)
    call field_influence_row(mesh, xp, .false., same_g, same_dg, xp)
    call check(error, all(same_g == row_g) .and. all(same_dg == row_dg), "x_decide = xp changes the row")
    if (allocated(error)) return
    call field_influence_row(mesh, xp, .false., far_g, far_dg, far)
    all_far = mesh
    all_far%psize = 1d-9
    call field_influence_row(all_far, xp, .false., ref_g, ref_dg, far)
    call check(error, all(far_g == ref_g) .and. all(far_dg == ref_dg), "A far x_decide does not give the one-point row")
    if (allocated(error)) return
    ! The two rows must differ, or the test would not see the decision
    separation = maxval(abs(far_g - row_g)/abs(row_g))
    print '(4x,a,es10.2)', "x_decide: largest relative change of an entry between near and far ", separation
    call check(error, separation > 1d-3, "The near and far rows are too close to tell apart")
  end subroutine test_x_decide

  !> FINGREEN3D picks its series by R/h (FINGREEN3D_R), and the series do not agree exactly at a switch. A central
  !> difference whose two points straddle a switch then takes the mismatch over 2 delta. With RR_DECIDE at the centre both
  !> points take the centre's series, and the difference matches dG/dx at the centre. Shown at h = 50, omega = 0.4 (the case
  !> of the box at m2 that failed the drift gate) at R/h = 0.03, the one switch of the field mode at this nu*h (LINTON to
  !> EIGENE_DIRECT; it was at 0.05 and 0.5 before EIGENE_DIRECT took R/h 0.03 to 0.05 and from 0.5). The calls take FIELD,
  !> as the stencil points of field_influence_row do. The check that the test sees the jump asks for the error with two
  !> series to be 10 times that with one, not above the limit.
  subroutine test_one_series(error)
    type(error_type), allocatable, intent(out) :: error

    call series_case(0.03d0, error)
  end subroutine test_one_series

  subroutine series_case(r_over_h, error)
    real(8), intent(in) :: r_over_h
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: nk_local = 200
    real(8), parameter :: depth = 50d0, om = 0.4d0, delta = 1d-3, zq = -3d0, zs = -8d0
    real(8), parameter :: series_limit = 1d-3
    real(8) :: wvn_local(nk_local), nu, r0, rel_one, rel_free
    complex(8) :: g0(4), gp(4), gm(4), one, free
    character(len=160) :: info
    external :: DISPERSION

    nu = om**2/grav
    call DISPERSION(wvn_local, nk_local, om, depth)
    r0 = r_over_h*depth
    call FINGREEN3D(r0, 0d0, 0d0, 0d0, zq, zs, nu, wvn_local, nk_local, depth, g0, 1, FIELD=.true.)
    ! The series of the centre at both points
    call FINGREEN3D(r0 + delta, 0d0, 0d0, 0d0, zq, zs, nu, wvn_local, nk_local, depth, gp, 1, RR_DECIDE=r0, FIELD=.true.)
    call FINGREEN3D(r0 - delta, 0d0, 0d0, 0d0, zq, zs, nu, wvn_local, nk_local, depth, gm, 1, RR_DECIDE=r0, FIELD=.true.)
    one = (gp(1) - gm(1))/(2d0*delta)
    rel_one = abs(one - g0(2))/abs(g0(2))
    ! Each point its own series
    call FINGREEN3D(r0 + delta, 0d0, 0d0, 0d0, zq, zs, nu, wvn_local, nk_local, depth, gp, 1, FIELD=.true.)
    call FINGREEN3D(r0 - delta, 0d0, 0d0, 0d0, zq, zs, nu, wvn_local, nk_local, depth, gm, 1, FIELD=.true.)
    free = (gp(1) - gm(1))/(2d0*delta)
    rel_free = abs(free - g0(2))/abs(g0(2))
    print '(4x,a,f5.2,a,es10.2,a,2es10.2)', "series switch at R/h = ", r_over_h, ": jump in G ", &
      abs(free - one)*2d0*delta, ", relative error of the difference with one series and with two ", rel_one, rel_free
    write (info, '(a,f5.2,a,2es10.3)') "R/h = ", r_over_h, ": relative error with one series and with two ", &
      rel_one, rel_free
    call check(error, rel_one <= series_limit, trim(info))
    if (allocated(error)) return
    ! Without the forced choice the difference must be much worse, or the test would not show the fix matters
    call check(error, rel_free > 10d0*rel_one, "No jump seen: "//trim(info))
  end subroutine series_case

  !> The epsilon algorithm (Limes) in EIGENE returns isolated outliers: at h = 50, omega = 0.4, dG/dz_q of a bottom panel of
  !> the m1 box (centroid 296, R/h = 0.061 from control-surface point 867) jumps from 6.12e-3 to 7.37e-3 over 5e-6 m in z
  !> (measured). A difference stencil that lands on one takes it over 2 delta. With FIELD the series is summed directly. GRN(4)
  !> is scanned over +-0.01 m around the point in 2001 steps: its second difference must stay below 1e-8 of |GRN(4)|, while
  !> the default route shows the spike. The default route must also stay as it was, bit for bit, at five points that cover
  !> LINTON, PIDCOCK, EIGENE (twice, one on the spike) and EIGEN (values from the code before FIELD).
  subroutine test_green_smooth_in_z(error)
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: nk_local = 200, nscan = 2000
    real(8), parameter :: depth = 50d0, om = 0.4d0, half_width = 0.01d0, smooth_limit = 1d-8
    real(8), parameter :: q(3) = [-4.5d0, 0.5d0, -5d0], p0(3) = [-1.702359704562689d0, -0.7631552924796104d0, -10d0]
    real(8) :: wvn_local(nk_local), nu, rr, z, worst_field, worst_default
    complex(8) :: g(4), gz_field(0:nscan), gz_default(0:nscan)
    integer :: k
    character(len=160) :: info
    external :: DISPERSION

    nu = om**2/grav
    call DISPERSION(wvn_local, nk_local, om, depth)
    rr = sqrt((q(1) - p0(1))**2 + (q(2) - p0(2))**2)
    do k = 0, nscan
      z = p0(3) - half_width + k*(2d0*half_width/nscan)
      call FINGREEN3D(q(1), p0(1), q(2), p0(2), q(3), z, nu, wvn_local, nk_local, depth, g, 1, RR_DECIDE=rr, FIELD=.true.)
      gz_field(k) = g(4)
      call FINGREEN3D(q(1), p0(1), q(2), p0(2), q(3), z, nu, wvn_local, nk_local, depth, g, 1, RR_DECIDE=rr)
      gz_default(k) = g(4)
    end do
    worst_field = 0d0
    worst_default = 0d0
    do k = 1, nscan - 1
      worst_field = max(worst_field, abs(gz_field(k + 1) - 2d0*gz_field(k) + gz_field(k - 1))/abs(gz_field(k)))
      worst_default = max(worst_default, abs(gz_default(k + 1) - 2d0*gz_default(k) + gz_default(k - 1))/abs(gz_default(k)))
    end do
    print '(4x,a,2es10.2)', "largest second difference of dG/dz_q over |dG/dz_q|, field and default route: ", &
      worst_field, worst_default
    write (info, '(a,es10.3)') "dG/dz_q is not smooth in z with FIELD: largest relative second difference ", worst_field
    call check(error, worst_field <= smooth_limit, trim(info))
    if (allocated(error)) return
    ! Without FIELD the spike must show, or the scan would not test the fix
    call check(error, worst_default > smooth_limit, "No spike seen on the default route")
    if (allocated(error)) return
    call check_default_route(wvn_local, nu, error)
  end subroutine test_green_smooth_in_z

  subroutine check_default_route(wvn_local, nu, error)
    real(8), intent(in) :: wvn_local(:), nu
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: depth = 50d0
    ! Panel q and field point p of each sample, and Re, Im of GRN(1:4) from the code before FIELD, built with the fpm flags.
    ! Samples 1, 4 and 5 were regenerated after the merge of main (LINTON in units of the depth, 18a3e9c, and the large-kh
    ! fix, d2e1066), which changed them by round-off only (at most 1.4e-17, 1.5e-16 relative). All five were printed again
    ! at the merge of main's single g (DISPERSION from g = 9.807 to Const_mod's 9.80665; nu and WVN follow it): samples
    ! 1, 2, 4, 5 moved by 1.3e-5 to 2.1e-5 of their largest value, sample 3, on the Limes spike, by 1.4e-2.
    ! The values come from ifort on Windows. Another compiler rounds differently (ifx on Linux moved sample 1 by 1.4e-17,
    ! one ulp), so each sample is compared to 1e-12 of its largest value, which still catches any change of the route.
    ! Sample 3 sits on a Limes spike, which amplifies a 1-ulp change of the input, so it gets 1e-8.
    real(8), parameter :: q(3, 5) = reshape([0.5d0, 0d0, -3d0, 1.5d0, 0d0, -3d0, -4.5d0, 0.5d0, -5d0, 15d0, 0d0, -3d0, &
      40d0, 0d0, -3d0], [3, 5])
    real(8), parameter :: p(3, 5) = reshape([0d0, 0d0, -8d0, 0d0, 0d0, -8d0, &
      -1.702359704562689d0, -0.7631552924796104d0, -10.00422d0, 0d0, 0d0, -8d0, 0d0, 0d0, -8d0], [3, 5])
    real(8), parameter :: before(8, 5) = reshape([ &
      9.25264366394718263d-002, 9.29538344952605539d-002, -4.56360399173397788d-004, -1.01644045555832653d-005, &
      0.00000000000000000d+000, 0.00000000000000000d+000, 1.12008816639683709d-002, 1.46645683568046720d-003, &
      9.16218612532993526d-002, 9.29335067982263174d-002, -1.33920586229733921d-003, -3.04898794176775877d-005, &
      0.00000000000000000d+000, 0.00000000000000000d+000, 1.09741257878621240d-002, 1.46613614218319126d-003, &
      5.69468088384112586d-002, 8.74271580519864755d-002, 1.03442937857891183d-003, 5.35181081478406024d-005, &
      -4.67052517930686972d-004, -2.41638217967810318d-005, 6.12226915489909318d-003, 1.34525322817440540d-003, &
      4.30188572943009731d-002, 9.06833820012506592d-002, -3.54501271587411362d-003, -3.01200453947132816d-004, &
      0.00000000000000000d+000, 0.00000000000000000d+000, 3.26223975689597222d-003, 1.43063775841476980d-003, &
      -1.51613020232162360d-002, 7.73907671433062688d-002, -1.55338333519347907d-003, -7.44073828590884750d-004, &
      0.00000000000000000d+000, 0.00000000000000000d+000, 2.90752925694489619d-004, 1.22093101497220444d-003 &
      ], [8, 5])
    complex(8) :: g(4)
    real(8) :: now(8), tol
    integer :: k, m
    character(len=200) :: info

    do k = 1, 5
      call FINGREEN3D(q(1, k), p(1, k), q(2, k), p(2, k), q(3, k), p(3, k), nu, wvn_local, size(wvn_local), depth, g, 1)
      now = [(real(g(m), 8), aimag(g(m)), m = 1, 4)]
      write (info, '(a,i0,a,8es9.1)') "default route changed at sample ", k, ": ", now - before(:, k)
      tol = merge(1d-8, 1d-12, k == 3)*maxval(abs(before(:, k)))
      if (.not. all(abs(now - before(:, k)) <= tol)) print '(4x,a,i0,a,4(/,4x,2es25.17e3))', "sample ", k, " now:", now
      call check(error, all(abs(now - before(:, k)) <= tol), trim(info))
      if (allocated(error)) return
    end do
  end subroutine check_default_route

  !> The central difference of row_g, with the near-or-far flag decided at the centre, against grad_int of
  !> source_panel_integrals for the same panel, image and flag. The gradient of G(M x, q) in x is M grad_p G.
  subroutine test_rows_gradient(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: worst_smooth, worst_jump, worst_deep
    character(len=160) :: info_smooth, info_jump, info_deep

    ! All three run before the checks, so that a failure reports each
    call rows_against_gradient(10d0, 0, 1, [3], worst_smooth, info_smooth, error)
    if (allocated(error)) return
    call rows_against_gradient(10d0, 0, 1, [1, 2], worst_jump, info_jump, error)
    if (allocated(error)) return
    call rows_against_gradient(-1d0, 1, 0, [1, 2, 3], worst_deep, info_deep, error)
    if (allocated(error)) return
    call check(error, worst_smooth <= row_limit, "8 sizes off, "//trim(info_smooth))
    if (allocated(error)) return
    call check(error, worst_jump <= row_jump_limit, "1 and 3 sizes off, "//trim(info_jump))
    if (allocated(error)) return
    call check(error, worst_deep <= row_deep_limit, "deep, "//trim(info_deep))
  end subroutine test_rows_gradient

  subroutine rows_against_gradient(depth, isx_in, isy_in, ids, worst, info, error)
    real(8), intent(in) :: depth
    integer, intent(in) :: isx_in, isy_in
    integer, intent(in) :: ids(:)   ! the entries of distances to use
    real(8), intent(out) :: worst
    character(len=*), intent(out) :: info
    type(error_type), allocatable, intent(out) :: error
    type(panel_mesh) :: mesh
    complex(8), allocatable :: row_plus(:, :), row_minus(:, :), unused(:, :), difference(:, :, :)
    complex(8) :: g_int, grad_int(3)
    real(8) :: x0(3), xs(3), xf(3), delta, relative
    integer :: jp, id, k, c, is, jel, flag, npoint

    call set_wave(depth)
    call load_single(isx_in, isy_in, mesh)
    allocate (row_plus(mesh%nbase, mesh%nsys), row_minus(mesh%nbase, mesh%nsys), unused(mesh%nbase, mesh%nsys))
    allocate (difference(mesh%nbase, mesh%nsys, 3))
    worst = 0d0
    npoint = 0
    info = "no entry"
    do jp = 1, mesh%nbase
      do k = 1, size(ids)
        id = ids(k)
        ! Off the panel into the fluid: the normals point into the body
        x0 = mesh%xc(:, jp) - distances(id)*mesh%psize(jp)*mesh%nrm(:, jp)
        delta = step*mesh%psize(jp)
        if (depth > 0d0 .and. x0(3) - delta < -depth) cycle   ! below the seabed
        npoint = npoint + 1
        do c = 1, 3
          xs = x0
          xs(c) = x0(c) + delta
          call field_influence_row(mesh, xs, .false., row_plus, unused, x0, field_mode=.true.)
          xs(c) = x0(c) - delta
          call field_influence_row(mesh, xs, .false., row_minus, unused, x0, field_mode=.true.)
          difference(:, :, c) = (row_plus - row_minus)/(2d0*delta)
        end do
        do is = 1, mesh%nsys
          xf = image_signs(is, ISX, ISY)*x0
          do jel = 1, mesh%nbase
            flag = merge(1, 0, norm2(xf - mesh%xc(:, jel)) <= 50d0*mesh%psize(jel))
            call source_panel_integrals(mesh, xf, jel, flag, .false., g_int, grad_int)
            grad_int = image_signs(is, ISX, ISY)*grad_int
            relative = maxval(abs(difference(jel, is, :) - grad_int))/sqrt(sum(abs(grad_int)**2))
            if (relative > worst) then
              worst = relative
              write (info, '(a,es9.2,a,i0,a,f4.1,a,i0,a,i0,a,i0,a,es10.3)') "depth ", depth, ": off panel ", jp, " at ", &
                distances(id), " sizes, image ", is, " panel ", jel, " flag ", flag, ": worst relative difference ", relative
            end if
          end do
        end do
      end do
    end do
    print '(4x,a)', trim(info)
    call check(error, npoint >= mesh%nbase*size(ids)/2, "Too few points in the fluid")
  end subroutine rows_against_gradient



  ! ---------------------------------------------------------------------------------------------- incident

  !> With no perturbation the stencil returns the incident wave. The states carry nu = V, as build_state does, which differs
  !> from k tanh kh of the incident wave by 3.6e-5 in finite depth: dphi/dz at z = 0 takes the incident part exactly.
  subroutine test_incident_stencil(error)
    type(error_type), allocatable, intent(out) :: error

    call incident_case(10d0, error)
    if (allocated(error)) return
    call incident_case(-1d0, error)
  end subroutine test_incident_stencil

  subroutine incident_case(depth, error)
    real(8), intent(in) :: depth
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: headings(2) = [0.6d0, 2.d0]
    type(panel_mesh) :: mesh
    type(cs_points) :: pts
    type(first_order_state) :: states(2)
    type(cs_fields) :: fields(2)
    complex(8) :: phi_ref, grad_ref(3)
    real(8) :: g_w, worst_phi, worst_grad, rel
    integer :: i, ist
    character(len=120) :: info

    call set_wave(depth)
    call load_single(0, 0, mesh)
    call ring_points(8, 12, [9d0, 6.5d0, 11d0, 15d0], [0d0, -0.6d0, -2.5d0, -7d0], pts)
    g_w = wave_gravity(W1, WK, H)
    do ist = 1, 2
      call zero_state(mesh, headings(ist), states(ist))
    end do
    call fields_green(mesh, pts, states, step, .false., fields)
    worst_phi = 0d0
    worst_grad = 0d0
    do ist = 1, 2
      do i = 1, pts%n
        phi_ref = incident_phi(pts%x(:, i), W1, WK, H, 1d0, headings(ist), g_w)
        call incident_grad(pts%x(:, i), W1, WK, H, 1d0, headings(ist), g_w, grad_ref)
        rel = sqrt(sum(abs(fields(ist)%grad(:, i) - grad_ref)**2))/sqrt(sum(abs(grad_ref)**2))
        worst_grad = max(worst_grad, rel)
        write (info, '(a,es9.2,a,i0,a,i0,a,es10.3)') "depth ", depth, " heading ", ist, " point ", i, " gradient ", rel
        call check(error, rel <= incident_grad_limit, trim(info))
        if (allocated(error)) return
        if (pts%kind(i) == CS_WALL .and. pts%x(3, i) < -step*pts%psize(i)) then
          ! phi is not computed at a wall point below the surface
          call check(error, fields(ist)%phi(i) == (0d0, 0d0), "Wall point below the surface: phi should stay zero")
        else
          rel = abs(fields(ist)%phi(i) - phi_ref)/abs(phi_ref)
          worst_phi = max(worst_phi, rel)
          write (info, '(a,es9.2,a,i0,a,i0,a,es10.3)') "depth ", depth, " heading ", ist, " point ", i, " phi ", rel
          call check(error, rel <= incident_phi_limit, trim(info))
        end if
        if (allocated(error)) return
      end do
    end do
    print '(4x,a,es9.2,a,2es10.2)', "incident at depth ", depth, ": worst relative phi and gradient ", worst_phi, worst_grad
  end subroutine incident_case

  !> A state of the mesh with no perturbation, in the wave of set_wave at the given heading.
  subroutine zero_state(mesh, heading, s)
    type(panel_mesh), intent(in) :: mesh
    real(8), intent(in) :: heading
    type(first_order_state), intent(out) :: s

    s%omega = W1
    s%k = WK
    s%h = H
    s%amp = 1d0
    s%beta = heading
    s%g = 9.81d0
    s%rho = 1000d0
    s%nu = V
    allocate (s%phi_p(mesh%n), s%dphi_p_dn(mesh%n))
    s%phi_p = (0d0, 0d0)
    s%dphi_p_dn = (0d0, 0d0)
  end subroutine zero_state

  !> Points on circles about the z axis: for each level z(l), nper points at radius r(l). Points at z = 0 are CS_LINE, the
  !> others CS_WALL. All have the size point_size.
  subroutine ring_points(nsurface, nbelow, r, z, pts)
    integer, intent(in) :: nsurface, nbelow
    real(8), intent(in) :: r(:), z(:)
    type(cs_points), intent(out) :: pts
    integer :: l, j, i, nper

    pts%n = nsurface + nbelow
    allocate (pts%x(3, pts%n), pts%nrm(3, pts%n), pts%w(pts%n), pts%psize(pts%n), pts%kind(pts%n), pts%body(pts%n))
    pts%w = 1d0
    pts%psize = point_size
    pts%body = 1
    i = 0
    do l = 1, size(z)
      if (l == 1) then
        nper = nsurface
      else
        nper = nbelow/(size(z) - 1)
        if (l == size(z)) nper = nbelow - (size(z) - 2)*(nbelow/(size(z) - 1))
      end if
      do j = 1, nper
        i = i + 1
        pts%x(:, i) = [r(l)*cos(2d0*pi*(j - 0.3d0)/nper), r(l)*sin(2d0*pi*(j - 0.3d0)/nper), z(l)]
        pts%nrm(:, i) = [-cos(2d0*pi*(j - 0.3d0)/nper), -sin(2d0*pi*(j - 0.3d0)/nper), 0d0]
        pts%kind(i) = merge(CS_LINE, CS_WALL, z(l) == 0d0)
      end do
    end do
  end subroutine ring_points

  ! ---------------------------------------------------------------------------------------------- exact field

  !> maccamy_fuchs_field reduces to maccamy_fuchs_phi on r = a, its radial velocity vanishes there (the body condition), and
  !> its gradient matches a central difference of its potential.
  subroutine test_maccamy_fuchs_field(error)
    type(error_type), allocatable, intent(out) :: error

    call exact_case(10d0, error)
    if (allocated(error)) return
    call exact_case(-1d0, error)
  end subroutine test_maccamy_fuchs_field

  subroutine exact_case(depth, error)
    real(8), intent(in) :: depth
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: a = 5d0, om = 1.1d0, g_local = 9.81d0, beta_local = 0.6d0
    real(8), parameter :: radii(4) = [5d0, 6d0, 7.5d0, 12d0], zs(3) = [0d0, -1.5d0, -6d0]
    complex(8) :: phi, grad(3), phi_plus, phi_minus, unused(3), fd
    real(8) :: k, x(3), xs(3), th, worst_on, worst_radial, worst_fd, hstep
    integer :: ir, iz, it, c
    character(len=120) :: info

    k = wave_number(om, depth, g_local)
    hstep = 1d-5*a
    worst_on = 0d0
    worst_radial = 0d0
    worst_fd = 0d0
    do ir = 1, size(radii)
      do iz = 1, size(zs)
        do it = 1, 7
          th = 2d0*pi*(it - 0.6d0)/7d0
          x = [radii(ir)*cos(th), radii(ir)*sin(th), zs(iz)]
          call maccamy_fuchs_field(x, a, depth, k, om, 1d0, beta_local, g_local, phi, grad)
          if (ir == 1) then
            worst_on = max(worst_on, abs(phi - maccamy_fuchs_phi(x, a, depth, k, om, 1d0, beta_local, g_local))/abs(phi))
            worst_radial = max(worst_radial, abs(grad(1)*cos(th) + grad(2)*sin(th))/sqrt(sum(abs(grad)**2)))
          end if
          do c = 1, 3
            xs = x
            xs(c) = x(c) + hstep
            call maccamy_fuchs_field(xs, a, depth, k, om, 1d0, beta_local, g_local, phi_plus, unused)
            xs(c) = x(c) - hstep
            call maccamy_fuchs_field(xs, a, depth, k, om, 1d0, beta_local, g_local, phi_minus, unused)
            fd = (phi_plus - phi_minus)/(2d0*hstep)
            worst_fd = max(worst_fd, abs(fd - grad(c))/sqrt(sum(abs(grad)**2)))
          end do
        end do
      end do
    end do
    print '(4x,a,es9.2,a,3es10.2)', "exact field at depth ", depth, ": on r = a, radial velocity, difference ", &
      worst_on, worst_radial, worst_fd
    write (info, '(a,es9.2,a,es10.3)') "depth ", depth, ": against maccamy_fuchs_phi on r = a ", worst_on
    call check(error, worst_on <= exact_phi_limit, trim(info))
    if (allocated(error)) return
    write (info, '(a,es9.2,a,es10.3)') "depth ", depth, ": radial velocity on r = a ", worst_radial
    call check(error, worst_radial <= exact_fd_limit, trim(info))
    if (allocated(error)) return
    write (info, '(a,es9.2,a,es10.3)') "depth ", depth, ": gradient against a central difference ", worst_fd
    call check(error, worst_fd <= exact_fd_limit, trim(info))
  end subroutine exact_case

  !> The root of omega^2 = g k tanh kh by Newton's method, or omega^2/g in deep water (h < 0).
  real(8) function wave_number(om, depth, g_local)
    real(8), intent(in) :: om, depth, g_local
    integer :: it

    wave_number = om**2/g_local
    if (depth < 0d0) return
    do it = 1, 100
      wave_number = wave_number - (wave_number*tanh(wave_number*depth) - om**2/g_local) &
                    /(tanh(wave_number*depth) + wave_number*depth/cosh(wave_number*depth)**2)
    end do
  end function wave_number

  ! ---------------------------------------------------------------------------------------------- against the exact field

  !> The field of the exact hull potentials of maccamy_fuchs_state, on the 64 x 16 bottom-mounted mesh of drift_field_* and
  !> velocity_against_exact (a = 5, h = 10), at 40 points on r = 7.5, 10 of them at z = 0.
  !> Measured: 6.99e-4 for phi and 1.43e-3 for the gradient; limits 1e-2 and 2e-2, fixed before the measurement.
  subroutine test_green_field(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: radius = 5d0, depth = 10d0
    type(panel_mesh) :: full, mesh
    type(first_order_state) :: states(1)
    type(cs_points) :: pts
    type(cs_fields) :: fields(1)
    complex(8) :: phi_ref, grad_ref(3)
    real(8) :: g_w, max_phi, max_grad, err_phi, err_grad
    integer :: i
    character(len=120) :: info

    call set_wave(depth)
    call make_cylinder(radius, depth, 64, 16, 1, full, .false.)
    call load_panels(full, 0, 0, mesh)
    g_w = wave_gravity(W1, WK, depth)
    call maccamy_fuchs_state(mesh, radius, depth, WK, W1, 1d0, BETA, g_w, 1000d0, states(1))
    call ring_points(10, 30, [7.5d0, 7.5d0, 7.5d0, 7.5d0], [0d0, -1d0, -4d0, -8d0], pts)
    call fields_green(mesh, pts, states, step, .false., fields)
    max_phi = 0d0
    max_grad = 0d0
    err_phi = 0d0
    err_grad = 0d0
    do i = 1, pts%n
      call maccamy_fuchs_field(pts%x(:, i), radius, depth, WK, W1, 1d0, BETA, g_w, phi_ref, grad_ref)
      max_grad = max(max_grad, sqrt(sum(abs(grad_ref)**2)))
      err_grad = max(err_grad, sqrt(sum(abs(fields(1)%grad(:, i) - grad_ref)**2)))
      if (pts%kind(i) /= CS_WALL) then
        max_phi = max(max_phi, abs(phi_ref))
        err_phi = max(err_phi, abs(fields(1)%phi(i) - phi_ref))
      end if
    end do
    err_phi = err_phi/max_phi
    err_grad = err_grad/max_grad
    print '(4x,a,2es10.2)', "Green field against MacCamy-Fuchs: phi and gradient errors, relative to the largest ", &
      err_phi, err_grad
    write (info, '(a,es10.3)') "phi against MacCamy-Fuchs, relative to max |phi| ", err_phi
    call check(error, err_phi <= green_phi_limit, trim(info))
    if (allocated(error)) return
    write (info, '(a,es10.3)') "gradient against MacCamy-Fuchs, relative to max |gradient| ", err_grad
    call check(error, err_grad <= green_grad_limit, trim(info))
  end subroutine test_green_field

  !> The route of grad psi_k on C and F (qtf_b2 = control, SecondOrderDriver keep_cs_psi): a state with no incident wave
  !> (amp = 0) whose perturbation potential and normal derivative are given on the hull. fields_green must then return the
  !> gradient of the boundary integral of that perturbation alone. Here the perturbation is the MacCamy-Fuchs scattered
  !> wave, so the reference is the exact total field minus the incident wave; same points and limit as test_green_field.
  subroutine test_green_perturbation_only(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: radius = 5d0, depth = 10d0
    type(panel_mesh) :: full, mesh
    type(first_order_state) :: states(1)
    type(cs_points) :: pts
    type(cs_fields) :: fields(1)
    complex(8) :: phi_ref, grad_ref(3), grad_inc(3)
    real(8) :: g_w, max_grad, err_grad
    integer :: i
    character(len=120) :: info

    call set_wave(depth)
    call make_cylinder(radius, depth, 64, 16, 1, full, .false.)
    call load_panels(full, 0, 0, mesh)
    g_w = wave_gravity(W1, WK, depth)
    call maccamy_fuchs_state(mesh, radius, depth, WK, W1, 1d0, BETA, g_w, 1000d0, states(1))
    states(1)%amp = 0d0
    call ring_points(10, 30, [7.5d0, 7.5d0, 7.5d0, 7.5d0], [0d0, -1d0, -4d0, -8d0], pts)
    call fields_green(mesh, pts, states, step, .false., fields)
    max_grad = 0d0
    err_grad = 0d0
    do i = 1, pts%n
      call maccamy_fuchs_field(pts%x(:, i), radius, depth, WK, W1, 1d0, BETA, g_w, phi_ref, grad_ref)
      call incident_grad(pts%x(:, i), W1, WK, depth, 1d0, BETA, g_w, grad_inc)
      max_grad = max(max_grad, sqrt(sum(abs(grad_ref - grad_inc)**2)))
      err_grad = max(err_grad, sqrt(sum(abs(fields(1)%grad(:, i) - (grad_ref - grad_inc))**2)))
    end do
    err_grad = err_grad/max_grad
    print '(4x,a,es10.2)', "Green field of the scattered wave alone (amp = 0): gradient error, relative to the largest ", &
      err_grad
    write (info, '(a,es10.3)') "scattered gradient against MacCamy-Fuchs, relative to max |gradient| ", err_grad
    call check(error, err_grad <= green_grad_limit, trim(info))
  end subroutine test_green_perturbation_only

  !> As test_green_field, by the source route: sigma from the solve of the exact normal derivative, then fields_source.
  !> Measured: 6.41e-3 for phi and 8.28e-3 for the gradient; limits 2e-2 and 3e-2, fixed before the measurement.
  subroutine test_source_field(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: radius = 5d0, depth = 10d0
    type(panel_mesh) :: full, mesh
    type(first_order_state) :: states(1)
    type(source_operator) :: op
    type(cs_points) :: pts
    type(cs_fields) :: fields(1)
    complex(8), allocatable :: sigmas(:, :)
    complex(8) :: phi_ref, grad_ref(3)
    real(8) :: g_w, max_phi, max_grad, err_phi, err_grad
    integer :: i
    character(len=120) :: info

    call set_wave(depth)
    call make_cylinder(radius, depth, 64, 16, 1, full, .false.)
    call load_panels(full, 0, 0, mesh)
    g_w = wave_gravity(W1, WK, depth)
    call maccamy_fuchs_state(mesh, radius, depth, WK, W1, 1d0, BETA, g_w, 1000d0, states(1))
    allocate (sigmas(mesh%n, 1))
    call build_source_operator(mesh, .false., .false., op)
    call velocity_source(mesh, op, states(1), sigma_full=sigmas(:, 1))
    call ring_points(10, 30, [7.5d0, 7.5d0, 7.5d0, 7.5d0], [0d0, -1d0, -4d0, -8d0], pts)
    call fields_source(mesh, pts, states, sigmas, .false., fields)
    max_phi = 0d0
    max_grad = 0d0
    err_phi = 0d0
    err_grad = 0d0
    do i = 1, pts%n
      call maccamy_fuchs_field(pts%x(:, i), radius, depth, WK, W1, 1d0, BETA, g_w, phi_ref, grad_ref)
      max_grad = max(max_grad, sqrt(sum(abs(grad_ref)**2)))
      err_grad = max(err_grad, sqrt(sum(abs(fields(1)%grad(:, i) - grad_ref)**2)))
      ! phi is computed at every point by this route, wall points too
      max_phi = max(max_phi, abs(phi_ref))
      err_phi = max(err_phi, abs(fields(1)%phi(i) - phi_ref))
    end do
    err_phi = err_phi/max_phi
    err_grad = err_grad/max_grad
    print '(4x,a,2es10.2)', "Source field against MacCamy-Fuchs: phi and gradient errors, relative to the largest ", &
      err_phi, err_grad
    write (info, '(a,es10.3)') "phi against MacCamy-Fuchs, relative to max |phi| ", err_phi
    call check(error, err_phi <= source_phi_limit, trim(info))
    if (allocated(error)) return
    write (info, '(a,es10.3)') "gradient against MacCamy-Fuchs, relative to max |gradient| ", err_grad
    call check(error, err_grad <= source_grad_limit, trim(info))
  end subroutine test_source_field

  !> The symmetry-image path of fields_source: a hull with a plane of symmetry (nsys = 2, the images of sigma_full and the mirrored
  !> field point) against the same hull whole (nsys = 1), same state and points, 20 points around the hull with y < 0 and x < 0
  !> among them, 8 at z = 0. Both planes: ISY = 1 at depth 10 and ISX = 1 in deep water.
  subroutine test_source_field_half(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: rel_phi, rel_grad

    call half_against_whole(10d0, 0, 1, rel_phi, rel_grad, error)
    if (allocated(error)) return
    print '(4x,a,2es10.2)', "Source field, ISY = 1 half against whole: phi and gradient ", rel_phi, rel_grad
    call check(error, max(rel_phi, rel_grad) <= source_half_limit, "ISY = 1 half mesh against whole mesh")
    if (allocated(error)) return
    call half_against_whole(-1d0, 1, 0, rel_phi, rel_grad, error)
    if (allocated(error)) return
    print '(4x,a,2es10.2)', "Source field, ISX = 1 half against whole: phi and gradient ", rel_phi, rel_grad
    call check(error, max(rel_phi, rel_grad) <= source_half_limit, "ISX = 1 half mesh against whole mesh")
  end subroutine test_source_field_half

  subroutine half_against_whole(depth, isx_in, isy_in, rel_phi, rel_grad, error)
    real(8), intent(in) :: depth
    integer, intent(in) :: isx_in, isy_in
    real(8), intent(out) :: rel_phi, rel_grad
    type(error_type), allocatable, intent(out) :: error
    type(panel_mesh) :: mesh
    type(first_order_state) :: states(1)
    type(source_operator) :: op
    type(cs_points) :: pts
    type(cs_fields) :: fields_w(1), fields_h(1)
    complex(8), allocatable :: sigmas(:, :)
    real(8) :: g_w
    integer :: pass, i

    call ring_points(8, 12, [9d0, 6.5d0, 11d0, 15d0], [0d0, -0.6d0, -2.5d0, -7d0], pts)
    rel_phi = 0d0
    rel_grad = 0d0
    do pass = 1, 2
      call set_wave(depth)
      if (pass == 1) then
        call load_single(0, 0, mesh)
      else
        call load_single(isx_in, isy_in, mesh)
      end if
      g_w = wave_gravity(W1, WK, H)
      call zero_state(mesh, 0.6d0, states(1))
      allocate (states(1)%grad_p(3, mesh%n), states(1)%grad_i(3, mesh%n))
      do i = 1, mesh%n
        call incident_grad(mesh%xc(:, i), W1, WK, H, 1d0, 0.6d0, g_w, states(1)%grad_i(:, i))
        states(1)%dphi_p_dn(i) = -sum(states(1)%grad_i(:, i)*mesh%nrm(:, i))
      end do
      allocate (sigmas(mesh%n, 1))
      call build_source_operator(mesh, .false., .false., op)
      call velocity_source(mesh, op, states(1), sigma_full=sigmas(:, 1))
      if (pass == 1) then
        call check(error, mesh%nsys == 1, "The whole mesh should have no symmetry")
        call fields_source(mesh, pts, states, sigmas, .false., fields_w)
      else
        call check(error, mesh%nsys == 2, "The half mesh should have one plane")
        call fields_source(mesh, pts, states, sigmas, .false., fields_h)
      end if
      if (allocated(error)) return
      deallocate (sigmas, op%lu, op%ipiv, op%gradient)
    end do
    rel_phi = maxval(abs(fields_h(1)%phi - fields_w(1)%phi))/maxval(abs(fields_w(1)%phi))
    rel_grad = maxval(abs(fields_h(1)%grad - fields_w(1)%grad))/maxval(abs(fields_w(1)%grad))
  end subroutine half_against_whole

  !> fields_green on 1 and on 4 threads: the points are independent and no sum crosses them, so phi and grad phi must agree bit
  !> for bit. A state with a nonzero perturbation (smooth pattern in phi_p and dphi_p_dn), deep and finite depth (both Green
  !> function routines), a whole hull (nsys = 1) and half hulls (nsys = 2, ISY = 1 and ISX = 1).
  subroutine test_green_threads(error)
    type(error_type), allocatable, intent(out) :: error
    integer :: nthread_saved

    nthread_saved = NTHREAD
    call threads_case(10d0, 0, 0, error)
    if (.not. allocated(error)) call threads_case(-1d0, 0, 0, error)
    if (.not. allocated(error)) call threads_case(10d0, 0, 1, error)
    if (.not. allocated(error)) call threads_case(-1d0, 1, 0, error)
    NTHREAD = nthread_saved
  end subroutine test_green_threads

  subroutine threads_case(depth, isx_in, isy_in, error)
    real(8), intent(in) :: depth
    integer, intent(in) :: isx_in, isy_in
    type(error_type), allocatable, intent(out) :: error
    type(panel_mesh) :: mesh
    type(cs_points) :: pts
    type(first_order_state) :: states(2)
    type(cs_fields) :: f1(2), f4(2)
    real(8), parameter :: headings(2) = [0.6d0, 2d0]
    integer :: i, ist
    character(len=120) :: info

    call set_wave(depth)
    call load_single(isx_in, isy_in, mesh)
    call ring_points(8, 12, [9d0, 6.5d0, 11d0, 15d0], [0d0, -0.6d0, -2.5d0, -7d0], pts)
    do ist = 1, 2
      call zero_state(mesh, headings(ist), states(ist))
      do i = 1, mesh%n
        states(ist)%phi_p(i) = cmplx(cos(0.7d0*i + ist), sin(0.3d0*i), 8)
        states(ist)%dphi_p_dn(i) = cmplx(sin(0.5d0*i), cos(0.2d0*i - ist), 8)
      end do
    end do
    NTHREAD = 1
    call fields_green(mesh, pts, states, step, .false., f1)
    NTHREAD = 4
    call fields_green(mesh, pts, states, step, .false., f4)
    write (info, '(a,es9.2,a,2i2)') "depth ", depth, " ISX, ISY ", isx_in, isy_in
    do ist = 1, 2
      call check(error, all(f1(ist)%phi == f4(ist)%phi) .and. all(f1(ist)%grad == f4(ist)%grad), &
                 "fields_green differs between 1 and 4 threads, "//trim(info))
      if (allocated(error)) return
      call check(error, any(abs(f1(ist)%grad) > 0d0), "The fields should not be zero")
      if (allocated(error)) return
    end do
  end subroutine threads_case

  ! ---------------------------------------------------------------------------------------------- deep-water rows

  !> Sets the wave of k0 h = k0h at depth: omega from k0 tanh(k0 h) = omega^2/g with the g of DISPERSION (Const_mod's G),
  !> then V, WVN and WK as the solver sets them (set_wave).
  subroutine set_k0h(k0h, depth)
    real(8), intent(in) :: k0h, depth
    external :: DISPERSION

    call set_wave(depth)
    W1 = sqrt(grav*k0h/depth*tanh(k0h))
    TP = 2d0*pi/W1
    V = W1**2/grav
    call DISPERSION(WVN, NK, W1, H)
    WK = WVN(1)
  end subroutine set_k0h

  !> deep = .true. at finite depth gives the row of the deep-water Green function: entry by entry the row of the same mesh
  !> and point with H < 0 (the same V), for the stock route and the centroid route. The same holds for the routines that
  !> pass deep on: fields_green, fs_sample_phi and fs_inner_fields (phi, grad phi and phi_zz).
  subroutine test_row_deep_matches_inf(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: depth = 200d0
    type(panel_mesh) :: mesh
    type(cs_points) :: pts
    type(first_order_state) :: states(1)
    type(cs_fields) :: fd(1), fi(1)
    type(fs_point_field), allocatable :: sd(:, :), si(:, :)
    complex(8), allocatable :: dg(:, :), ddg(:, :), ig(:, :), idg(:, :), pd(:, :), pi_(:, :)
    integer :: i, inear
    logical :: near

    call set_k0h(20d0, depth)
    call load_single(0, 1, mesh)
    call ring_points(6, 6, [5.6d0, 9d0, 15d0], [0d0, -0.3d0, -2d0], pts)
    call zero_state(mesh, 0.6d0, states(1))
    do i = 1, mesh%n
      states(1)%phi_p(i) = cmplx(cos(0.7d0*i), sin(0.3d0*i), 8)
      states(1)%dphi_p_dn(i) = cmplx(sin(0.5d0*i), cos(0.2d0*i), 8)
    end do
    allocate (dg(mesh%nbase, mesh%nsys), ddg(mesh%nbase, mesh%nsys), ig(mesh%nbase, mesh%nsys), idg(mesh%nbase, mesh%nsys))
    allocate (pd(pts%n, 1), pi_(pts%n, 1), sd(pts%n, 1), si(pts%n, 1))
    do inear = 1, 2
      near = inear == 1
      do i = 1, pts%n
        H = depth
        call field_influence_row(mesh, pts%x(:, i), .false., dg, ddg, pts%x(:, i), field_mode=.true., near_panel=near, &
                                 deep=.true.)
        H = -1d0
        call field_influence_row(mesh, pts%x(:, i), .false., ig, idg, pts%x(:, i), field_mode=.true., near_panel=near)
        call check(error, all(dg == ig) .and. all(ddg == idg), "deep = .true. is not the row of H < 0")
        if (allocated(error)) then
          H = depth
          return
        end if
      end do
    end do
    ! The states keep their own depth (the incident wave), only the Green function changes with the module H
    H = depth
    call fields_green(mesh, pts, states, step, .false., fd, deep=.true.)
    call fs_sample_phi(mesh, pts, states, .false., pd, deep=.true.)
    call fs_inner_fields(mesh, pts, states, 0.04d0, .false., sd, deep=.true.)
    H = -1d0
    call fields_green(mesh, pts, states, step, .false., fi)
    call fs_sample_phi(mesh, pts, states, .false., pi_)
    call fs_inner_fields(mesh, pts, states, 0.04d0, .false., si)
    H = depth
    call check(error, all(fd(1)%phi == fi(1)%phi) .and. all(fd(1)%grad == fi(1)%grad), &
               "fields_green with deep is not that of H < 0")
    if (allocated(error)) return
    call check(error, all(pd == pi_), "fs_sample_phi with deep is not that of H < 0")
    if (allocated(error)) return
    do i = 1, pts%n
      call check(error, sd(i, 1)%phi == si(i, 1)%phi .and. all(sd(i, 1)%grad == si(i, 1)%grad) .and. &
                 sd(i, 1)%phizz == si(i, 1)%phizz, "fs_inner_fields with deep is not that of H < 0")
      if (allocated(error)) return
    end do
  end subroutine test_row_deep_matches_inf

  !> The deep-water row against the finite-depth row (field mode, as the field passes) at k0 h = 10, 20 and 40, h = 200 m,
  !> points at z = 0 from 0.6 m off the hull to 40 m, stock and centroid routes: max |deep - finite| / max |finite| over
  !> each row, G and dG/dn. The near-panel Rankine and image integrals are the same in both rows, so an entry of the
  !> difference is the panel area times the difference of the wave parts of the two Green functions.
  !> Checks:
  !> (a) at k0 h = 10 and 20, max |deep - finite| / row max <= 1.3e-3, the tolerance of item 1 of the field-pass
  !>     speed-ups (gbench measured 1.25e-3 at k0 h = 10 on the OC4 rows). Measured here 5.7e-4 and 8.8e-4.
  !> (b) at k0 h = 40, the same gap below 4.5e-3, 1.3 x the 3.416e-3 measured. The gap is the error of the finite-depth
  !>     field mode, not of the deep-water row: at the worst entry (point 3 m off the hull, waterline panel, R/h = 0.016,
  !>     nu h = 40) FINGREEN3D in field mode misses the direct eigenfunction sum (direct_sum_green) by 3.3e-3 in G (1/m),
  !>     INFGREEN3D by 8e-5.
  !> (c) at every entry with |deep - finite| > 1.3e-3 of the row max, the deep-water entry within 1.3e-3 of the row max of
  !>     the entry of the direct sum, and closer to it than the finite-depth entry.
  subroutine test_row_deep_within_tol(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: depth = 200d0, k0h(3) = [10d0, 20d0, 40d0], deep_row_limit = 1.3d-3
    ! (b): 1.3 x 3.416e-3 measured at k0 h = 40, rounded up to two digits
    real(8), parameter :: gap_limit(3) = [deep_row_limit, deep_row_limit, 4.5d-3]
    type(panel_mesh) :: mesh
    type(cs_points) :: pts
    complex(8), allocatable :: fg(:, :), fdg(:, :), dg(:, :), ddg(:, :)
    complex(8) :: wf(3), wi(3), wd(3), d_fin, d_inf
    real(8) :: worst, worst_direct, gmax, dmax, q(3), x(3), nrm(3), rh(2), rr
    integer :: i, j, ik, inear, kind, nchecked
    character(len=200) :: info

    call set_wave(depth)
    call load_single(0, 0, mesh)
    call ring_points(6, 18, [5.6d0, 8d0, 15d0, 40d0], [0d0, 0d0, 0d0, 0d0], pts)
    allocate (fg(mesh%nbase, mesh%nsys), fdg(mesh%nbase, mesh%nsys), dg(mesh%nbase, mesh%nsys), ddg(mesh%nbase, mesh%nsys))
    do ik = 1, size(k0h)
      call set_k0h(k0h(ik), depth)
      worst = 0d0
      worst_direct = 0d0
      nchecked = 0
      do inear = 1, 2
        do i = 1, pts%n
          call field_influence_row(mesh, pts%x(:, i), .false., fg, fdg, pts%x(:, i), field_mode=.true., &
                                   near_panel=inear == 1)
          call field_influence_row(mesh, pts%x(:, i), .false., dg, ddg, pts%x(:, i), field_mode=.true., &
                                   near_panel=inear == 1, deep=.true.)
          gmax = maxval(abs(fg))
          dmax = maxval(abs(fdg))
          worst = max(worst, maxval(abs(dg - fg))/gmax, maxval(abs(ddg - fdg))/dmax)
          ! (c) The whole mesh (nsys = 1): the source of entry j is the centroid of panel j, the point unmirrored
          x = pts%x(:, i)
          do j = 1, mesh%nbase
            do kind = 1, 2
              if (kind == 1 .and. abs(dg(j, 1) - fg(j, 1)) <= deep_row_limit*gmax) cycle
              if (kind == 2 .and. abs(ddg(j, 1) - fdg(j, 1)) <= deep_row_limit*dmax) cycle
              q = mesh%xc(:, j)
              nrm = mesh%nrm(:, j)
              call pair_waves(q, x, V, WVN, NK, H, wf, wi, wd)
              if (kind == 1) then
                d_fin = mesh%area(j)*(wf(1) - wd(1))/gmax
                d_inf = mesh%area(j)*(wi(1) - wd(1))/gmax
              else
                ! dG/dn with the gradient with respect to the source point: dG/dR along the horizontal of q - x
                rr = sqrt((q(1) - x(1))**2 + (q(2) - x(2))**2)
                rh = (q(1:2) - x(1:2))/rr
                d_fin = mesh%area(j)*((wf(2) - wd(2))*dot_product(rh, nrm(1:2)) + (wf(3) - wd(3))*nrm(3))/dmax
                d_inf = mesh%area(j)*((wi(2) - wd(2))*dot_product(rh, nrm(1:2)) + (wi(3) - wd(3))*nrm(3))/dmax
              end if
              nchecked = nchecked + 1
              worst_direct = max(worst_direct, abs(d_inf))
              write (info, '(a,f6.2,a,i3,a,i4,a,i2,a,2es10.3)') "k0 h = ", WK*H, ", point ", i, ", panel ", j, &
                ", kind ", kind, ": deep and finite against the direct sum ", abs(d_inf), abs(d_fin)
              call check(error, abs(d_inf) <= deep_row_limit .and. abs(d_inf) < abs(d_fin), trim(info))
              if (allocated(error)) return
            end do
          end do
        end do
      end do
      print '(4x,a,f6.2,a,es10.3,a,i0,a,es10.3)', "deep against finite rows at k0 h = ", WK*H, &
        ": max |deep - finite| / row max ", worst, "; entries above 1.3e-3 checked against the direct sum: ", nchecked, &
        ", worst |deep - direct| / row max ", worst_direct
      write (info, '(a,f6.2,a,es10.3,a,es10.3)') "k0 h = ", WK*H, ": deep against finite row ", worst, " above ", &
        gap_limit(ik)
      call check(error, worst <= gap_limit(ik), trim(info))
      if (allocated(error)) return
    end do
  end subroutine test_row_deep_within_tol

  !> Why the control-surface passes keep the finite-depth rows: below z = 0 the deep-water row misses the seabed images.
  !> At high frequency the deep-water G tends to 1/r - 1/r1, the finite-depth G to that plus the images of a seabed with
  !> dG/dz = 0 (image_d). They cancel at z = 0 (field_row_deep_within_tol) but not at the bottom of C under a hull.
  !> Points on the plane z_C under a truncated cylinder (radius R, a draft), field-mode rows as the passes take them, at
  !> k0 h = 10, 20 and 40, for (a) a barge-like case, h = 2 drafts, C bottom 1 m under the hull, and (b) OC4-like cases,
  !> h = 10 drafts, C bottom 5 m and 8 m under the hull (OC4: hull to z = -20 m, C to -28 m, h = 200 m).
  !> At every entry with |deep - finite| > 1.3e-3 of the row maximum, both rows against the direct eigenfunction sum.
  !> Checks: the finite-depth row within 1e-4 of the row maximum of the direct sum there (measured at most 7.2e-5), and
  !> the deep row more than the 1.3e-3 tolerance of item 1 of the field-pass speed-ups off it in every case (measured
  !> 0.15 to 0.19 for (a), 2.3e-3 to 9.3e-3 for (b)). The image model (max A_j |image_d| / row max) is printed: it gives
  !> 0.17 to 0.18 for (a), the measured size, but only 0.8e-3 to 2.0e-3 for (b), where the rest grows with k0 h.
  subroutine test_row_deep_seabed(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: k0h(3) = [10d0, 20d0, 40d0], deep_row_limit = 1.3d-3, finite_limit = 1d-4
    real(8), parameter :: rad(4) = [20d0, 20d0, 20d0, 12d0], dr(4) = [10d0, 20d0, 20d0, 20d0]
    real(8), parameter :: dep(4) = [20d0, 200d0, 200d0, 200d0], zc(4) = [-11d0, -25d0, -28d0, -28d0]
    real(8) :: gg, gd, model, e_inf, e_fin
    integer :: ik, ic
    character(len=200) :: info

    do ic = 1, size(rad)
      do ik = 1, size(k0h)
        call seabed_gap(rad(ic), dr(ic), dep(ic), zc(ic), k0h(ik), gg, gd, model, e_inf, e_fin)
        print '(4x,a,4f8.2,a,f6.1,a,5es11.3)', "seabed: R, draft, h, z_C ", rad(ic), dr(ic), dep(ic), zc(ic), &
          ", k0 h ", k0h(ik), ": gap G, gap dG/dn, image model, deep-direct, finite-direct ", gg, gd, model, e_inf, e_fin
        write (info, '(a,f7.2,a,f6.1,a,es10.3,a,es10.3)') "z_C = ", zc(ic), ", k0 h = ", k0h(ik), &
          ": finite-depth row against the direct sum ", e_fin, " above ", finite_limit
        call check(error, e_fin <= finite_limit, trim(info))
        if (allocated(error)) return
        write (info, '(a,f7.2,a,f6.1,a,es10.3,a)') "z_C = ", zc(ic), ", k0 h = ", k0h(ik), &
          ": the deep row is within the tolerance of the direct sum (", e_inf, "); the seabed term is gone"
        call check(error, e_inf > deep_row_limit, trim(info))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_row_deep_seabed

  !> The gaps of seabed_gap for one case: max |deep - finite| / row max for G (gap_g) and dG/dn (gap_dg), the image
  !> model, and the worst |deep - direct| (e_inf) and |finite - direct| (e_fin) over the row max at the entries whose gap
  !> is above 1.3e-3. 24 points at z = zc, r = 1 m, 0.5 R, 0.9 R and 1.3 R; cylinder of 24 x 4 side and 4 x 24 bottom panels.
  subroutine seabed_gap(radius, draft, depth, zc, k0h, gap_g, gap_dg, model, e_inf, e_fin)
    real(8), intent(in) :: radius, draft, depth, zc, k0h
    real(8), intent(out) :: gap_g, gap_dg, model, e_inf, e_fin
    type(panel_mesh) :: full, mesh
    type(cs_points) :: pts
    complex(8), allocatable :: fg(:, :), fdg(:, :), dg(:, :), ddg(:, :)
    complex(8) :: wf(3), wi(3), wd(3), d_fin, d_inf
    real(8) :: gmax, dmax, m, q(3), x(3), nrm(3), rh(2), rr
    integer :: i, j, kind

    call set_wave(depth)
    call make_cylinder(radius, draft, 24, 4, 4, full, .true.)
    call load_panels(full, 0, 0, mesh)
    call ring_points(6, 18, [1d0, 0.5d0*radius, 0.9d0*radius, 1.3d0*radius], [zc, zc, zc, zc], pts)
    call set_k0h(k0h, depth)
    allocate (fg(mesh%nbase, mesh%nsys), fdg(mesh%nbase, mesh%nsys), dg(mesh%nbase, mesh%nsys), ddg(mesh%nbase, mesh%nsys))
    gap_g = 0d0
    gap_dg = 0d0
    model = 0d0
    e_inf = 0d0
    e_fin = 0d0
    do i = 1, pts%n
      call field_influence_row(mesh, pts%x(:, i), .false., fg, fdg, pts%x(:, i), field_mode=.true.)
      call field_influence_row(mesh, pts%x(:, i), .false., dg, ddg, pts%x(:, i), field_mode=.true., deep=.true.)
      gmax = maxval(abs(fg))
      dmax = maxval(abs(fdg))
      gap_g = max(gap_g, maxval(abs(dg - fg))/gmax)
      gap_dg = max(gap_dg, maxval(abs(ddg - fdg))/dmax)
      m = 0d0
      x = pts%x(:, i)
      do j = 1, mesh%nbase
        m = max(m, mesh%area(j)*abs(image_d(x(3), mesh%xc(3, j), depth, norm2(x(1:2) - mesh%xc(1:2, j)))))
        do kind = 1, 2
          if (kind == 1 .and. abs(dg(j, 1) - fg(j, 1)) <= 1.3d-3*gmax) cycle
          if (kind == 2 .and. abs(ddg(j, 1) - fdg(j, 1)) <= 1.3d-3*dmax) cycle
          q = mesh%xc(:, j)
          nrm = mesh%nrm(:, j)
          call pair_waves(q, x, V, WVN, NK, H, wf, wi, wd)
          if (kind == 1) then
            d_fin = mesh%area(j)*(wf(1) - wd(1))/gmax
            d_inf = mesh%area(j)*(wi(1) - wd(1))/gmax
          else
            rr = sqrt((q(1) - x(1))**2 + (q(2) - x(2))**2)
            rh = (q(1:2) - x(1:2))/rr
            d_fin = mesh%area(j)*((wf(2) - wd(2))*dot_product(rh, nrm(1:2)) + (wf(3) - wd(3))*nrm(3))/dmax
            d_inf = mesh%area(j)*((wi(2) - wd(2))*dot_product(rh, nrm(1:2)) + (wi(3) - wd(3))*nrm(3))/dmax
          end if
          e_inf = max(e_inf, abs(d_inf))
          e_fin = max(e_fin, abs(d_fin))
        end do
      end do
      model = max(model, m/gmax)
    end do
  end subroutine seabed_gap

  !> The images of a seabed with dG/dz = 0 under a free surface with G = 0, less the n = 0 pair 1/r - 1/r1 that the
  !> deep-water G keeps: sum over n /= 0 of (-1)^n (1/|x - x_n| - 1/|x - x_n'|), sources at zeta + 2nh and -zeta + 2nh,
  !> at horizontal distance rr [derived: reflections in z = 0 (sign -) and z = -h (sign +)].
  real(8) function image_d(z, zeta, h, rr)
    real(8), intent(in) :: z, zeta, h, rr
    integer :: n
    image_d = 0d0
    do n = -400, 400
      if (n == 0) cycle
      image_d = image_d + (-1d0)**n*(1d0/hypot(rr, z - zeta - 2d0*n*h) - 1d0/hypot(rr, z + zeta - 2d0*n*h))
    end do
  end function image_d

  !> An outlier-type pair of the field passes above nu h = 50 (gbench/results/outlier_check.txt, point 286 at 1.6 rad/s:
  !> h = 200 m, field point on z = 0, source 0.98 m down, R/h = 0.00147, nu h = 52.2). FINGREEN3D in field mode used the
  !> Limes of PIDCOCK there and missed the direct eigenfunction sum (direct_sum_green) by more than INFGREEN3D did; it now
  !> takes LINTON with 40 terms (FIELD_SERIES). Here the wave part of each against the direct sum (pair_errors), in units
  !> of h: field mode 1.1e-3, deep water 1.67 (measured, the seabed images that INFGREEN3D lacks); the field-mode error
  !> must be the smaller, by 10 at least.
  subroutine test_deep_beats_limes(error)
    type(error_type), allocatable, intent(out) :: error
    integer, parameter :: nk_local = 200
    real(8), parameter :: depth = 200d0, om = 1.6d0
    real(8), parameter :: xq(3) = [6.6751964129d0, 12.9243372398d0, -0.9820344548d0]
    real(8), parameter :: xf(3) = [6.4684960951d0, 13.1331966846d0, 0d0]
    real(8) :: wvn_local(nk_local), nu, e_fin, e_inf
    character(len=160) :: info
    external :: DISPERSION

    nu = om**2/grav
    call DISPERSION(wvn_local, nk_local, om, depth)
    call pair_errors(xq, xf, nu, wvn_local, nk_local, depth, e_fin, e_inf)
    print '(4x,a,f7.5,a,f6.2,a,es10.3,a,es10.3)', "against the direct sum at R/h = ", &
      sqrt((xq(1) - xf(1))**2 + (xq(2) - xf(2))**2)/depth, ", nu h = ", nu*depth, ": field mode ", e_fin, &
      ", deep water ", e_inf
    write (info, '(a,es10.3,a,es10.3)') "field mode is not closer to the direct sum than deep water: ", e_fin, " against ", &
      e_inf
    call check(error, e_inf > 10d0*e_fin, trim(info))
  end subroutine test_deep_beats_limes

  !> The depth guard of the deep-water field rows (deep_rows_allowed, field_deep_draft): a draft of 10 m, k0 h = 12 at every
  !> depth. With the default guard of 10 drafts the rows go deep at h = 100 m (the bound is in) and stay finite at 50 m and
  !> 25 m (5 and 2.5 drafts, where the deep rows moved the sum free-surface F_z by 2.2 and 6.6 percentage points of the exact
  !> maximum); with a guard of 5 they go deep at 50 m; without the guard (0) they go deep at 25 m too. Below field_deep_kh, with the switch off (0), and in deep water (h <= 0) they never go deep, and the
  !> guard reports itself only at finite depth below the ratio.
  subroutine test_deep_draft_guard(error)
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: draft = 10d0, kh = 12d0

    call check(error, deep_rows_allowed(100d0, draft, kh/100d0, 10d0, 10d0), "h = 100 m, 10 drafts: deep (the bound is in)")
    if (allocated(error)) return
    call check(error, .not. deep_rows_allowed(50d0, draft, kh/50d0, 10d0, 10d0), "h = 50 m, 5 drafts: finite")
    if (allocated(error)) return
    call check(error, deep_rows_guarded(50d0, draft, 10d0), "h = 50 m: the guard acts")
    if (allocated(error)) return
    call check(error, .not. deep_rows_allowed(25d0, draft, kh/25d0, 10d0, 10d0), "h = 25 m, 2.5 drafts: finite")
    if (allocated(error)) return
    call check(error, deep_rows_allowed(50d0, draft, kh/50d0, 10d0, 5d0), "h = 50 m with a guard of 5 drafts: deep")
    if (allocated(error)) return
    call check(error, deep_rows_allowed(25d0, draft, kh/25d0, 10d0, 0d0), "h = 25 m, no guard: deep")
    if (allocated(error)) return
    call check(error, .not. deep_rows_guarded(25d0, draft, 0d0), "no guard: never guarded")
    if (allocated(error)) return
    call check(error, .not. deep_rows_allowed(100d0, draft, 8d0/100d0, 10d0, 10d0), "k0 h = 8 below field_deep_kh: finite")
    if (allocated(error)) return
    call check(error, .not. deep_rows_allowed(100d0, draft, kh/100d0, 0d0, 10d0), "field_deep_kh = 0: finite")
    if (allocated(error)) return
    call check(error, .not. deep_rows_allowed(-1d0, draft, 1d0, 10d0, 10d0), "deep water (h < 0): no switch")
    if (allocated(error)) return
    call check(error, .not. deep_rows_guarded(-1d0, draft, 10d0), "deep water: not guarded")
  end subroutine test_deep_draft_guard

  !> The errors of FINGREEN3D in field mode (e_fin) and of INFGREEN3D (e_inf) against the direct eigenfunction sum
  !> (direct_sum_green) for the source xq and the field point xf: the largest of the wave parts G, dG/dR and dG/dz
  !> (pair_waves), in units of h (G h, dG/dR h^2, dG/dz h^2).
  subroutine pair_errors(xq, xf, nu, wvn, nk_in, depth, e_fin, e_inf)
    real(8), intent(in) :: xq(3), xf(3), nu, wvn(:), depth
    integer, intent(in) :: nk_in
    real(8), intent(out) :: e_fin, e_inf
    real(8) :: scale(3)
    complex(8) :: wf(3), wi(3), wd(3)

    call pair_waves(xq, xf, nu, wvn, nk_in, depth, wf, wi, wd)
    scale = [depth, depth**2, depth**2]
    e_fin = maxval(abs(wf - wd)*scale)
    e_inf = maxval(abs(wi - wd)*scale)

  end subroutine pair_errors

  !> The wave parts (G, dG/dR, dG/dz) of FINGREEN3D in field mode (wf), of INFGREEN3D (wi) and of the direct eigenfunction
  !> sum (wd, direct_sum_green) for the source xq and the field point xf. The wave part of a FLAG = 0 result is
  !> G - 1/r - 1/r1 with its gradient, taken with respect to the source point, as direct_sum_green has it (radial of
  !> gbench/outlier_check.f90).
  subroutine pair_waves(xq, xf, nu, wvn, nk_in, depth, wf, wi, wd)
    real(8), intent(in) :: xq(3), xf(3), nu, wvn(:), depth
    integer, intent(in) :: nk_in
    complex(8), intent(out) :: wf(3), wi(3), wd(3)
    real(8) :: rr
    complex(8) :: gf(4), gi(4)

    rr = sqrt((xq(1) - xf(1))**2 + (xq(2) - xf(2))**2)
    call FINGREEN3D(xq(1), xf(1), xq(2), xf(2), xq(3), xf(3), nu, wvn, nk_in, depth, gf, 0, FIELD=.true.)
    call INFGREEN3D(xq(1), xf(1), xq(2), xf(2), xq(3), xf(3), nu, gi, 0)
    call direct_sum_green(rr, xq(3), xf(3), nu, wvn(1), depth, wd)
    wf = wave_part(gf)
    wi = wave_part(gi)

  contains

    function wave_part(gr) result(w)
      complex(8), intent(in) :: gr(4)
      complex(8) :: w(3)
      real(8) :: sr, sr1

      sr = sqrt(rr**2 + (xf(3) - xq(3))**2)
      sr1 = sqrt(rr**2 + (xf(3) + xq(3))**2)
      w(1) = gr(1) - 1d0/sr - 1d0/sr1
      w(2) = (gr(2)*(xq(1) - xf(1)) + gr(3)*(xq(2) - xf(2)))/rr + (rr/sr**3 + rr/sr1**3)
      w(3) = gr(4) + ((xq(3) - xf(3))/sr**3 + (xf(3) + xq(3))/sr1**3)
    end function wave_part
  end subroutine pair_waves

end module test_field_velocity

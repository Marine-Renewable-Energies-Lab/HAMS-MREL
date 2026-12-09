!> Free-surface hull panels (FreeSurfacePanels): hull panels lying in z = 0, e.g. the massless disk at the internal
!> free surface of an OWC. Tests of the pieces: the integral of log r over a plane panel for a point in its plane, and
!> the detection of free-surface panels.
module test_fs_panels

  use testdrive, only : new_unittest, unittest_type, error_type, check
  use FreeSurfacePanels, only : FS_LOG_INTEGRAL, FS_DETECT

  implicit none
  private
  public :: collect_fs_panels

  real(8), parameter :: pi = 3.141592653589793d0

contains

  subroutine collect_fs_panels(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
      new_unittest("fs_log_integral_polygon", test_log_integral), &
      new_unittest("fs_panel_detect", test_detect), &
      new_unittest("fs_wave_remainder_smooth", test_remainder), &
      new_unittest("fs_wave_part_source_in_z0", test_wave_part_z0) &
    ]
  end subroutine collect_fs_panels

  !> WAVE_PART_PANEL for a source panel lying in z = 0 (a free-surface panel) and a field point just below it, off its
  !> edge, as for a wall panel next to the OWC disc: against a 24 x 24-cell, 8-point Gauss reference of the same wave
  !> part (INFGREEN3D with FLAG = 1, less the image 1/r1). Deep water, T = 2.5 s.
  subroutine test_wave_part_z0(error)
    use PanelMesh_mod, only : XYZ, NCN, NCON, PNSZ
    use SingularIntgr, only : WAVE_PART_PANEL
    use INFG3D_Open, only : INFGREEN3D
    type(error_type), allocatable, intent(out) :: error
    real(8), parameter :: gx(4) = [0.1834346424956498d0, 0.5255324099163290d0, 0.7966664774136267d0, 0.9602898564975363d0]
    real(8), parameter :: gw(4) = [0.3626837833783620d0, 0.3137066387760850d0, 0.2223810344533745d0, 0.1012285362903763d0]
    integer, parameter :: nc = 24
    real(8) :: a(4,3), p(3,3), v, wd(1), xa, xb, wa, wb, q(3), pq(3), r1, ar
    complex(8) :: got(4), ref, g(4), one
    integer :: k, i, j, ia, ib
    character(len=200) :: msg
    v = (2d0*pi/2.5d0)**2/9.80665d0
    a(1,:) = [2.0d0, -0.2d0, 0d0]; a(2,:) = [1.9375d0, -0.2d0, 0d0]
    a(3,:) = [1.9375d0, 0.2d0, 0d0]; a(4,:) = [2.0d0, 0.2d0, 0d0]
    if (allocated(XYZ)) deallocate(XYZ, NCN, NCON, PNSZ)
    allocate(XYZ(4,3), NCN(1), NCON(1,4), PNSZ(1))
    XYZ = a; NCN(1) = 4; NCON(1,:) = [1, 2, 3, 4]; PNSZ(1) = 0.4d0
    ar = 0.0625d0*0.4d0
    p(1,:) = [2.0d0, 0.0d0, -0.03125d0]       ! wall centroid next to the panel edge
    p(2,:) = [2.0d0, 0.1d0, -0.01d0]
    p(3,:) = [2.1d0, 0.0d0, -0.1d0]
    wd = 0d0
    do k = 1, 3
      call WAVE_PART_PANEL(p(k,:), 1, v, wd, 1, -1d0, got)
      ref = (0d0, 0d0)
      do i = 1, nc
       do j = 1, nc
        do ia = -4, 4
         if (ia == 0) cycle
         xa = (dble(i-1) + 0.5d0*(1d0 + sign(gx(abs(ia)), dble(ia))))/nc; wa = 0.5d0*gw(abs(ia))/nc
         do ib = -4, 4
          if (ib == 0) cycle
          xb = (dble(j-1) + 0.5d0*(1d0 + sign(gx(abs(ib)), dble(ib))))/nc; wb = 0.5d0*gw(abs(ib))/nc
          q = (1d0-xa)*(1d0-xb)*a(1,:) + xa*(1d0-xb)*a(2,:) + xa*xb*a(3,:) + (1d0-xa)*xb*a(4,:)
          call INFGREEN3D(q(1), p(k,1), q(2), p(k,2), q(3), p(k,3), v, g, 1)
          pq = [q(1)-p(k,1), q(2)-p(k,2), q(3)+p(k,3)]; r1 = norm2(pq)
          ref = ref + wa*wb*ar*(g(1) - 1d0/r1)
         end do
        end do
       end do
      end do
      q = sum(a, dim=1)/4d0
      call INFGREEN3D(q(1), p(k,1), q(2), p(k,2), q(3), p(k,3), v, g, 1)
      pq = [q(1)-p(k,1), q(2)-p(k,2), q(3)+p(k,3)]
      one = (g(1) - 1d0/norm2(pq))*ar
      write(msg, '(a,i0,a,4es12.4,a,2es12.4)') "point ", k, ": integral, reference ", got(1), ref, "; one point ", one
      print '(4x,a)', trim(msg)
      call check(error, abs(got(1) - ref) < 2d-3*abs(ref), trim(msg))
      if (allocated(error)) return
    end do
  end subroutine test_wave_part_z0

  !> In z = 0 the wave part of INFGREEN3D has the logarithm -2 V log R: G_w + 2 V log R tends to a finite limit as R goes
  !> to 0 (a wrong coefficient c would leave (c - 2 V) log R, which changes by 4.6 (c - 2V) from R = 1e-3 to 1e-5), for
  !> V = 0.1, 1 and 3 /m. What is left is linear in R near 0, about 2 V^2 R (from the Struve function of the wave part):
  !> the real part changes by less than 3 V^2 R + 1e-7; the imaginary part, 2 pi V J0(V R), by 2 pi V (V R)^2 / 4, so by
  !> less than 2 V^3 R^2 + 1e-9.
  subroutine test_remainder(error)
    use FreeSurfacePanels, only : FS_WAVE_REMAINDER
    type(error_type), allocatable, intent(out) :: error
    real(8) :: v(3)
    complex(8) :: a, b, c
    integer :: k
    character(len=160) :: msg
    v = [0.1d0, 1d0, 3d0]
    do k = 1, 3
      a = FS_WAVE_REMAINDER(1d-3, v(k), 1d0)
      b = FS_WAVE_REMAINDER(1d-5, v(k), 1d0)
      c = FS_WAVE_REMAINDER(0d0, v(k), 1d0)
      write(msg, '(a,f4.1,a,6es12.4)') "V = ", v(k), ": remainder at R = 1e-3, 1e-5, 0:", a, b, c
      write(msg, '(a,f4.1,a,3es12.4)') "V = ", v(k), ": real part changes from R = 1e-3 to 1e-5, 1e-5 to 0, imag:", &
            real(a - b), real(b - c), aimag(a - c)
      call check(error, abs(real(a - b)) < 3d0*v(k)**2*1d-3 + 1d-7 .and. abs(real(b - c)) < 3d0*v(k)**2*1d-5 + 1d-7 &
                 .and. abs(aimag(a - c)) < 2d0*v(k)**3*1d-6 + 1d-9, trim(msg))
      if (allocated(error)) return
    end do
  end subroutine test_remainder

  !> Reference: the panel split into triangles (p, a, b) over its edges, each mapped to the unit square by the Duffy map
  !> x = p + u (a - p + v (b - a)), Jacobian u |(a - p) x (b - a)|, integrated by the midpoint rule on N x N cells. The
  !> log u singularity is integrable, so the rule converges; the triangles carry the sign of their orientation.
  real(8) function reference(p, a, nn)
    real(8), intent(in) :: p(3), a(4,3)
    integer, intent(in) :: nn
    integer, parameter :: n = 1500
    integer :: e, i, j
    real(8) :: pa(2), ab(2), u, v, x(2), jac, s
    reference = 0d0
    do e = 1, nn
      pa = a(e,1:2) - p(1:2)
      ab = a(mod(e, nn) + 1, 1:2) - a(e,1:2)
      jac = pa(1)*ab(2) - pa(2)*ab(1)
      s = 0d0
      do i = 1, n
        u = (i - 0.5d0)/n
        do j = 1, n
          v = (j - 0.5d0)/n
          x = u*(pa + v*ab)
          s = s + u*log(sqrt(x(1)**2 + x(2)**2))
        end do
      end do
      reference = reference + s*jac/dble(n)**2
    end do
  end function reference

  !> A quadrilateral (unit square, both node orders) and a triangle: the point at the centroid, at a vertex, on an edge
  !> and outside. Agreement to 1e-5 relative to the panel area.
  subroutine test_log_integral(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: q(4,3), t(4,3), qr(4,3), pts(4,3), got, ref
    integer :: k
    character(len=160) :: msg
    q = 0d0
    q(:,1) = [0d0, 1.3d0, 1.1d0, -0.1d0]
    q(:,2) = [0d0, 0.1d0, 0.9d0, 0.8d0]
    qr = q(4:1:-1,:)
    t = 0d0
    t(1:3,1) = [0d0, 0.5d0, 0.1d0]
    t(1:3,2) = [0d0, 0.05d0, 0.4d0]
    pts = 0d0
    pts(1,1:2) = sum(q(:,1:2), dim=1)/4d0
    pts(2,1:2) = q(2,1:2)
    pts(3,1:2) = 0.5d0*(q(3,1:2) + q(4,1:2))
    pts(4,1:2) = [2d0, -0.7d0]
    do k = 1, 4
      got = FS_LOG_INTEGRAL(pts(k,:), q, 4)
      ref = reference(pts(k,:), q, 4)
      write(msg, '(a,i0,a,2es16.8)') "quad, point ", k, ": analytic, reference", got, ref
      call check(error, abs(got - ref) < 1d-5, trim(msg))
      if (allocated(error)) return
      got = FS_LOG_INTEGRAL(pts(k,:), qr, 4)
      call check(error, abs(got - ref) < 1d-5, "reversed node order: "//trim(msg))
      if (allocated(error)) return
    end do
    pts(1,1:2) = sum(t(1:3,1:2), dim=1)/3d0
    got = FS_LOG_INTEGRAL(pts(1,:), t, 3)
    ref = reference(pts(1,:), t, 3)
    write(msg, '(a,2es16.8)') "triangle, centroid: analytic, reference", got, ref
    call check(error, abs(got - ref) < 1d-6, trim(msg))
  end subroutine test_log_integral

  !> Panels with all nodes in z = 0 and the HAMS normal up (+z) are free-surface panels: panel 1 (nodes clockwise seen
  !> from above, so (x4 - x2) x (x3 - x1) points up) and the triangle 4. Panel 5, the same square counter-clockwise
  !> (normal down, the top of a closed body), is not; nor panel 2 with nodes below, nor panel 3 in z = -1e-6.
  subroutine test_detect(error)
    type(error_type), allocatable, intent(out) :: error
    real(8) :: xyz(7,3)
    integer :: ncn(5), ncon(5,4), nfs
    logical, allocatable :: isfs(:)
    xyz(:,1) = [0d0, 1d0, 1d0, 0d0, 0d0, 1d0, 0.5d0]
    xyz(:,2) = [0d0, 0d0, 1d0, 1d0, 0d0, 0d0, 0.5d0]
    xyz(:,3) = [0d0, 0d0, 0d0, 0d0, -1d0, -1d0, -1d-6]
    ncn = [4, 4, 3, 3, 4]
    ncon = 0
    ncon(1,:) = [4, 3, 2, 1]
    ncon(2,:) = [1, 5, 6, 2]
    ncon(3,1:3) = [5, 6, 7]
    ncon(4,1:3) = [1, 4, 2]
    ncon(5,:) = [1, 2, 3, 4]
    call FS_DETECT(xyz, 7, 5, ncn, ncon, isfs, nfs)
    call check(error, nfs == 2 .and. isfs(1) .and. isfs(4) .and. .not. (isfs(2) .or. isfs(3) .or. isfs(5)), &
               "panels 1 and 4 only")
  end subroutine test_detect

end module test_fs_panels

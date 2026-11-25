!> Free-surface hull panels (hull panels in z = 0, FreeSurfacePanels) through the whole program.
!> test/data/fs_panels/dock: a disk of radius a = 1 m in z = 0 of 256 free-surface panels, deep water, nu = 1e-3 and 1 /m.
!> As nu goes to 0 the free surface outside the disk becomes a rigid wall, so the disk in heave is a piston in a rigid
!> baffle, with the potential phi = (1/2 pi) int v / R dS (Rayleigh's integral, G = 2/R in the wall) and the added mass
!> (rho / 2 pi) int int dS dS' / R = 8 rho a^3 / 3, since int int dS dS' / R = 16 pi a^3 / 3 over a disk of radius a
!> (the low-frequency mass load of a baffled piston).
!> test/data/fs_panels/dock_finite: the same with water depth 10 m, which v1 does not support: the run stops.
module test_integration_fs_panels

    use testdrive, only : new_unittest, unittest_type, error_type, check, test_failed
    use testing_utilities

    implicit none
    private
    public :: setup_fs_panels, collect_tests_fs_panels

contains

    subroutine setup_fs_panels(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [new_unittest("run_fs_panel_cases", run_cases)]
    end subroutine setup_fs_panels

    subroutine collect_tests_fs_panels(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [new_unittest("dock_low_frequency_piston", test_piston), &
                     new_unittest("dock_haskind_damping", test_haskind), &
                     new_unittest("fs_panels_finite_depth_stops", test_finite_stops)]
    end subroutine collect_tests_fs_panels

    !> A_ij, B_ij (AmssDamp.1) and |X_i| (ExcForce.3, heading 0) of the dock at the frequency closest to OMEGA.
    subroutine read_dock(omega, i0, a, b, x, ok)
        real(8), intent(in) :: omega
        integer, intent(in) :: i0
        real(8), intent(out) :: a, b, x
        logical, intent(out) :: ok
        real(8) :: w, aa, bb, hd, xm, best
        integer :: u, ios, i, j
        ok = .false.
        a = 0d0
        b = 0d0
        x = 0d0
        best = huge(1d0)
        open(newunit=u, file=native_path(get_running_exe_path()//"output_fs_dock/Wamit_format/AmssDamp.1"), &
             status="old", action="read", iostat=ios)
        if (ios /= 0) return
        do
            read(u, *, iostat=ios) w, i, j, aa, bb
            if (ios /= 0) exit
            if (i == i0 .and. j == i0 .and. abs(w - omega) < best) then
                best = abs(w - omega)
                a = aa
                b = bb
            end if
        end do
        close(u)
        best = huge(1d0)
        open(newunit=u, file=native_path(get_running_exe_path()//"output_fs_dock/Wamit_format/ExcForce.3"), &
             status="old", action="read", iostat=ios)
        if (ios /= 0) return
        do
            read(u, *, iostat=ios) w, hd, i, xm
            if (ios /= 0) exit
            if (i == i0 .and. abs(w - omega) < best) then
                best = abs(w - omega)
                x = xm
            end if
        end do
        close(u)
        ok = (best < 1d-3)
    end subroutine read_dock

    !> Haskind's relation for an axisymmetric body in deep water, B33 = k |X3|^2 / (4 rho g c_g) with c_g = omega / (2k)
    !> (Newman 1977, Sec. 6.19, the integral over headings of |X3|^2 taken as 2 pi |X3|^2), in WAMIT form (L = 1, unit
    !> amplitude): B33 = k |X3|^2 / 2, at nu = 1e-3 and 1 /m, to 1 %. The damping comes from the radiation solve and the
    !> excitation from the diffraction solve, so this checks both with the panels in z = 0.
    subroutine test_haskind(error)
        type(error_type), allocatable, intent(out) :: error
        real(8), parameter :: g = 9.80665d0
        real(8) :: om(2), a, b, x, k
        integer :: n
        logical :: ok
        character(len=200) :: msg
        om = [sqrt(g*1d-3), sqrt(g)]
        do n = 1, 2
            call read_dock(om(n), 3, a, b, x, ok)
            k = om(n)**2/g
            write(msg, '(a,f6.3,a,2es14.6)') 'dock, omega =', om(n), ': B33, k |X3|^2 / 2', b, k*x**2/2d0
            print '(4x,a)', trim(msg)
            call check(error, ok .and. abs(b - k*x**2/2d0) < 0.01d0*b, trim(msg))
            if (allocated(error)) return
        end do
    end subroutine test_haskind

    subroutine run_cases(error)
        type(error_type), allocatable, intent(out) :: error
        character(:), allocatable :: command
        character(len=16) :: code
        integer :: exitcode
        command = native_path(hamsexe_path//" "//get_repo_root_path()//"test/data/fs_panels/dock/input/ " &
                              //get_running_exe_path()//"output_fs_dock/ > "//get_running_exe_path()//"fs_dock.log") &
                  //" 2>&1"
        call execute_command_line(command, exitstat=exitcode, wait=.true.)
        if (exitcode /= 0) then
            write (code, '(I0)') exitcode
            call test_failed(error, "HAMS failed for fs_panels/dock with exit code "//trim(code))
        end if
    end subroutine run_cases

    !> A33 / (rho a^3) of the dock at nu = 1e-3 /m within 1 % of 8/3; B33 / (rho omega a^3) small (it goes as nu a).
    subroutine test_piston(error)
        type(error_type), allocatable, intent(out) :: error
        real(8) :: a, b, x
        logical :: ok
        character(len=200) :: msg
        call read_dock(sqrt(9.80665d-3), 3, a, b, x, ok)
        write(msg, '(a,2es14.6,a,es14.6)') 'dock, nu = 1e-3: A33, B33', a, b, '; baffled piston 8/3 =', 8d0/3d0
        print '(4x,a)', trim(msg)
        call check(error, ok .and. abs(a - 8d0/3d0) < 0.01d0*8d0/3d0 .and. abs(b) < 0.05d0, trim(msg))
    end subroutine test_piston

    !> Finite depth with free-surface panels stops at input, naming the limit.
    subroutine test_finite_stops(error)
        type(error_type), allocatable, intent(out) :: error
        character(:), allocatable :: command, logf
        character(len=1024) :: line
        integer :: exitcode, u, ios
        logical :: found
        logf = get_running_exe_path()//"fs_dock_finite.log"
        command = native_path(hamsexe_path//" "//get_repo_root_path()//"test/data/fs_panels/dock_finite/input/ " &
                              //get_running_exe_path()//"output_fs_dock_finite/ > "//logf)//" 2>&1"
        call execute_command_line(command, exitstat=exitcode, wait=.true.)
        call check(error, exitcode /= 0, "dock_finite: the run did not stop")
        if (allocated(error)) return
        found = .false.
        open(newunit=u, file=native_path(logf), status="old", action="read", iostat=ios)
        if (ios == 0) then
            do
                read(u, '(a)', iostat=ios) line
                if (ios /= 0) exit
                if (index(line, "free-surface panels") > 0 .and. index(line, "deep water") > 0) found = .true.
            end do
            close(u)
        end if
        call check(error, found, "dock_finite: no line with the deep-water message in "//logf)
    end subroutine test_finite_stops

end module test_integration_fs_panels

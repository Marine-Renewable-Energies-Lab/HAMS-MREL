!> Deep_water_switch: the truncated cylinder of control_cyl (h = 100 m; nu*h = 5.0, 9.2, 12.3) run without the switch
!> and with "Deep_water_switch 9.0" (control_cyl_deepsw). Below the switch the results must not change at all; above
!> it they must change (the deep-water Green function is used) and stay close to finite depth, since the bottom is far.
module test_integration_deepsw

    use testdrive, only : new_unittest, unittest_type, error_type, check, test_failed, skip_test
    use testing_utilities

    implicit none
    private
    public :: setup_deepsw, collect_tests_deepsw

    logical :: simulation_execution_failed = .false.

    contains

    subroutine setup_deepsw(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [ &
            new_unittest("run_deepsw_off", run_off), &
            new_unittest("run_deepsw_on", run_on) &
        ]
    end subroutine setup_deepsw

    subroutine collect_tests_deepsw(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [ &
            new_unittest("deepsw_logged", test_logged), &
            new_unittest("deepsw_added_mass_damping", test_amssdamp), &
            new_unittest("deepsw_excitation", test_excitation) &
        ]
    end subroutine collect_tests_deepsw

    subroutine run_case(case, tag, error)
        character(len=*), intent(in) :: case, tag
        type(error_type), allocatable, intent(out) :: error
        character(:), allocatable :: inputdir, outputdir, command
        character(len=16) :: errcode
        integer :: exitcode

        inputdir  = get_repo_root_path()//"test/data/"//case//"/input/"
        outputdir = get_running_exe_path()//"output_deepsw_"//tag//"/"
        command   = native_path(hamsexe_path//" "//inputdir//" "//outputdir//" > "//get_running_exe_path()// &
                    "deepsw_"//tag//".log")//" 2>&1"
        print *, "Running simulation "//case
        call execute_command_line(command, exitstat=exitcode, wait=.true.)
        if (exitcode /= 0) then
            simulation_execution_failed = .true.
            write(errcode, '(I0)') exitcode
            call test_failed(error, "Error: could not execute HAMS for "//case//". Exit code: "//trim(errcode))
        end if
    end subroutine run_case

    subroutine run_off(error)
        type(error_type), allocatable, intent(out) :: error
        call run_case("control_cyl", "off", error)
    end subroutine run_off

    subroutine run_on(error)
        type(error_type), allocatable, intent(out) :: error
        call run_case("control_cyl_deepsw", "on", error)
    end subroutine run_on

    !> The run with the switch reports it; the run without does not.
    subroutine test_logged(error)
        type(error_type), allocatable, intent(out) :: error
        if (simulation_execution_failed) then
            call skip_test(error, "Skipping: a deep-switch simulation failed")
            return
        end if
        call check(error, log_has("on", "Deep-water Green function at nu*h >=     9.00"), &
                   "the switched run does not report the switch")
        if (allocated(error)) return
        call check(error, .not. log_has("off", "Deep-water Green function"), "the run without the switch reports it")
    end subroutine test_logged

    logical function log_has(tag, text)
        character(len=*), intent(in) :: tag, text
        character(len=512) :: line
        integer :: u, ios
        log_has = .false.
        open(newunit=u, file=get_running_exe_path()//"deepsw_"//tag//".log", status="old", action="read", iostat=ios)
        if (ios /= 0) return
        do
            read(u, '(A)', iostat=ios) line
            if (ios /= 0) exit
            if (index(line, text) > 0) then
                log_has = .true.
                exit
            end if
        end do
        close(u)
    end function log_has

    !> Added mass and damping (.1), compared per frequency relative to the largest |value| of each column.
    !> Measured largest relative changes above the switch (local ifort build): A 7.6e-4, B 3.5e-4 (2x measured below).
    subroutine test_amssdamp(error)
        type(error_type), allocatable, intent(out) :: error
        call compare_file("AmssDamp.1", 5, [4, 5], [1.6d-3, 7.0d-4], error)
    end subroutine test_amssdamp

    !> Exciting force (.3; columns: omega, heading, mode, |X|, phase, Re, Im), Re and Im.
    !> Measured largest relative changes above the switch (local ifort build): Re 3.3e-4, Im 1.8e-4 (2x measured below).
    subroutine test_excitation(error)
        type(error_type), allocatable, intent(out) :: error
        call compare_file("ExcForce.3", 7, [6, 7], [7.0d-4, 4.0d-4], error)
    end subroutine test_excitation

    !> Rows at omega = 0.70 (nu*h = 5.0, below the switch) must be identical; rows at 0.95 and 1.10 must differ by more
    !> than 1e-9 and less than TOL, relative to the largest |value| of the column over all rows.
    subroutine compare_file(name, ncol, cols, tol, error)
        character(len=*), intent(in) :: name
        integer, intent(in) :: ncol, cols(:)
        real(8), intent(in) :: tol(:)
        type(error_type), allocatable, intent(out) :: error
        real(8), allocatable :: a(:,:), b(:,:)
        real(8) :: scale, dmax_below, dmax_above
        integer :: k, c
        character(len=200) :: msg

        if (simulation_execution_failed) then
            call skip_test(error, "Skipping: a deep-switch simulation failed")
            return
        end if
        call read_rows(get_running_exe_path()//"output_deepsw_off/Wamit_format/"//name, ncol, a)
        call read_rows(get_running_exe_path()//"output_deepsw_on/Wamit_format/"//name, ncol, b)
        call check(error, size(a, 1) > 0 .and. size(a, 1) == size(b, 1), name//": the two runs have different rows")
        if (allocated(error)) return
        do k = 1, size(cols)
            c = cols(k)
            scale = maxval(abs(a(:, c)))
            dmax_below = maxval(abs(a(:, c) - b(:, c)), mask=abs(a(:, 1) - 0.7d0) < 1d-6)/scale
            dmax_above = maxval(abs(a(:, c) - b(:, c)), mask=abs(a(:, 1) - 0.7d0) > 1d-6)/scale
            write(msg, '(A,I0,A,ES9.2,A,ES9.2)') name//", column ", c, ": change below the switch ", dmax_below, &
                ", above ", dmax_above
            print '(A)', "    "//trim(msg)
            call check(error, dmax_below == 0d0, "results below the switch changed: "//trim(msg))
            if (allocated(error)) return
            call check(error, dmax_above > 1d-9, "the switch had no effect: "//trim(msg))
            if (allocated(error)) return
            call check(error, dmax_above < tol(k), "the switch changed the results too much: "//trim(msg))
            if (allocated(error)) return
        end do
    end subroutine compare_file

    subroutine read_rows(path, ncol, a)
        character(len=*), intent(in) :: path
        integer, intent(in) :: ncol
        real(8), allocatable, intent(out) :: a(:,:)
        real(8) :: row(ncol)
        real(8), allocatable :: tmp(:,:)
        integer :: u, ios, n
        allocate(a(0, ncol))
        open(newunit=u, file=path, status="old", action="read", iostat=ios)
        if (ios /= 0) return
        n = 0
        do
            read(u, *, iostat=ios) row
            if (ios /= 0) exit
            if (row(1) <= 0d0) cycle                                 ! zero- and infinite-frequency limits, if any
            n = n + 1
            allocate(tmp(n, ncol))
            tmp(1:n-1, :) = a
            tmp(n, :) = row
            call move_alloc(tmp, a)
        end do
        close(u)
    end subroutine read_rows

end module test_integration_deepsw

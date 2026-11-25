program unit_tester
  
    ! Testing framework imports
    use, intrinsic :: iso_fortran_env, only : error_unit
    use testdrive, only : run_testsuite, new_testsuite, testsuite_type
    use testdrive_version, only : get_testdrive_version

    ! Tests imports (add only collect functions)
    use test_suite2, only : collect_suite2
    use test_fingreen3d, only : collect_fingreen3d, collect_deep_water_switch
    use test_infgreen3d, only : collect_infgreen3d
    use test_iterative_solvers, only : collect_iterative_solvers
    use test_create_directory, only : collect_create_directory
    use test_image_term, only : collect_image_term
    use test_generalized_modes, only : collect_generalized_modes
    use test_panel_integrals, only : collect_panel_integrals
    use test_second_order_input, only : collect_second_order_input
    use test_first_order_state, only : collect_first_order_state, collect_first_order_state_serial
    use test_surface_geometry, only : collect_surface_geometry
    use test_surface_velocity, only : collect_surface_velocity
    use test_far_field, only : collect_far_field
    use test_near_field, only : collect_near_field
    use test_second_order_output, only : collect_second_order_output
    use test_waterline_field, only : collect_waterline_field
    use test_source_velocity, only : collect_source_velocity
    use test_control_surface_mesh, only : collect_control_surface_mesh
    use test_field_velocity, only : collect_field_velocity
    use test_control_drift, only : collect_control_drift
    use test_qtf, only : collect_qtf
    use test_second_order_incident, only : collect_so_incident
    use test_qtf_potential, only : collect_qtf_potential
    use test_sharp_edge, only : collect_sharp_edge
    use test_qtf_field, only : collect_qtf_field, collect_qtf_field_serial
    use test_qtf_free_surface, only : collect_qtf_free_surface
    use test_partial_waves, only : collect_partial_waves
    use test_qtf_direct, only : collect_qtf_direct
    use test_qtf_direct_fs, only : collect_qtf_direct_fs
    use test_qtf_direct_field, only : collect_qtf_direct_field
    use test_lid_wave_part, only : collect_lid_wave_part
    use test_normal_equations, only : collect_normal_equations
    use test_wamit_scaling, only : collect_wamit_scaling
    use test_qtf_motion, only : collect_qtf_motion
    use test_dipole_kernel, only : collect_dipole_kernel
    use test_green_hessian, only : collect_green_hessian
    use test_dipole_input, only : collect_dipole_input
    use test_dipole_solve, only : collect_dipole_solve
    use test_dipole_bodies, only : collect_dipole_bodies
    use test_dipole_multi, only : collect_dipole_multi
    use test_fs_panels, only : collect_fs_panels

    implicit none
    integer :: stat, is
    character(len=64) :: only_suite
    type(testsuite_type), allocatable :: testsuites(:)
    character(len=*), parameter :: fmt = '("#", *(1x, a))'
    integer :: major, minor, patch
    character(len=:), allocatable :: version_string

    call get_testdrive_version(major, minor, patch, version_string)
    print *, "Test-Drive version: ", version_string

    ! Specify the tests that need to be run
    testsuites = [ &
        new_testsuite("suite2", collect_suite2), &
        new_testsuite("fingreen3d", collect_fingreen3d), &
        new_testsuite("deep_water_switch", collect_deep_water_switch), &
        new_testsuite("infgreen3d", collect_infgreen3d), &
        new_testsuite("iterative_solvers", collect_iterative_solvers), &
        new_testsuite("create_directory", collect_create_directory), &
        new_testsuite("image_term", collect_image_term), &
        new_testsuite("generalized_modes", collect_generalized_modes), &
        new_testsuite("panel_integrals", collect_panel_integrals), &
        new_testsuite("second_order_input", collect_second_order_input), &
        new_testsuite("first_order_state", collect_first_order_state), &
        new_testsuite("first_order_state_serial", collect_first_order_state_serial), &
        new_testsuite("surface_geometry", collect_surface_geometry), &
        new_testsuite("surface_velocity", collect_surface_velocity), &
        new_testsuite("far_field", collect_far_field), &
        new_testsuite("near_field", collect_near_field), &
        new_testsuite("second_order_output", collect_second_order_output), &
        new_testsuite("waterline_field", collect_waterline_field), &
        new_testsuite("source_velocity", collect_source_velocity), &
        new_testsuite("control_surface_mesh", collect_control_surface_mesh), &
        new_testsuite("field_velocity", collect_field_velocity), &
        new_testsuite("control_drift", collect_control_drift), &
        new_testsuite("qtf", collect_qtf), &
        new_testsuite("so_incident", collect_so_incident), &
        new_testsuite("qtf_potential", collect_qtf_potential), &
        new_testsuite("sharp_edge", collect_sharp_edge), &
        new_testsuite("qtf_field", collect_qtf_field), &
        new_testsuite("qtf_field_serial", collect_qtf_field_serial), &
        new_testsuite("qtf_free_surface", collect_qtf_free_surface), &
        new_testsuite("partial_waves", collect_partial_waves), &
        new_testsuite("qtf_direct", collect_qtf_direct), &
        new_testsuite("qtf_direct_fs", collect_qtf_direct_fs), &
        new_testsuite("qtf_direct_field", collect_qtf_direct_field), &
        new_testsuite("lid_wave_part", collect_lid_wave_part), &
        new_testsuite("normal_equations", collect_normal_equations), &
        new_testsuite("wamit_scaling", collect_wamit_scaling), &
        new_testsuite("qtf_motion", collect_qtf_motion), &
        new_testsuite("dipole_kernel", collect_dipole_kernel), &
        new_testsuite("green_hessian", collect_green_hessian), &
        new_testsuite("dipole_input", collect_dipole_input), &
        new_testsuite("dipole_solve", collect_dipole_solve), &
        new_testsuite("dipole_bodies", collect_dipole_bodies), &
        new_testsuite("dipole_multi", collect_dipole_multi), &
        new_testsuite("fs_panels", collect_fs_panels) &
    ]

    stat = 0

    ! An optional first argument names the one suite to run (while iterating); without it every suite runs.
    only_suite = ''
    if (command_argument_count() >= 1) call get_command_argument(1, only_suite)
    do is = 1, size(testsuites)
        if (len_trim(only_suite) > 0 .and. testsuites(is)%name /= trim(only_suite)) cycle
        write(error_unit, fmt) "Testing:", testsuites(is)%name
        ! These suites share module state (HMAT_READY, the preconditioner, the mesh arrays, WaveDyn_mod globals, the QTF store),
        ! so they can't run in parallel.
        call run_testsuite(testsuites(is)%collect, error_unit, stat, &
                           parallel=(testsuites(is)%name /= "iterative_solvers" .and. testsuites(is)%name /= "image_term" &
                                     .and. testsuites(is)%name /= "generalized_modes" &
                                     .and. testsuites(is)%name /= "panel_integrals" &
                                     .and. testsuites(is)%name /= "first_order_state_serial" &
                                     .and. testsuites(is)%name /= "deep_water_switch" &
                                     .and. testsuites(is)%name /= "waterline_field" &
                                     .and. testsuites(is)%name /= "source_velocity" &
                                     .and. testsuites(is)%name /= "control_surface_mesh" &
                                     .and. testsuites(is)%name /= "field_velocity" &
                                     .and. testsuites(is)%name /= "qtf" &
                                     .and. testsuites(is)%name /= "qtf_potential" &
                                     .and. testsuites(is)%name /= "qtf_free_surface" &
                                     .and. testsuites(is)%name /= "partial_waves" &
                                     .and. testsuites(is)%name /= "qtf_direct" &
                                     .and. testsuites(is)%name /= "qtf_direct_fs" &
                                     .and. testsuites(is)%name /= "qtf_field_serial" &
                                     .and. testsuites(is)%name /= "qtf_direct_field" &
                                     .and. testsuites(is)%name /= "lid_wave_part" &
                                     .and. testsuites(is)%name /= "qtf_motion" &
                                     .and. testsuites(is)%name /= "dipole_input" &
                                     .and. testsuites(is)%name /= "dipole_solve" &
                                     .and. testsuites(is)%name /= "dipole_bodies" &
                                     .and. testsuites(is)%name /= "dipole_multi"))
    end do

    if (stat > 0) then
        write(error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
        error stop
    end if

end program unit_tester
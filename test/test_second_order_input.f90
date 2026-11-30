!> Unit tests for the optional SecondOrder.in reader and the second-order option validation.
module test_second_order_input
  use testdrive, only : new_unittest, unittest_type, error_type, check
  use IO, only : CreateDirectory
  use SecondOrderTypes, only : so_options, QTF_TERMS_QUADRATIC, QTF_TERMS_BODY, QTF_TERMS_FULL, QTF_B2_BODY, QTF_B2_CONTROL
  use SecondOrderInput, only : read_second_order_options, validate_second_order, resolve_velocity_default
  implicit none
  private

  public :: collect_second_order_input

  ! test-drive runs tests in parallel under OpenMP, so each test uses its own directory

contains

subroutine collect_second_order_input(testsuite)
  type(unittest_type), allocatable, intent(out) :: testsuite(:)

  testsuite = [ &
    new_unittest("absent_file_inactive", test_absent_file), &
    new_unittest("defaults_applied", test_defaults), &
    new_unittest("velocity_default_resolved", test_velocity_default), &
    new_unittest("all_keys_parsed", test_all_keys), &
    new_unittest("unknown_key_rejected", test_unknown_key), &
    new_unittest("bad_value_rejected", test_bad_value), &
    new_unittest("waterline_offset_positive", test_offset_positive), &
    new_unittest("far_tolerance_positive", test_far_tolerance_positive), &
    new_unittest("wl_z_tolerance_positive", test_wl_z_tolerance_positive), &
    new_unittest("validate_rejects", test_validate_rejects), &
    new_unittest("validate_accepts", test_validate_accepts), &
    new_unittest("control_keys_parse", test_control_keys), &
    new_unittest("control_defaults", test_control_defaults), &
    new_unittest("control_rejections", test_control_rejections), &
    new_unittest("qtf_keys", test_qtf_keys), &
    new_unittest("qtf_terms_body", test_qtf_terms_body), &
    new_unittest("qtf_terms_full_accepted", test_qtf_terms_full_accepted), &
    new_unittest("qtf_full_deep_water_stops", test_qtf_full_deep_water_stops), &
    new_unittest("qtf_fs_keys_ranges", test_qtf_fs_keys_ranges), &
    new_unittest("qtf_fs_keys_ignored_note", test_qtf_fs_keys_ignored_note), &
    new_unittest("qtf_b2_key", test_qtf_b2_key), &
    new_unittest("qtf_direct_key", test_qtf_direct_key), &
    new_unittest("qtf_direct_needs_body", test_qtf_direct_needs_body), &
    new_unittest("qtf_direct_full_accepted", test_qtf_direct_full_accepted), &
    new_unittest("qtf_direct_sum_accepted", test_qtf_direct_sum_accepted), &
    new_unittest("qtf_sum_indirect_accepted", test_qtf_sum_indirect_accepted), &
    new_unittest("qtf_sum_body_warns", test_qtf_sum_body_warns), &
    new_unittest("qtf_max_sw_negative", test_qtf_max_sw_negative), &
    new_unittest("field_deep_kh_default", test_field_deep_kh_default), &
    new_unittest("field_deep_kh_read", test_field_deep_kh_read), &
    new_unittest("field_deep_kh_negative_stops", test_field_deep_kh_negative_stops), &
    new_unittest("field_deep_draft_key", test_field_deep_draft_key), &
    new_unittest("field_deep_draft_negative_stops", test_field_deep_draft_negative_stops), &
    new_unittest("qtf_fs_circle_key", test_qtf_fs_circle_key), &
    new_unittest("qtf_fs_inner_key", test_qtf_fs_inner_key), &
    new_unittest("qtf_fs_defaults", test_qtf_fs_defaults), &
    new_unittest("qtf_fs_inner_source_rejections", test_qtf_fs_inner_source_rejections), &
    new_unittest("qtf_sum_full_deep_stops", test_qtf_sum_full_deep_stops), &
    new_unittest("qtf_edge_keys", test_qtf_edge_keys), &
    new_unittest("qtf_field_key", test_qtf_field_key), &
    new_unittest("qtf_motion_default_off", test_qtf_motion_default_off), &
    new_unittest("qtf_motion_needs_body", test_qtf_motion_needs_body), &
    new_unittest("qtf_motion_needs_qtf", test_qtf_motion_needs_qtf), &
    new_unittest("qtf_motion_bad_value", test_qtf_motion_bad_value), &
    new_unittest("qtf_motion_fixed_skips", test_qtf_motion_fixed_skips) &
    ]

end subroutine collect_second_order_input

subroutine test_absent_file(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_absent"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "absent file reported as an error: "//trim(msg))
  if (allocated(error)) return
  call check(error, .not. opts%active, "options active without a file")
  call remove_directory(root)
end subroutine test_absent_file

subroutine test_defaults(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_defaults"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%active, "options not active")
  if (allocated(error)) return
  call check(error, opts%mean_drift, 1, "mean_drift")
  if (allocated(error)) return
  call check(error, opts%n_azimuth, 360, "n_azimuth default")
  if (allocated(error)) return
  call check(error, opts%velocity_method, 0, "velocity_method not given")
  if (allocated(error)) return
  call check(error, opts%do_far .and. .not. opts%do_near, "drift_methods default is far field")
  call remove_directory(root)
end subroutine test_defaults

!> velocity_method not given: source, or differencing with ISOLV = 2 or IRSP = 1 (with a note where the hull velocity is
!> used); a given value is kept: an explicit source with IRSP = 1 still stops in validate_second_order, with ISOLV = 2 it runs.
subroutine test_velocity_default(error)
  type(error_type), allocatable, intent(out) :: error
  type(so_options) :: base, o
  character(len=200) :: note
  logical :: ok
  character(len=200) :: msg

  base%active = .true.; base%mean_drift = 1; base%do_far = .true.; base%do_near = .true.
  o = base
  call resolve_velocity_default(o, 1, 0, note)
  call check(error, o%velocity_method, 2, "default with ISOLV=1, IRSP=0")
  if (allocated(error)) return
  call check(error, len_trim(note) == 0, "unexpected note: "//trim(note))
  if (allocated(error)) return
  o = base
  call resolve_velocity_default(o, 1, 1, note)
  call check(error, o%velocity_method, 1, "default with IRSP=1")
  if (allocated(error)) return
  call check(error, index(note, "IRSP=1") > 0, "IRSP note: "//trim(note))
  if (allocated(error)) return
  call validate_second_order(o, 1, -1d0, 1, 1, .false., ok, msg)
  call check(error, ok, "resolved default rejected with IRSP=1: "//trim(msg))
  if (allocated(error)) return
  o = base
  call resolve_velocity_default(o, 2, 0, note)
  call check(error, o%velocity_method, 1, "default with ISOLV=2")
  if (allocated(error)) return
  call check(error, index(note, "ISOLV=2") > 0, "ISOLV note: "//trim(note))
  if (allocated(error)) return
  o = base; o%do_near = .false.
  call resolve_velocity_default(o, 1, 1, note)
  call check(error, len_trim(note) == 0, "note on a far-only run: "//trim(note))
  if (allocated(error)) return
  o = base; o%velocity_method = 2
  call resolve_velocity_default(o, 1, 1, note)
  call check(error, o%velocity_method, 2, "explicit source changed")
  if (allocated(error)) return
  call validate_second_order(o, 1, -1d0, 1, 1, .false., ok, msg)
  call check(error, .not. ok, "explicit source accepted with IRSP=1")
  if (allocated(error)) return
  o = base; o%velocity_method = 2
  call resolve_velocity_default(o, 2, 0, note)
  call check(error, o%velocity_method, 2, "explicit source changed with ISOLV=2")
  if (allocated(error)) return
  call check(error, len_trim(note) == 0, "note for an explicit source: "//trim(note))
  if (allocated(error)) return
  call validate_second_order(o, 1, -1d0, 2, 0, .false., ok, msg)
  call check(error, ok, "explicit source rejected with ISOLV=2: "//trim(msg))
  if (allocated(error)) return
  o = base; o%velocity_method = 1
  call resolve_velocity_default(o, 1, 0, note)
  call check(error, o%velocity_method, 1, "explicit differencing changed")
end subroutine test_velocity_default

subroutine test_all_keys(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_allkeys"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=60) :: &
    "! a comment line", &
    "wl_z_tolerance = 2.5d-6", &
    "write_terms = 2   ! trailing comment", &
    "far_tolerance = 1.0d-5", &
    "n_azimuth = 180", &
    "motion_state = fixed", &
    "waterline_offset = 0.02d0", &
    "waterline_method = field", &
    "moment_origin = moving", &
    "velocity_method = source", &
    "drift_methods = far near", &
    "mean_drift = 2"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%active, "active")
  call check(error, opts%mean_drift, 2, "mean_drift")
  call check(error, opts%do_far .and. opts%do_near, "drift_methods")
  call check(error, opts%velocity_method, 2, "velocity_method")
  call check(error, opts%waterline_method, 2, "waterline_method")
  call check(error, opts%moment_origin, 2, "moment_origin")
  call check(error, abs(opts%waterline_offset - 0.02d0) < 1d-15, "waterline_offset")
  call check(error, opts%motion_fixed, "motion_state")
  call check(error, opts%n_azimuth, 180, "n_azimuth")
  call check(error, abs(opts%far_tolerance - 1d-5) < 1d-17, "far_tolerance")
  call check(error, opts%write_terms, 2, "write_terms")
  call check(error, abs(opts%wl_z_tolerance - 2.5d-6) < 1d-18, "wl_z_tolerance")
  call remove_directory(root)
end subroutine test_all_keys

subroutine test_unknown_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_unknown"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_mehods = far"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, .not. ok, "unknown key accepted")
  if (allocated(error)) return
  call check(error, index(msg, "drift_mehods") > 0, "message does not name the key: "//trim(msg))
  call remove_directory(root)
end subroutine test_unknown_key

subroutine test_bad_value(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_badvalue"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "velocity_method = fast"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, .not. ok, "bad value accepted")
  if (allocated(error)) return
  call check(error, index(msg, "velocity_method") > 0, "message does not name the key: "//trim(msg))
  call remove_directory(root)
end subroutine test_bad_value

subroutine test_offset_positive(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_offset"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "waterline_offset = 0"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, .not. ok, "an offset of zero accepted")
  if (allocated(error)) return
  call check(error, index(msg, "waterline_offset") > 0, "message does not name the key: "//trim(msg))
  call remove_directory(root)
end subroutine test_offset_positive

subroutine test_far_tolerance_positive(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_ftol"
  character(len=*), parameter :: values(2) = [character(len=6) :: "0", "-1d-6"]
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: k

  do k = 1, 2
    call remove_directory(root)
    call make_directory(root)
    call write_input(root, [character(len=40) :: "mean_drift = 1", "far_tolerance = "//trim(values(k))])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, .not. ok, "far_tolerance = "//trim(values(k))//" accepted")
    if (allocated(error)) return
    call check(error, index(msg, "far_tolerance") > 0, "message does not name the key: "//trim(msg))
    if (allocated(error)) return
    call remove_directory(root)
  end do
end subroutine test_far_tolerance_positive

subroutine test_wl_z_tolerance_positive(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_wltol"
  character(len=*), parameter :: values(2) = [character(len=6) :: "0", "-1d-6"]
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: k

  do k = 1, 2
    call remove_directory(root)
    call make_directory(root)
    call write_input(root, [character(len=40) :: "mean_drift = 1", "wl_z_tolerance = "//trim(values(k))])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, .not. ok, "wl_z_tolerance = "//trim(values(k))//" accepted")
    if (allocated(error)) return
    call check(error, index(msg, "wl_z_tolerance") > 0, "message does not name the key: "//trim(msg))
    if (allocated(error)) return
    call remove_directory(root)
  end do
end subroutine test_wl_z_tolerance_positive

subroutine test_validate_rejects(error)
  type(error_type), allocatable, intent(out) :: error
  type(so_options) :: far, near, src
  logical :: ok
  character(len=200) :: msg

  far%active = .true.; far%mean_drift = 1; far%do_far = .true.
  near = far; near%do_near = .true.
  src = far; src%velocity_method = 2

  call validate_second_order(far, 2, -1d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, "isol=2 accepted")
  if (allocated(error)) return
  call check(error, index(msg, "ISOL") > 0, "isol message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(far, 1, 600d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, "h=600 accepted")
  if (allocated(error)) return
  call check(error, index(msg, "H<0") > 0, "depth message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(near, 1, -1d0, 1, 0, .true., ok, msg)
  call check(error, .not. ok, "near field with generalized modes accepted")
  if (allocated(error)) return
  call check(error, index(msg, "gen_mod") > 0, "generalized-mode message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(src, 1, -1d0, 2, 0, .false., ok, msg)
  call check(error, ok, "source velocity with GMRES rejected: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(src, 1, -1d0, 1, 1, .false., ok, msg)
  call check(error, .not. ok, "source velocity with irregular frequency removal accepted")
  if (allocated(error)) return
  call check(error, index(msg, "IRSP") > 0, "irsp message: "//trim(msg))
  if (allocated(error)) return

  ! qtf_direct = 1 with IRSP = 1 is accepted since Phase 7a Task 3b (test_qtf_direct, direct_irr_accepted)
end subroutine test_validate_rejects

subroutine test_validate_accepts(error)
  type(error_type), allocatable, intent(out) :: error
  type(so_options) :: far, near
  logical :: ok
  character(len=200) :: msg

  far%active = .true.; far%mean_drift = 1; far%do_far = .true.
  near = far; near%do_near = .true.

  call validate_second_order(near, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, ok, "infinite depth rejected: "//trim(msg))
  if (allocated(error)) return
  call validate_second_order(near, 1, 70d0, 1, 0, .false., ok, msg)
  call check(error, ok, "h=70 rejected: "//trim(msg))
  if (allocated(error)) return
  call validate_second_order(far, 1, 70d0, 1, 0, .true., ok, msg)
  call check(error, ok, "far field with generalized modes rejected: "//trim(msg))
end subroutine test_validate_accepts

subroutine test_control_keys(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_ctrlkeys"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: &
    "mean_drift = 1", &
    "drift_methods = far control", &
    "cs_velocity = source", &
    "cs_shape = box", &
    "cs_margin = 12.5", &
    "cs_fd_step = 0.05"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%do_control .and. opts%do_far .and. .not. opts%do_near, "drift_methods")
  if (allocated(error)) return
  call check(error, opts%cs_velocity, 2, "cs_velocity")
  if (allocated(error)) return
  call check(error, opts%cs_shape, 2, "cs_shape")
  if (allocated(error)) return
  call check(error, abs(opts%cs_margin - 12.5d0) < 1d-12, "cs_margin")
  if (allocated(error)) return
  call check(error, abs(opts%cs_fd_step - 0.05d0) < 1d-12, "cs_fd_step")
  call remove_directory(root)
end subroutine test_control_keys

subroutine test_control_defaults(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_ctrldef"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = control"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%do_control .and. .not. opts%do_far .and. .not. opts%do_near, "control alone")
  if (allocated(error)) return
  call check(error, opts%cs_velocity, 1, "cs_velocity default")
  if (allocated(error)) return
  call check(error, opts%cs_shape, 1, "cs_shape default")
  if (allocated(error)) return
  call check(error, opts%cs_margin == 0d0, "cs_margin default")
  if (allocated(error)) return
  call check(error, opts%cs_bottom_margin == 0d0, "cs_bottom_margin default")
  if (allocated(error)) return
  call check(error, opts%cs_panel_size == 0d0, "cs_panel_size default")
  if (allocated(error)) return
  call check(error, opts%cs_fs_rows, 0, "cs_fs_rows default")
  if (allocated(error)) return
  call check(error, opts%cs_fd_step == 0.02d0, "cs_fd_step default")
  call remove_directory(root)
end subroutine test_control_defaults

subroutine test_control_rejections(error)
  type(error_type), allocatable, intent(out) :: error
  type(so_options) :: ctl, src, bad
  logical :: ok
  character(len=200) :: msg

  ctl%active = .true.; ctl%mean_drift = 1; ctl%do_control = .true.
  src = ctl; src%cs_velocity = 2

  call validate_second_order(ctl, 1, -1d0, 1, 0, .true., ok, msg)
  call check(error, .not. ok, "control with generalized modes accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "drift_methods = control cannot be used with generalized modes.", &
    "generalized-mode message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(src, 1, -1d0, 2, 0, .false., ok, msg)
  call check(error, .not. ok, "cs_velocity source with GMRES accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "cs_velocity = source needs the direct solver (ISOLV=1) in ControlFile.in.", &
    "isolv message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(src, 1, -1d0, 1, 1, .false., ok, msg)
  call check(error, .not. ok, "cs_velocity source with IRSP accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "cs_velocity = source cannot be used with irregular frequency removal (IRSP=1) in ControlFile.in.", &
    "irsp message: "//trim(msg))
  if (allocated(error)) return

  bad = ctl; bad%cs_margin = -1d0
  call expect_reject(error, bad, "cs_margin"); if (allocated(error)) return
  bad = ctl; bad%cs_bottom_margin = -1d0
  call expect_reject(error, bad, "cs_bottom_margin"); if (allocated(error)) return
  bad = ctl; bad%cs_panel_size = -1d0
  call expect_reject(error, bad, "cs_panel_size"); if (allocated(error)) return
  bad = ctl; bad%cs_fd_step = 0d0
  call expect_reject(error, bad, "cs_fd_step"); if (allocated(error)) return
  bad = ctl; bad%cs_fd_step = 0.6d0
  call expect_reject(error, bad, "cs_fd_step"); if (allocated(error)) return
  bad = ctl; bad%cs_fs_rows = -1
  call expect_reject(error, bad, "cs_fs_rows"); if (allocated(error)) return

  bad = ctl; bad%cs_fd_step = 0.5d0
  call validate_second_order(bad, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, ok, "cs_fd_step = 0.5 rejected: "//trim(msg))
end subroutine test_control_rejections

subroutine expect_reject(error, opts, key)
  type(error_type), allocatable, intent(out) :: error
  type(so_options), intent(in) :: opts
  character(len=*), intent(in) :: key
  logical :: ok
  character(len=200) :: msg

  call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, key//" out of range accepted")
  if (allocated(error)) return
  call check(error, index(msg, key) > 0, "message does not name "//key//": "//trim(msg))
end subroutine expect_reject

subroutine make_directory(root)
  character(len=*), intent(in) :: root
  logical :: success

  call CreateDirectory(root, success)
  if (.not. success) error stop "could not create test directory"
end subroutine make_directory

subroutine write_input(root, lines)
  character(len=*), intent(in) :: root, lines(:)
  integer :: unit, i

  open(newunit=unit, file=root//"/SecondOrder.in", status="replace")
  do i = 1, size(lines)
    write(unit, '(a)') trim(lines(i))
  end do
  close(unit)
end subroutine write_input

subroutine remove_directory(root)
  character(len=*), intent(in) :: root
  character(len=32) :: os_name
  integer :: estat

  call get_environment_variable("OS", os_name)
  if (trim(os_name) == "Windows_NT") then
    call execute_command_line("if exist "//root//" rmdir /s /q "//root, exitstat=estat)
  else
    call execute_command_line("rm -rf "//root, exitstat=estat)
  end if
end subroutine remove_directory

subroutine test_qtf_keys(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf"
  type(so_options) :: opts, far_only
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 3", &
                          "qtf_terms = quadratic", "qtf_max_dw = 0.3"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf, 3, "qtf")
  if (allocated(error)) return
  call check(error, abs(opts%qtf_max_dw - 0.3d0) < 1d-12, "qtf_max_dw")
  if (allocated(error)) return
  call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, ok, "qtf with near rejected: "//trim(msg))
  if (allocated(error)) return

  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 4"], &
                           "qtf must be 0, 1, 2 or 3 in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_max_dw = -1"], &
                           "qtf_max_dw must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 0", "qtf = 1"], "qtf needs mean_drift = 1 or 2.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf_terms = all"], &
                           'Invalid value "all" for key "qtf_terms" in SecondOrder.in.')
  if (allocated(error)) return

  far_only%active = .true.; far_only%mean_drift = 1; far_only%do_far = .true.; far_only%qtf = 1
  call validate_second_order(far_only, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, "qtf without near accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "qtf needs drift_methods to include near.", "near message: "//trim(msg))
  call remove_directory(root)
end subroutine test_qtf_keys

!> qtf_field is 0 (default) or 1, and 1 needs a QTF.
subroutine test_qtf_field_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_field"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 3"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_field, 0, "qtf_field default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 3", "qtf_field = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_field, 1, "qtf_field")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 3", "qtf_field = 2"], &
                           "qtf_field must be 0 or 1 in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 0", "qtf_field = 1"], &
                           "qtf_field needs qtf = 1, 2 or 3 in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_qtf_field_key

!> qtf_terms = body is read with qtf = 1, 2 (the indirect sum, Phase 6b) and 3; quadratic is the default.
subroutine test_qtf_terms_body(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_body"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: q

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_terms, QTF_TERMS_QUADRATIC, "qtf_terms default")
  if (allocated(error)) return
  do q = 1, 3
    write (msg, '(a,I0)') "qtf = ", q
    call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", trim(msg), &
                            "qtf_terms = body"])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, ok, "qtf_terms = body rejected: "//trim(msg))
    if (allocated(error)) return
    call check(error, opts%qtf_terms, QTF_TERMS_BODY, "qtf_terms = body")
    if (allocated(error)) return
    call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
    call check(error, ok, "qtf_terms = body not validated: "//trim(msg))
    if (allocated(error)) return
  end do
  call remove_directory(root)
end subroutine test_qtf_terms_body

!> qtf_terms = full is read with qtf = 1 and 3 and validated in finite depth; the free-surface keys keep their defaults
subroutine test_qtf_terms_full_accepted(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_full"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: q

  call remove_directory(root)
  call make_directory(root)
  do q = 1, 3, 2
    write (msg, '(a,I0)') "qtf = ", q
    call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", trim(msg), &
                            "qtf_terms = full"])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, ok, "qtf_terms = full rejected: "//trim(msg))
    if (allocated(error)) return
    call check(error, opts%qtf_terms, QTF_TERMS_FULL, "qtf_terms = full")
    if (allocated(error)) return
    call check(error, opts%qtf_fs_radius == 0d0 .and. opts%qtf_fs_rows == 0 .and. opts%qtf_fs_modes == 0 .and. &
               opts%qtf_fs_evanescent == 0 .and. opts%qtf_fs_panel == 0d0 .and. .not. opts%qtf_fs_given, "free-surface key defaults")
    if (allocated(error)) return
    call validate_second_order(opts, 1, 100d0, 1, 0, .false., ok, msg)
    call check(error, ok, "qtf_terms = full not validated: "//trim(msg))
    if (allocated(error)) return
  end do
  call remove_directory(root)
end subroutine test_qtf_terms_full_accepted

!> qtf_terms = full with H < 0 stops in the validation, with the message of the plan
subroutine test_qtf_full_deep_water_stops(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_full_deep"
  type(so_options) :: opts
  logical :: ok
  character(len=300) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", "qtf_terms = full"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, "deep water accepted with qtf_terms = full")
  if (allocated(error)) return
  call check(error, trim(msg) == "qtf_terms = full needs a finite water depth (the outer free-surface integral uses the "// &
             "finite-depth modes); set a large finite depth instead.", "message: "//trim(msg))
  call remove_directory(root)
end subroutine test_qtf_full_deep_water_stops

!> The free-surface keys are read with their values and marked as given; negative values stop
subroutine test_qtf_fs_keys_ranges(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_fs"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  character(len=40), parameter :: base(3) = [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = full"]

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: base, "qtf_fs_radius = 12.5", "qtf_fs_rows = 20", "qtf_fs_modes = 16", &
                          "qtf_fs_evanescent = 4", "qtf_fs_panel = 1.5"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "keys rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_radius == 12.5d0 .and. opts%qtf_fs_rows == 20 .and. opts%qtf_fs_modes == 16 .and. &
             opts%qtf_fs_evanescent == 4 .and. opts%qtf_fs_panel == 1.5d0 .and. opts%qtf_fs_given, "key values")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_radius = -1"], &
                           "qtf_fs_radius must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_rows = -1"], &
                           "qtf_fs_rows must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_panel = -0.5"], &
                           "qtf_fs_panel must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_modes = -2"], &
                           "qtf_fs_modes must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_evanescent = -1"], &
                           "qtf_fs_evanescent must not be negative in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: base, "qtf_fs_modes = many"], &
                           'Invalid value "many" for key "qtf_fs_modes" in SecondOrder.in.')
  call remove_directory(root)
end subroutine test_qtf_fs_keys_ranges

!> The keys are marked as given also without qtf_terms = full (here with body); the driver then notes in the log that they
!> are ignored, as for qtf_b2. Not given: no note.
subroutine test_qtf_fs_keys_ignored_note(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_fs_note"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", "qtf_fs_modes = 12"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_given .and. opts%qtf_terms == QTF_TERMS_BODY .and. opts%qtf_fs_modes == 12, &
             "given with body: ignored, marked for the note")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok .and. .not. opts%qtf_fs_given, "not given: no note")
  call remove_directory(root)
end subroutine test_qtf_fs_keys_ignored_note

!> qtf_direct is 0 by default, reads 0 and 1, and rejects other values
subroutine test_qtf_direct_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_direct"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_direct, 0, "qtf_direct default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 3", "qtf_terms = body", "qtf_direct = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_direct = 1 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_direct, 1, "qtf_direct = 1")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", "qtf_direct = 0"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_direct = 0 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_direct, 0, "qtf_direct = 0")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_direct = 2"], "qtf_direct must be 0 or 1 in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_qtf_direct_key

!> qtf_direct = 1 needs qtf_terms = body or full (the free-surface forcing since Phase 7b) and qtf = 1, 2 or 3
subroutine test_qtf_direct_needs_body(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_direct_body"
  character(len=*), parameter :: msg_body = "qtf_direct = 1 needs qtf_terms = body or full in SecondOrder.in."

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_direct = 1"], &
                           msg_body)
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = quadratic", &
                                         "qtf_direct = 1"], &
                           msg_body)
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 0", "qtf_terms = body", &
                                         "qtf_direct = 1"], &
                           "qtf_direct = 1 needs qtf = 1, 2 or 3 in SecondOrder.in.")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 2", "qtf_terms = quadratic", &
                                         "qtf_direct = 1"], &
                           msg_body)
  call remove_directory(root)
end subroutine test_qtf_direct_needs_body

!> qtf_direct = 1 with qtf_terms = full is accepted (Phase 7b: the direct solve has the free-surface forcing), for the
!> difference QTF alone and with the sum QTF
subroutine test_qtf_direct_full_accepted(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_direct_full"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: q

  call remove_directory(root)
  call make_directory(root)
  do q = 1, 3, 2
    call write_input(root, [character(len=40) :: "mean_drift = 1", merge("qtf = 1", "qtf = 3", q == 1), &
                            "qtf_terms = full", "qtf_direct = 1"])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, ok, "qtf_direct = 1 with qtf_terms = full rejected: "//trim(msg))
    if (allocated(error)) exit
    call check(error, opts%qtf_direct == 1 .and. opts%qtf_terms == QTF_TERMS_FULL, "qtf_direct or qtf_terms not read")
    if (allocated(error)) exit
  end do
  call remove_directory(root)
end subroutine test_qtf_direct_full_accepted

!> qtf_b2 is control by default, reads body and control, and rejects other values
subroutine test_qtf_b2_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_b2"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_b2, QTF_B2_CONTROL, "qtf_b2 default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body", "qtf_b2 = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_b2 = body rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_b2, QTF_B2_BODY, "qtf_b2 = body")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body", "QTF_B2 = Control"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_b2 = control rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_b2, QTF_B2_CONTROL, "qtf_b2 = control")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_b2 = hull"], 'Invalid value "hull" for key "qtf_b2" in SecondOrder.in.')
  call remove_directory(root)
end subroutine test_qtf_b2_key

!> qtf_edge_weights is off by default and reads on and off; qtf_edge_angle is 45 by default and must lie in (0, 180). Each
!> key, and qtf_b2, is marked as given, for the note in the log when it has no effect
subroutine test_qtf_edge_keys(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_edge"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, .not. opts%qtf_edge_weights .and. opts%qtf_edge_angle == 45d0 .and. .not. opts%qtf_edge_given &
             .and. .not. opts%qtf_b2_given, "defaults: off, 45 degrees, not given")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body", "QTF_Edge_Weights = Off", "qtf_edge_angle = 30", "qtf_b2 = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_edge_weights = off rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, .not. opts%qtf_edge_weights .and. opts%qtf_edge_angle == 30d0 .and. opts%qtf_edge_given &
             .and. opts%qtf_b2_given, "off, 30 degrees, given")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 1", &
                          "qtf_terms = body", "qtf_edge_weights = on"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok .and. opts%qtf_edge_weights, "qtf_edge_weights = on")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_edge_weights = yes"], &
                           'Invalid value "yes" for key "qtf_edge_weights" in SecondOrder.in.')
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_edge_angle = 0"], &
                           'qtf_edge_angle must be between 0 and 180 degrees in SecondOrder.in.')
  call remove_directory(root)
end subroutine test_qtf_edge_keys

!> Phase 7c-2: qtf = 2 with qtf_direct = 1 is accepted with qtf_terms = body and full; qtf_max_sw is read
subroutine test_qtf_direct_sum_accepted(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_direct_sum"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  character(len=8) :: terms(2) = [character(len=8) :: "body", "full"]
  integer :: it

  call remove_directory(root)
  call make_directory(root)
  do it = 1, 2
    call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 2", "qtf_terms = "//trim(terms(it)), &
                            "qtf_direct = 1", "qtf_max_sw = 2.5"])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, ok, "qtf = 2 with qtf_direct = 1 rejected ("//trim(terms(it))//"): "//trim(msg))
    if (allocated(error)) exit
    call check(error, opts%qtf == 2 .and. opts%qtf_direct == 1, "qtf or qtf_direct not read")
    if (allocated(error)) exit
    call check(error, opts%qtf_max_sw == 2.5d0, "qtf_max_sw not read")
    if (allocated(error)) exit
  end do
  call remove_directory(root)
end subroutine test_qtf_direct_sum_accepted

!> Phase 6b: qtf = 2 and 3 with qtf_terms = body or full and qtf_direct = 0 are accepted (the indirect sum-frequency QTF)
subroutine test_qtf_sum_indirect_accepted(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_sum_indirect"
  character(len=8), parameter :: terms(2) = [character(len=8) :: "body", "full"]
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: q, t

  call remove_directory(root)
  call make_directory(root)
  do q = 2, 3
    do t = 1, 2
      call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = "//char(48 + q), &
                              "qtf_terms = "//trim(terms(t)), "qtf_direct = 0"])
      call read_second_order_options(root, opts, ok, msg)
      call check(error, ok, "qtf = "//char(48 + q)//", "//trim(terms(t))//", qtf_direct = 0 rejected: "//trim(msg))
      if (allocated(error)) exit
      call check(error, opts%qtf == q .and. opts%qtf_direct == 0, "values kept")
      if (allocated(error)) exit
    end do
    if (allocated(error)) exit
  end do
  call remove_directory(root)
end subroutine test_qtf_sum_indirect_accepted

!> qtf = 2 with qtf_terms = body is accepted at reading and at validation, with and without qtf_direct. The log warning of
!> qtf_init that the free-surface integral is left out (sum_warnings) goes to the standard output, which a unit test cannot
!> read; test_qtf_sum_indirect_list_body in test_qtf runs that path
subroutine test_qtf_sum_body_warns(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_sum_body"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 2", &
                          "qtf_terms = body", "qtf_direct = 0"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf = 2, body, qtf_direct = 0 rejected: "//trim(msg))
  if (allocated(error)) return
  call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
  call check(error, ok, "validation stopped qtf = 2, body: "//trim(msg))
  call remove_directory(root)
end subroutine test_qtf_sum_body_warns

!> qtf = 2 with qtf_terms = full needs a finite depth as the difference QTF does, with qtf_direct = 1 and 0 (Phase 6b)
subroutine test_qtf_sum_full_deep_stops(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_sum_full_deep"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg
  integer :: d

  call remove_directory(root)
  call make_directory(root)
  do d = 1, 0, -1
    call write_input(root, [character(len=40) :: "mean_drift = 1", "drift_methods = far near", "qtf = 2", &
                            "qtf_terms = full", "qtf_direct = "//char(48 + d)])
    call read_second_order_options(root, opts, ok, msg)
    call check(error, ok, "qtf = 2, full, qtf_direct rejected at reading: "//trim(msg))
    if (allocated(error)) return
    call validate_second_order(opts, 1, -1d0, 1, 0, .false., ok, msg)
    call check(error, .not. ok, "deep water accepted with qtf = 2, full")
    if (allocated(error)) return
    call check(error, index(msg, "qtf_terms = full needs a finite water depth") == 1, "message: "//trim(msg))
    if (allocated(error)) return
    call validate_second_order(opts, 1, 20d0, 1, 0, .false., ok, msg)
    call check(error, ok, "finite depth rejected: "//trim(msg))
  end do
  call remove_directory(root)
end subroutine test_qtf_sum_full_deep_stops

!> qtf_max_sw is 0 by default and must not be negative
subroutine test_qtf_max_sw_negative(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_max_sw"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok .and. opts%qtf_max_sw == 0d0, "qtf_max_sw default")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 2", "qtf_max_sw = -1"], &
                           "qtf_max_sw must not be negative in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_qtf_max_sw_negative

!> field_deep_kh: absent key gives 10 (deep-water field rows from k0 h = 10)
subroutine test_field_deep_kh_default(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_field_deep_default"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_kh == 10d0, "field_deep_kh default")
  call remove_directory(root)
end subroutine test_field_deep_kh_default

!> field_deep_kh is read with its value, 0 included (0 = off)
subroutine test_field_deep_kh_read(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_field_deep_read"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_kh = 0"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "0 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_kh == 0d0, "field_deep_kh = 0")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_kh = 12.5"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "12.5 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_kh == 12.5d0, "field_deep_kh = 12.5")
  call remove_directory(root)
end subroutine test_field_deep_kh_read

!> A negative field_deep_kh stops with the message of the plan
subroutine test_field_deep_kh_negative_stops(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_field_deep_neg"

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_kh = -1"], &
                           "field_deep_kh must not be negative in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_field_deep_kh_negative_stops

!> field_deep_draft (the depth guard of the deep-water field rows): absent gives 10 (drafts), the key is read with its value,
!> 0 included (0 = no guard)
subroutine test_field_deep_draft_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_field_deep_draft"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_draft == 10d0, "field_deep_draft default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_draft = 0"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "0 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_draft == 0d0, "field_deep_draft = 0")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_draft = 7.5"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "7.5 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%field_deep_draft == 7.5d0, "field_deep_draft = 7.5")
  call remove_directory(root)
end subroutine test_field_deep_draft_key

!> A negative field_deep_draft stops with its message
subroutine test_field_deep_draft_negative_stops(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_field_deep_draft_neg"

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "field_deep_draft = -1"], &
                           "field_deep_draft must not be negative in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_field_deep_draft_negative_stops

!> qtf_fs_circle (item 3 of the field-pass speed-ups): absent gives panels (2, the partial waves from the hull
!> integral; the default since the accuracy gate), samples gives 1 (the circle samples and their fit),
!> any other word stops with the invalid-value message
subroutine test_qtf_fs_circle_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_fs_circle"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_circle, 2, "qtf_fs_circle default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_circle = panels"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "panels rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_circle, 2, "qtf_fs_circle = panels")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_circle = samples"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "samples rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_circle, 1, "qtf_fs_circle = samples")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_circle = graf"], &
                           'Invalid value "graf" for key "qtf_fs_circle" in SecondOrder.in.')
  call remove_directory(root)
end subroutine test_qtf_fs_circle_key

!> The defaults after the accuracy gate (additional-validation:validation-runs/fs-speedups/gate/G1_table.md), read from an input without either
!> key: qtf_fs_circle = panels (2, passed) and qtf_fs_inner = stencil (1, failed on the hull mesh and stays off)
subroutine test_qtf_fs_defaults(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_fs_defaults"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_circle, 2, "default qtf_fs_circle is not panels")
  if (allocated(error)) return
  call check(error, opts%qtf_fs_inner, 1, "default qtf_fs_inner is not stencil")
  call remove_directory(root)
end subroutine test_qtf_fs_defaults

!> qtf_fs_inner (item 2 of the field-pass speed-ups): absent gives stencil (1, the 5-point stencil with phi_zz), source
!> gives 2 (the source route without phi_zz), any other word stops with the invalid-value message
subroutine test_qtf_fs_inner_key(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_fs_inner"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_inner, 1, "qtf_fs_inner default")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_inner = source"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "source rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_inner, 2, "qtf_fs_inner = source")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_inner = stencil"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "stencil rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_fs_inner, 1, "qtf_fs_inner = stencil")
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_fs_inner = green"], &
                           'Invalid value "green" for key "qtf_fs_inner" in SecondOrder.in.')
  call remove_directory(root)
end subroutine test_qtf_fs_inner_key

!> qtf_fs_inner = source (with qtf_terms = full and qtf >= 1) stops as velocity_method and cs_velocity = source do: on the
!> iterative solver (ISOLV = 2) and on irregular frequency removal (IRSP = 1), whose lid the hull-only source operator does
!> not have; and with qtf_direct = 1, whose free-surface source needs phi_zz at the inner points. The stencil route takes
!> all three; the source route without the full terms is not checked (the key is ignored there).
subroutine test_qtf_fs_inner_source_rejections(error)
  type(error_type), allocatable, intent(out) :: error
  type(so_options) :: fs, src
  logical :: ok
  character(len=200) :: msg

  fs%active = .true.; fs%mean_drift = 1; fs%do_near = .true.; fs%qtf = 1; fs%qtf_terms = QTF_TERMS_FULL
  src = fs; src%qtf_fs_inner = 2

  call validate_second_order(src, 1, 20d0, 2, 0, .false., ok, msg)
  call check(error, .not. ok, "qtf_fs_inner source with GMRES accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "qtf_fs_inner = source needs the direct solver (ISOLV=1) in ControlFile.in.", &
    "isolv message: "//trim(msg))
  if (allocated(error)) return

  call validate_second_order(src, 1, 20d0, 1, 1, .false., ok, msg)
  call check(error, .not. ok, "qtf_fs_inner source with IRSP accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "qtf_fs_inner = source cannot be used with irregular frequency removal (IRSP=1) in "// &
    "ControlFile.in.", "irsp message: "//trim(msg))
  if (allocated(error)) return

  src%qtf_direct = 1
  call validate_second_order(src, 1, 20d0, 1, 0, .false., ok, msg)
  call check(error, .not. ok, "qtf_fs_inner source with qtf_direct = 1 accepted")
  if (allocated(error)) return
  call check(error, trim(msg) == "qtf_fs_inner = source cannot be used with qtf_direct = 1 (the direct solve needs phi_zz "// &
    "at the inner points); use qtf_fs_inner = stencil.", "direct message: "//trim(msg))
  if (allocated(error)) return

  ! The stencil route takes all three
  fs%qtf_direct = 1
  call validate_second_order(fs, 1, 20d0, 2, 1, .false., ok, msg)
  call check(error, ok, "the stencil route is refused: "//trim(msg))
end subroutine test_qtf_fs_inner_source_rejections

subroutine expect_read_message(error, root, lines, expected)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), intent(in) :: root, lines(:), expected
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call write_input(root, lines)
  call read_second_order_options(root, opts, ok, msg)
  call check(error, .not. ok, "accepted: "//expected)
  if (allocated(error)) return
  call check(error, trim(msg) == expected, "message: "//trim(msg))
end subroutine expect_read_message

!> Phase 6c: qtf_motion is 0 by default and changes no other option; 1 is read with qtf_terms = body or full
subroutine test_qtf_motion_default_off(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_motion_default"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "read failed: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_motion, 0, "qtf_motion default")
  if (allocated(error)) return
  call check(error, opts%qtf == 1 .and. opts%qtf_terms == QTF_TERMS_BODY .and. opts%qtf_direct == 0 .and. &
                    .not. opts%motion_fixed, "another option changed")
  if (allocated(error)) return
  call write_input(root, [character(len=40) :: "mean_drift = 1", "qtf = 3", "qtf_terms = full", "qtf_motion = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "qtf_motion = 1 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_motion, 1, "qtf_motion = 1")
  call remove_directory(root)
end subroutine test_qtf_motion_default_off

!> qtf_motion = 1 needs qtf_terms = body or full
subroutine test_qtf_motion_needs_body(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_motion_body"
  character(len=*), parameter :: msg_body = "qtf_motion = 1 needs qtf_terms = body or full in SecondOrder.in."

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = quadratic", &
                                         "qtf_motion = 1"], msg_body)
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 2", "qtf_motion = 1"], msg_body)
  call remove_directory(root)
end subroutine test_qtf_motion_needs_body

!> qtf_motion = 1 needs qtf = 1, 2 or 3
subroutine test_qtf_motion_needs_qtf(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_motion_qtf"

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 0", "qtf_terms = body", &
                                         "qtf_motion = 1"], "qtf_motion = 1 needs qtf = 1, 2 or 3 in SecondOrder.in.")
  call remove_directory(root)
end subroutine test_qtf_motion_needs_qtf

!> qtf_motion other than 0 and 1 is rejected
subroutine test_qtf_motion_bad_value(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_motion_bad"
  character(len=*), parameter :: msg_bad = "qtf_motion must be 0 or 1 in SecondOrder.in."

  call remove_directory(root)
  call make_directory(root)
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_motion = 2"], msg_bad)
  if (allocated(error)) return
  call expect_read_message(error, root, [character(len=40) :: "mean_drift = 1", "qtf = 1", "qtf_terms = body", &
                                         "qtf_motion = -1"], msg_bad)
  call remove_directory(root)
end subroutine test_qtf_motion_bad_value

!> motion_state = fixed with qtf_motion = 1 is accepted; the log note that no motion is computed goes to the standard
!> output, which a unit test cannot read
subroutine test_qtf_motion_fixed_skips(error)
  type(error_type), allocatable, intent(out) :: error
  character(len=*), parameter :: root = "hams_test_so_qtf_motion_fixed"
  type(so_options) :: opts
  logical :: ok
  character(len=200) :: msg

  call remove_directory(root)
  call make_directory(root)
  call write_input(root, [character(len=40) :: "mean_drift = 1", "motion_state = fixed", "qtf = 1", "qtf_terms = body", &
                          "qtf_motion = 1"])
  call read_second_order_options(root, opts, ok, msg)
  call check(error, ok, "fixed body with qtf_motion = 1 rejected: "//trim(msg))
  if (allocated(error)) return
  call check(error, opts%qtf_motion == 1 .and. opts%motion_fixed, "values not kept")
  call remove_directory(root)
end subroutine test_qtf_motion_fixed_skips

end module test_second_order_input

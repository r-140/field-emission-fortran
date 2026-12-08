program test_tip_geometry
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip, valid_tip, tip_arc_length, surface_point
    implicit none

    real(real64), parameter :: height_m = 100.0e-9_real64
    real(real64), parameter :: radius_m = 20.0e-9_real64
    real(real64), parameter :: angle = atan(1.0_real64)
    real(real64), parameter :: join_s_m = radius_m * angle
    real(real64), parameter :: step_m = radius_m * 1.0e-5_real64
    real(real64), parameter :: position_tolerance_m = 1.0e-18_real64
    real(real64), parameter :: expected_base_radius_m = height_m + radius_m * (sqrt(2.0_real64) - 1.0_real64)
    type(rounded_tip) :: tip
    real(real64) :: apex(2), left(2), join(2), right(2), base(2), normal(2)
    real(real64) :: cap_tangent(2), cone_tangent(2)

    tip = rounded_tip(height_m, radius_m, angle)
    if (.not. valid_tip(tip)) error stop 'Expected a valid rounded tip.'
    if (valid_tip(rounded_tip(height_m, radius_m, 0.0_real64))) error stop 'Zero angle should be invalid.'
    if (valid_tip(rounded_tip(1.0e-9_real64, radius_m, angle))) error stop 'Cap should not cross the cathode.'

    call surface_point(tip, 0.0_real64, apex(1), apex(2), normal(1), normal(2))
    if (maxval(abs(apex - [0.0_real64, height_m])) > position_tolerance_m) error stop 'Incorrect apex position.'
    if (maxval(abs(normal - [0.0_real64, 1.0_real64])) > 1.0e-12_real64) error stop 'Incorrect apex normal.'

    call surface_point(tip, join_s_m - step_m, left(1), left(2), normal(1), normal(2))
    call surface_point(tip, join_s_m, join(1), join(2), normal(1), normal(2))
    call surface_point(tip, join_s_m + step_m, right(1), right(2), normal(1), normal(2))
    cap_tangent = (join - left) / step_m
    cone_tangent = (right - join) / step_m
    if (norm2(cap_tangent - cone_tangent) > 1.0e-5_real64) error stop 'Cap and cone must have the same tangent.'
    if (abs(dot_product(cone_tangent, normal)) > 1.0e-8_real64) error stop 'Normal must be perpendicular.'
    if (abs(norm2(normal) - 1.0_real64) > 1.0e-12_real64) error stop 'Expected a unit normal.'

    call surface_point(tip, tip_arc_length(tip), base(1), base(2), normal(1), normal(2))
    if (maxval(abs(base - [expected_base_radius_m, 0.0_real64])) > position_tolerance_m) &
        error stop 'Incorrect base position.'

    print '(a)', 'Rounded tip geometry checks passed.'
end program test_tip_geometry

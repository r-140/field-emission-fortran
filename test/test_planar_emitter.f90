program test_planar_emitter
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use emission, only: log_current_density
    implicit none

    real(real64), parameter :: work_function_ev = 4.5_real64
    real(real64), parameter :: fields_v_m(*) = &
        [1.0e9_real64, 2.0e9_real64, 3.0e9_real64, 4.0e9_real64, 5.0e9_real64]
    real(real64), parameter :: expected_slope = -6.830890e9_real64 * work_function_ev**1.5_real64
    real(real64), parameter :: expected_log10_j = 3.049234787201592_real64
    real(real64), parameter :: tolerance = 1.0e-12_real64
    integer, parameter :: n = size(fields_v_m)
    real(real64) :: log_j(n), inverse_field(n), fn_ordinate(n), slopes(n - 1)
    real(real64) :: relative_slope_error

    log_j = log_current_density(fields_v_m, work_function_ev)
    if (.not. all(ieee_is_finite(log_j))) error stop 'Expected finite log current densities.'
    if (any(log_j(2:n) <= log_j(1:n-1))) error stop 'Current density must increase with field.'

    ! Use ln(J) directly to avoid reconstructing J before taking its logarithm.
    inverse_field = 1.0_real64 / fields_v_m
    fn_ordinate = log_j - 2.0_real64 * log(fields_v_m)
    slopes = (fn_ordinate(2:n) - fn_ordinate(1:n-1)) / &
        (inverse_field(2:n) - inverse_field(1:n-1))

    relative_slope_error = maxval(abs(slopes / expected_slope - 1.0_real64))
    if (relative_slope_error > tolerance) error stop 'Unexpected Fowler-Nordheim slope.'
    if (abs(log_j(3) / log(10.0_real64) - expected_log10_j) > tolerance) &
        error stop 'Unexpected current density at 3 GV/m.'

    print '(a,es14.6)', 'Expected Fowler-Nordheim slope (V/m): ', expected_slope
    print '(a,es14.6)', 'Maximum relative slope error: ', relative_slope_error
    print '(a)', 'Planar emitter checks passed.'
end program test_planar_emitter

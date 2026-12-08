program test_triangular_barrier
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use emission, only: log_current_density
    implicit none

    real(real64), parameter :: electron_mass_kg = 9.1093837139e-31_real64
    real(real64), parameter :: elementary_charge_c = 1.602176634e-19_real64
    real(real64), parameter :: planck_constant_j_s = 6.62607015e-34_real64
    real(real64), parameter :: hbar_j_s = planck_constant_j_s / (2.0_real64 * acos(-1.0_real64))
    real(real64), parameter :: fn_a = 1.541434e-6_real64
    real(real64), parameter :: fields_v_m(*) = [1.0e9_real64, 3.0e9_real64, 5.0e9_real64]
    real(real64), parameter :: work_functions_ev(*) = [3.0_real64, 4.5_real64, 5.5_real64]
    integer, parameter :: intervals = 65536
    real(real64) :: field, phi_ev, height_j, width_m, step_m, fraction
    real(real64) :: action_j_s, numerical_exponent, model_exponent, relative_error, max_error
    integer :: field_index, work_function_index, node

    max_error = 0.0_real64
    do work_function_index = 1, size(work_functions_ev)
        phi_ev = work_functions_ev(work_function_index)
        height_j = phi_ev * elementary_charge_c

        do field_index = 1, size(fields_v_m)
            field = fields_v_m(field_index)
            width_m = height_j / (elementary_charge_c * field)
            step_m = width_m / intervals

            ! Integrate sqrt(2*m*U(x)) across the triangular barrier by the midpoint rule.
            action_j_s = 0.0_real64
            do node = 1, intervals
                fraction = (real(node, real64) - 0.5_real64) / intervals
                action_j_s = action_j_s + sqrt(2.0_real64 * electron_mass_kg * height_j * (1.0_real64 - fraction))
            end do
            action_j_s = action_j_s * step_m
            numerical_exponent = 2.0_real64 * action_j_s / hbar_j_s

            ! Extract the exponent from the production model without using its coefficient b.
            model_exponent = log(fn_a) + 2.0_real64 * log(field) - log(phi_ev) - log_current_density(field, phi_ev)
            if (.not. ieee_is_finite(model_exponent)) error stop 'Expected a finite model exponent.'

            relative_error = abs(numerical_exponent - model_exponent) / numerical_exponent
            max_error = max(max_error, relative_error)
            ! Allow for quadrature error and rounding of the constants in the emission model.
            if (relative_error > 1.0e-6_real64) error stop 'Unexpected triangular-barrier WKB exponent.'
        end do
    end do

    print '(a,es14.6)', 'Maximum relative WKB exponent error: ', max_error
    print '(a)', 'Triangular barrier WKB checks passed.'
end program test_triangular_barrier

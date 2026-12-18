module emission
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value, ieee_negative_inf, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    public :: log_current_density, fn_a, fn_b

    real(real64), parameter :: fn_a = 1.541434e-6_real64
    real(real64), parameter :: fn_b = 6.830890e9_real64

contains

!> Return ln(J), with J expressed in A/m².
!> The extracting field is in V/m and the work function is in eV.
!> Zero field gives -Inf. Invalid inputs give NaN.
pure elemental function log_current_density(field_v_m, work_function_ev) result(log_j)
    real(real64), intent(in) :: field_v_m, work_function_ev
    real(real64) :: log_j, log_field, log_work_function, log_exponent

    if (.not. ieee_is_finite(field_v_m) .or. &
        .not. ieee_is_finite(work_function_ev)) then
        log_j = ieee_value(0.0_real64, ieee_quiet_nan)
        return
    end if

    if (field_v_m < 0.0_real64 .or. work_function_ev <= 0.0_real64) then
        log_j = ieee_value(0.0_real64, ieee_quiet_nan)
        return
    end if

    if (field_v_m <= 0.0_real64) then
        log_j = ieee_value(0.0_real64, ieee_negative_inf)
        return
    end if

    log_field = log(field_v_m)
    log_work_function = log(work_function_ev)
    ! Compute ln(B * phi**(3/2) / F), the log of the positive barrier term.
    log_exponent = log(fn_b) + 1.5_real64 * log_work_function - log_field

    ! Guard against overflow when reconstructing the exponent.
    if (log_exponent >= log(huge(0.0_real64))) then
        log_j = ieee_value(0.0_real64, ieee_negative_inf)
        return
    end if

    ! Take ln(A * F**2 / phi) and subtract the reconstructed barrier term to get ln(J).
    log_j = log(fn_a) + 2.0_real64 * log_field - log_work_function - exp(log_exponent)
end function log_current_density

end module emission

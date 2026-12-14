program test_cap_current
    use iso_fortran_env, only: real64
    use cap_current, only: cosine_field, measured_field, integrate_cap
    use experiment_parameters, only: cap_tip
    use materials, only: metals
    implicit none
    type(cosine_field), target :: model
    type(measured_field) :: wrapped
    real(real64) :: a,b
    model%apex_v_m = 4e9_real64
    wrapped%inner => model
    a = integrate_cap(cap_tip,metals(1)%work_function_ev,256,model)
    b = integrate_cap(cap_tip,metals(1)%work_function_ev,256,wrapped)
    if (.not. (a > 0 .and. abs(b/a-1) < 1e-13_real64)) error stop 'Decorator changed current'
    if (wrapped%calls /= 256) error stop 'Expected one evaluation per ring'
    if (abs(wrapped%peak_v_m/model%apex_v_m-1) > 1e-5_real64) error stop 'Incorrect peak'
end program test_cap_current

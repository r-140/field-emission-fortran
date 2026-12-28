program test_mv03
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use mv_slopes
    use materials, only: metals
    implicit none
    type(estimate) :: fine,coarse,fit
    integer :: m,k,w
    real(dp) :: phi,field,expected
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    do m=1,size(metals)
        phi = metals(m)%work_function_ev
        expected = analytic_fn(phi)
        do k=3,10
            field = real(k,dp)
            fine = measure(phi,field,0.005_dp,1)
            coarse = measure(phi,field,0.01_dp,1)
            fit = measure(phi,field,0.1_dp,4)
            if (fine%state/='eligible' .or. fit%state/='eligible') error stop 'Eligible sweep'
            if (.not.all(abs([fine%slope(1),fit%slope(1)]-expected)<1e-8_dp)) error stop 'FN slope'
            if (.not.(abs(fine%curvature(1))<1e-6_dp .and. fine%curvature(2)<0)) error stop 'Curvature'
            if (.not.(abs(fine%pct-coarse%pct)<0.002_dp)) error stop 'Step sensitivity'
        end do
    end do
    phi = metals(w)%work_function_ev
    fine = measure(phi,5.0_dp,0.005_dp,1)
    fit = measure(phi,5.0_dp,0.1_dp,4)
    if (.not.(abs(fine%pct-7.1493413_dp)<1e-6_dp)) error stop 'W local regression'
    if (.not.(abs(fit%slope(2)+61.8624482_dp)<1e-6_dp)) error stop 'W finite fit'
    if (relative_error(-5.0_dp,-4.0_dp)/=25) error stop 'MG denominator'
    if (.not.ieee_is_nan(relative_error(-5.0_dp,0.0_dp))) error stop 'Zero slope'
    fine = measure(phi,2.0_dp,0.005_dp,1)
    fit = measure(phi,2.0_dp,0.1_dp,4)
    if (fine%state/='eligible' .or. fit%state/='below_floor') error stop 'Window floor'
    fit = measure(phi,14.0_dp,0.1_dp,4)
    if (fit%state/='masked' .or. .not.ieee_is_nan(fit%pct)) error stop 'Window suppression'
    fit = measure(phi,5.0_dp,1.0_dp,4)
    if (fit%state/='unresolved') error stop 'Invalid width'
end program

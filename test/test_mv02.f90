program test_mv02
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use materials, only: metals
    use mv_error
    implicit none
    type(sample) :: a,b,m
    integer :: w
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    a = compare_at(metals(w),5.0_dp,1.0_dp)
    if (a%state/='eligible') error stop 'W at 5 V/nm'
    if (.not.(abs(a%pct-99.5209558451554_dp)<1e-9_dp)) error stop 'MG denominator'
    if (.not.(abs(a%decades-2.31962_dp)<1e-5_dp)) error stop 'Log ratio'
    b = compare_at(metals(w),5.0_dp,1e10_dp)
    if (b%state/='below_floor' .or. b%pct/=a%pct) error stop 'Floor changed prediction'
    b = compare_at(metals(w),15.0_dp,1.0_dp)
    if (b%state/='masked' .or. .not.ieee_is_nan(b%pct)) error stop 'Barrier suppression'
    b = compare_at(metals(w),0.0_dp,1.0_dp)
    if (b%state/='unresolved') error stop 'Zero field'
    ! A diagnostic tolerance crossed inside this interval exercises bisection.
    b = compare_at(metals(w),10.0_dp,1.0_dp)
    m = refine(metals(w),a,b,1.0_dp,99.3_dp)
    if (.not.(m%field>5 .and. m%field<10 .and. abs(m%pct-99.3_dp)<1e-8_dp)) error stop 'Refinement'
end program

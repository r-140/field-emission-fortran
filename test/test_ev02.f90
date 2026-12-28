program test_ev02
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use nanogap
    use emission, only: log_current_density
    use murphy_good, only: log_mg
    implicit none
    real(dp) :: actual(2), expected(2)
    ! A uniform 3 nm² patch in a 5 V/nm field gives I = J A for both laws.
    expected = 3e-9_dp*exp([log_current_density(5e9_dp,tungsten_ev),log_mg(5e9_dp,tungsten_ev)])
    actual = emitted_na(20.0_dp,[.25_dp,.25_dp],[1.0_dp,2.0_dp])
    if (.not.all(abs(actual/expected-1)<1e-12_dp)) error stop 'Area or unit conversion'
    if (any(emitted_na(0.0_dp,[.25_dp],[1.0_dp])/=0)) error stop 'Zero bias'
    if (.not.all(ieee_is_nan(emitted_na(50.0_dp,[.1_dp,.4_dp],[1.0_dp,1.0_dp])))) error stop 'Partial mask'
    actual = emitted_na(20.0_dp,[.38890431_dp],[1.0_dp])
    if (.not.all(abs(actual/[4.73769817_dp,674.035193_dp]-1)<1e-7_dp)) error stop 'Apex reference'
end program

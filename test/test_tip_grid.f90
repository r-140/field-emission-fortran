program test_tip_grid
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip
    use tip_grid, only: run_grid
    implicit none
    real(real64), parameter :: radius = 50e-9_real64
    type(rounded_tip), parameter :: tip = rounded_tip(3 * radius, radius, acos(-1.0_real64) / 10)
    real(real64) :: field, beta, field2, beta2
    logical :: ok

    call run_grid(tip, 25.0_real64, 5 * radius, 4, 24, .true., 1e-10_real64, 100000, field, beta, ok)
    if (.not. ok) error stop 'First solve failed'
    if (beta <= 1 .or. abs(field / beta - 25 / (5 * radius)) > 1e-5_real64) error stop 'Incorrect reference field'
    call run_grid(tip, 50.0_real64, 5 * radius, 4, 24, .true., 1e-10_real64, 100000, field2, beta2, ok)
    if (.not. ok) error stop 'Second solve failed'
    if (abs(field2 / field - 2) > 1e-7_real64 .or. abs(beta2 - beta) > 1e-7_real64) error stop 'Voltage scaling'
    call run_grid(tip, 25.0_real64, 5.1_real64 * radius, 4, 24, .false., 1e-10_real64, 100000, field, beta, ok)
    if (ok) error stop 'Off-grid anode accepted'
    print *, 'Tip grid checks passed.'
end program test_tip_grid

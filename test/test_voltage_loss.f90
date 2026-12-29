program test_voltage_loss
    use iso_fortran_env, only: dp => real64
    use voltage_loss, only: terminal_voltage, shank_resistance, solve_voltage, voltage_at_current
    implicit none
    real(dp) :: v,i,r
    integer :: status
    r=shank_resistance(1e-8_dp,1e-8_dp,2e-8_dp,1e-7_dp)
    if (abs(r-5/acos(-1.0_dp))>1e-12_dp) error stop 'Resistance units'
    r=shank_resistance(1.0_dp,2.0_dp,2.0_dp,3.0_dp)
    if (abs(r-3/(4*acos(-1.0_dp)))>1e-12_dp) error stop 'Cylinder'
    call solve_voltage(linear,1.0_dp,10.0_dp,7.0_dp,1.0_dp,1e9_dp,v,i,status)
    if (status/=0.or.abs(v-3.0_dp)>1e-10_dp.or.abs(i-3e-9_dp)>1e-18_dp) error stop 'Linear circuit'
    if (abs(terminal_voltage(v,1.0_dp,1e9_dp,i)-7.0_dp)>1e-10_dp) error stop 'Closure'
    call solve_voltage(linear,1.0_dp,10.0_dp,7.0_dp,0.0_dp,0.0_dp,v,i,status)
    if (status/=0.or.abs(v-7.0_dp)>1e-10_dp) error stop 'Recover baseline'
    call voltage_at_current(linear,1.0_dp,10.0_dp,4e-9_dp,v,i,status)
    if (status/=0.or.abs(v-4.0_dp)>1e-10_dp) error stop 'Inverse current'
    call solve_voltage(linear,1.0_dp,10.0_dp,1.0_dp,0.0_dp,1e9_dp,v,i,status)
    if (status/=1) error stop 'Out-of-domain root'
    call solve_voltage(linear,1.0_dp,10.0_dp,3.0_dp,0.0_dp,-1.0_dp,v,i,status)
    if (status/=2) error stop 'Negative resistance'
contains
    function linear(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y=x*1e-9_dp
    end function
end program

program test_energy_supply
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use energy_supply, only: energy_ratios, log_tangent_density
    use emission, only: log_current_density, fn_b
    implicit none
    integer, parameter :: n=20000
    real(dp), parameter :: g0=0.0_dp, cut=30.0_dp, step=cut/n, f=5e9_dp, phi=4.5_dp
    real(dp) :: u(n), w(n), action(n), ratio(4), derivative, gtri
    integer :: i
    ! Inverted parabolic barrier: action is linear in energy. At its top G0=0;
    ! the normalized exact (Hill-Wheeler/Kemble) supply integral is pi²/12.
    do i=1,n
        u(i)=(i-0.5_dp)*step
    end do
    w=step
    action=g0+u
    ratio=energy_ratios(g0,u,w,action,u,w)
    if (abs(ratio(1)-1)>1e-6_dp) error stop 'Tangent integral'
    if (abs(ratio(2)-acos(-1.0_dp)**2/12)>1e-6_dp) error stop 'Parabolic top supply'
    if (abs(ratio(1)-ratio(3))>1e-12_dp.or.abs(ratio(2)-ratio(4))>1e-12_dp) error stop 'Linear action'
    ! Deep barrier: normalization remains finite without exponentiating -G0.
    ratio=energy_ratios(1000.0_dp,u,w,1000.0_dp+u,u,w)
    if (any(abs(ratio-1)>1e-6_dp)) error stop 'Deep barrier normalization'
    derivative=1.5_dp*fn_b*sqrt(phi)/f
    gtri=fn_b*phi**1.5_dp/f
    if (abs(log_tangent_density(gtri,derivative)-log_current_density(f,phi))>1e-12_dp) error stop 'Supply units'
    ratio=energy_ratios(2.0_dp,[1.0_dp],[1.0_dp],[1.0_dp],[1.0_dp],[1.0_dp])
    if (.not.all(ieee_is_nan(ratio))) error stop 'Invalid action'
end program

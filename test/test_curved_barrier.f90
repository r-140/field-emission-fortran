program test_curved_barrier
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use emission, only: fn_b, log_current_density
    use murphy_good, only: log_mg, sn_roots_nm
    use curved_barrier, only: barrier_terms
    implicit none
    integer, parameter :: n=4096
    real(dp), parameter :: f=5.0_dp, phi=4.5_dp
    real(dp) :: x, theta, step, roots(2), h(n), w(n), terms(3)
    integer :: i
    ! Independent angular midpoint rule for the triangular barrier.
    step = acos(0.0_dp)/n
    do i=1,n
        theta = (i-0.5_dp)*step
        x = phi/f*sin(theta)**2
        h(i) = phi-f*x
        w(i) = phi/f*sin(2*theta)*step
    end do
    terms = barrier_terms(f,phi,h,w)
    if (abs(terms(1)/(fn_b*1e-9_dp*phi**1.5_dp/f)-1)>1e-7_dp) error stop 'Triangle action'
    if (abs(terms(2)-1)>1e-7_dp) error stop 'Triangle derivative'
    if (abs(terms(3)-log_current_density(f*1e9_dp,phi))>1e-6_dp) error stop 'Triangle density'
    ! The same general integral must recover planar Murphy-Good.
    roots = sn_roots_nm(f*1e9_dp,phi)
    do i=1,n
        theta = (i-0.5_dp)*step
        x = roots(1)+(roots(2)-roots(1))*sin(theta)**2
        h(i) = f*(x-roots(1))*(roots(2)-x)/x
        w(i) = (roots(2)-roots(1))*sin(2*theta)*step
    end do
    terms = barrier_terms(f,phi,h,w)
    if (abs(terms(3)-log_mg(f*1e9_dp,phi))>1e-5_dp) error stop 'SN density'
    terms = barrier_terms(f,phi,[-1.0_dp],[1.0_dp])
    if (.not.all(ieee_is_nan(terms))) error stop 'Invalid quadrature'
end program

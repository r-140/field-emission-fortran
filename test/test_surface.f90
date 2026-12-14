program test_surface
    use iso_fortran_env, only: real64
    use geometry, only: tip_arc_length, surface_point
    use experiment_parameters, only: tip => grid_tip
    use materials, only: metals
    use emission, only: log_current_density
    use cap_current, only: integrate_band, integrate_cap, cosine_field, ring_sample
    use normal_field, only: cone_corrected
    implicit none
    integer, parameter :: n=256
    real(real64), parameter :: pi=acos(-1.0_real64), phi=metals(1)%work_function_ev
    type(cosine_field) :: model
    type(cone_corrected) :: cone
    type(ring_sample) :: rings(n)
    real(real64) :: join, last, r1, r2, z, nr, nz, expected, actual, v(0:20,0:20), d
    integer :: i

    join = tip%apex_radius_m*(pi/2-tip%half_angle_rad)
    last = tip_arc_length(tip)
    model%apex_v_m = 4e9_real64
    expected = integrate_cap(tip,phi,n,model)
    actual = integrate_band(tip,phi,n,model,0.0_real64,join,rings)
    if (abs(actual/expected-1) > 1e-12_real64) error stop 'Cap regression'

    ! The cone normal is constant in a meridian. A cosine field gives uniform J.
    ! Compare the ring sum to J times the exact lateral area of a frustum.
    call surface_point(tip,join,r1,z,nr,nz)
    call surface_point(tip,last,r2,z,nr,nz)
    expected = pi*(r1+r2)*(last-join)*exp(log_current_density(model%apex_v_m*nz,phi))
    actual = integrate_band(tip,phi,n,model,join,last,rings)
    if (.not. (abs(actual/expected-1) < 1e-11_real64)) error stop 'Frustum integral'
    if (abs(sum(rings%current_a)/actual-1) > 1e-12_real64) error stop 'Profile sum'
    if (rings(1)%s_m <= join .or. rings(n)%s_m >= last) error stop 'Ring boundaries'

    ! Manufactured radial profile at r=10, nr=1 (cylindrical limit).
    ! R_eff=20 makes G(d)=1. Probe the one-sided base interpolation too.
    do i=0,20
        d = real(i-10,real64)
        v(i,:) = d/(1+d/20)
    end do
    actual = cone%evaluate(v,1.0_real64,10.0_real64,0.2_real64,1.0_real64,0.0_real64)
    if (abs(actual-1) > 1e-12_real64) error stop 'Mean curvature or base interpolation'
end program test_surface

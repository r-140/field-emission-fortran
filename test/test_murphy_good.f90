program test_murphy_good
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use emission, only: log_current_density
    use murphy_good
    implicit none
    real(real64), parameter :: phi=4.55_real64, field=1.1785720493543e9_real64
    real(real64), parameter :: fs(*)=[.00005_real64,.01_real64,.1_real64,.5_real64,.9_real64]
    ! Reference t from adaptive quadrature of the energy derivative.
    real(real64), parameter :: ts(*)=[1.0000345706721077_real64,&
                                      1.0036176605349683_real64,1.0225175695043727_real64, &
                                      1.0706817034430345_real64,1.1036084835840045_real64]
    integer, parameter :: n=2000000
    integer :: i,k
    real(real64) :: v,t,z(2),f,x,dx,action,lj
    lj=log_mg(0.0_real64,phi)
    if (ieee_is_finite(lj).or..not.(lj<0)) error stop 'Zero field'
    if (.not.ieee_is_nan(log_mg(-field,phi))) error stop 'Negative field'
    if (.not.ieee_is_nan(log_mg(field,0.0_real64))) error stop 'Work function'
    if (.not.ieee_is_nan(log_mg(15e9_real64,phi))) error stop 'Suppressed barrier'
    z=sn_roots_nm(field,phi)
    if (.not.all(abs(phi-field*1e-9_real64*z-image_q/z)<1e-12_real64)) error stop 'Roots'
    if (.not.(z(1)<z(2))) error stop 'Root order'
    if (.not.(abs(log_corrected(field,phi,1.0_real64,1.0_real64)-log_current_density(field,phi)) &
        <1e-12_real64)) error stop 'FN limit'
    if (.not.(abs(exp(log_mg(field,phi))/1.29941305443e-10_real64-1)<1e-9_real64)) error stop 'Pole'
    do k=1,size(fs)
        f=fs(k)
        call sn_factors(f,v,t)
        if (.not.(abs(t-ts(k))<1e-12_real64)) error stop 'Supply'
        ! Independent WKB midpoint integral in scaled distance between the roots.
        dx=sqrt(1-f)/n
        action=0
        do i=1,n
            x=(1-sqrt(1-f))/2+(i-0.5_real64)*dx
            action=action+sqrt(1-x-f/(4*x))
        end do
        ! Normalize by the triangular action 2/3.
        if (.not.(abs(1.5_real64*dx*action-v)<1e-7_real64)) error stop 'Action'
    end do
end program

program test_spheres
    use iso_fortran_env, only: real64
    use normal_field, only: forward_derivative, curvature_corrected
    implicit none
    ! Grounded sphere of radius R inside a concentric shell of radius 2R at U.
    real(real64), parameter :: radius = 100e-9_real64, voltage = 100.0_real64
    real(real64), parameter :: exact = 2*voltage/radius
    type(forward_derivative) :: baseline
    type(curvature_corrected) :: corrected
    real(real64), allocatable :: v(:,:)
    real(real64) :: rho, h, angle, nr, nz, f, g, err, old, worst, previous
    integer :: cells, i,j,k
    corrected%radius_m = radius
    previous = huge(previous)
    do cells = 16,64,16
        h = radius/cells
        allocate(v(0:2*cells,0:2*cells))
        ! Sample the exact solution directly, bypassing Laplace relaxation.
        v = 0
        do j = 0,2*cells
            do i = 0,2*cells
                rho = h*sqrt(real(i*i+j*j,real64))
                if (rho > radius .and. rho <= 2*radius) v(i,j) = 2*voltage*(1-radius/rho)
            end do
        end do
        worst = 0
        old = 0
        do k = 0, 75
            angle = k*acos(-1.0_real64)/180
            nr = sin(angle)
            nz = cos(angle)
            f = baseline%evaluate(v,h,radius*nr,radius*nz,nr,nz)
            g = corrected%evaluate(v,h,radius*nr,radius*nz,nr,nz)
            err = abs(g/exact-1)
            if (k == 0 .and. err > 1e-12_real64) error stop 'On-axis sphere derivative'
            if (.not. (err < 0.002_real64)) error stop 'Off-axis sphere derivative'
            worst = max(worst,err)
            old = max(old,abs(f/exact-1))
        end do
        if (worst >= previous .or. worst >= old) error stop 'Sphere error did not decrease'
        print '(i4,2es15.6)', cells, old, worst
        previous = worst
        deallocate(v)
    end do
end program

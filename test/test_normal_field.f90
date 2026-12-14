program test_normal_field
    use iso_fortran_env, only: real64
    use normal_field, only: grounded_field
    implicit none
    real(real64), parameter :: h = 0.125_real64
    real(real64) :: v(0:24,0:24), r, z, field
    integer :: i, j

    ! Harmonic polynomial V = 2 z^2 - r^2 - 2 on a cylindrical mesh.
    do j = 0, 24
        do i = 0, 24
            v(i,j) = 2*(j*h)**2 - (i*h)**2 - 2
        end do
    end do
    field = grounded_field(v,h,0.0_real64,1.0_real64,0.0_real64,1.0_real64)
    if (abs(field-4) > 1e-12_real64) error stop 'Axis derivative'
    ! Check a non-grid point on V=0 with an oblique unit direction.
    r = 1.1_real64
    z = sqrt(1 + r*r/2)
    field = grounded_field(v,h,r,z,0.6_real64,0.8_real64)
    if (abs(field - (-2*r*0.6_real64 + 4*z*0.8_real64)) > 1e-12_real64) error stop 'Directional derivative'
end program test_normal_field

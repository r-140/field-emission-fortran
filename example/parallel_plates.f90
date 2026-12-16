program plate_example
    use parallel_plates, only: electric_field
    use iso_fortran_env, only: real64
    implicit none

    real(real64), parameter :: voltage = 1000.0_real64
    real(real64), parameter :: gap_mm(3) = [0.1_real64, 0.5_real64, 1.0_real64]
    real(real64) :: field
    integer :: i

    print '(a)', 'Gap (mm)     Field (V/m)'
    do i = 1, size(gap_mm)
        field = electric_field(voltage, gap_mm(i) * 1.0e-3_real64)
        print '(f8.2, 5x, es11.3)', gap_mm(i), field
    end do
end program plate_example
program test_laplace
    use iso_fortran_env, only: real64
    use laplace, only: solve_axisymmetric_laplace
    implicit none

    integer, parameter :: nr = 12, nz = 16, max_sweeps = 20000
    real(real64), parameter :: dr = 0.07_real64, dz = 0.05_real64
    real(real64), parameter :: voltage = 1000.0_real64, gap = nz * dz, tolerance = 1.0e-12_real64
    real(real64) :: exact(0:nr,0:nz), potential(0:nr,0:nz), field(0:nr)
    integer :: i, j
    logical :: converged

    do j = 0, nz
        exact(:,j) = voltage * (j * dz) / gap
    end do
    call solve_reference()
    if (maxval(abs(potential - exact)) > 1.0e-8_real64) error stop 'Parallel-plate potential mismatch.'
    ! Positive dV/dz at the cathode gives the extracting field.
    field = (potential(:,1) - potential(:,0)) / dz
    if (maxval(abs(field - voltage / gap)) > 1.0e-7_real64) error stop 'Parallel-plate field mismatch.'

    ! This harmonic profile exercises both radial and axial terms, including r=0.
    do j = 0, nz
        do i = 0, nr
            exact(i,j) = (j * dz)**2 - 0.5_real64 * (i * dr)**2
        end do
    end do
    call solve_reference()
    if (maxval(abs(potential - exact)) > 1.0e-8_real64) error stop 'Quadratic harmonic potential mismatch.'

    print '(a)', 'Axisymmetric Laplace checks passed.'

contains

    subroutine solve_reference()
        potential = 0.0_real64
        potential(:,0) = exact(:,0)
        potential(:,nz) = exact(:,nz)
        potential(nr,:) = exact(nr,:)
        call solve_axisymmetric_laplace(potential, dr, dz, tolerance, max_sweeps, converged)
        if (.not. converged) error stop 'Laplace solver failed to converge.'
        if (any(abs(potential(:,0) - exact(:,0)) > 0.0_real64) .or. &
            any(abs(potential(:,nz) - exact(:,nz)) > 0.0_real64) .or. &
            any(abs(potential(nr,:) - exact(nr,:)) > 0.0_real64)) error stop 'Prescribed potential changed.'
    end subroutine solve_reference

end program test_laplace

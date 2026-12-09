module laplace
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: solve_axisymmetric_laplace

contains

    !> Relax the vacuum potential in place on a uniform (r,z) mesh.
    !> Index i=0 is the symmetry axis. The first and last z planes and outer
    !> radial column hold the prescribed potentials. Other entries are initial guesses.
    !> Convergence uses the maximum Gauss-Seidel update in volts.
    !> If supplied, fixed marks additional nodes whose potentials are prescribed.
    subroutine solve_axisymmetric_laplace(potential, dr, dz, tolerance, max_sweeps, converged, fixed)
        real(real64), intent(inout) :: potential(0:,0:)
        real(real64), intent(in) :: dr, dz, tolerance
        integer, intent(in) :: max_sweeps
        logical, intent(out) :: converged
        logical, intent(in), optional :: fixed(0:,0:)
        logical :: held(0:ubound(potential,1),0:ubound(potential,2))
        integer :: nr, nz, i, j, sweep
        real(real64) :: radial, axial, outward, inward, previous, max_update

        converged = .false.
        nr = ubound(potential, 1)
        nz = ubound(potential, 2)
        if (nr < 1 .or. nz < 2 .or. max_sweeps < 1) return
        if (.not. all(ieee_is_finite([dr, dz, tolerance]))) return
        if (min(dr, dz, tolerance) <= 0.0_real64) return
        if (.not. all(ieee_is_finite(potential))) return
        held = .false.
        if (present(fixed)) then
            if (any(shape(fixed) /= shape(potential))) return
            held = fixed
        end if

        ! Scale the stencil by min(dr,dz)**2 to keep its weights bounded.
        radial = (min(dr, dz) / dr)**2
        axial = (min(dr, dz) / dz)**2
        do sweep = 1, max_sweeps
            max_update = 0.0_real64
            do j = 1, nz - 1
                if (.not. held(0,j)) then
                    previous = potential(0,j)
                    ! Symmetry doubles the radial second derivative at r=0.
                    potential(0,j) = (4.0_real64 * radial * potential(1,j) + &
                        axial * (potential(0,j-1) + potential(0,j+1))) / (4.0_real64 * radial + 2.0_real64 * axial)
                    max_update = max(max_update, abs(potential(0,j) - previous))
                end if
                do i = 1, nr - 1
                    if (held(i,j)) cycle
                    previous = potential(i,j)
                    ! The cylindrical (1/r)*dV/dr term makes the radial weights unequal.
                    outward = radial * (1.0_real64 + 0.5_real64 / i)
                    inward = radial * (1.0_real64 - 0.5_real64 / i)
                    potential(i,j) = (outward * potential(i+1,j) + inward * potential(i-1,j) + &
                        axial * (potential(i,j-1) + potential(i,j+1))) / (2.0_real64 * (radial + axial))
                    max_update = max(max_update, abs(potential(i,j) - previous))
                end do
            end do
            if (max_update <= tolerance) then
                converged = .true.
                return
            end if
        end do
    end subroutine solve_axisymmetric_laplace

end module laplace

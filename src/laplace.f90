module laplace
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: solve_axisymmetric_laplace, gauss_seidel, sor

    ! Relaxation strategy. The same stencil and stopping test serve both methods.
    type :: gauss_seidel
    contains
        procedure :: factor => unit_factor
    end type
    type, extends(gauss_seidel) :: sor
        real(real64) :: omega = 1.5_real64
    contains
        procedure :: factor => sor_factor
    end type

contains

    pure real(real64) function unit_factor(self)
        class(gauss_seidel), intent(in) :: self
        select type(self)
        class is (gauss_seidel)
            unit_factor = 1.0_real64
        end select
    end function

    pure real(real64) function sor_factor(self)
        class(sor), intent(in) :: self
        sor_factor = self%omega
    end function

    !> Relax the vacuum potential in place on a uniform (r,z) mesh.
    !> Index i=0 is the symmetry axis. The first and last z planes and outer
    !> radial column hold the prescribed potentials. Other entries are initial guesses.
    !> With mirror enabled, free outer nodes instead enforce zero radial flux.
    !> Convergence uses the maximum applied update in volts.
    !> If supplied, fixed marks additional nodes whose potentials are prescribed.
    !> Grounded cuts describe the fractional distance to a grounded inward or lower
    !> neighbor (components 1 and 2). A value of one uses the ordinary grid neighbor.
    !> The apex must lie on an axial grid plane when using these cuts.
    subroutine solve_axisymmetric_laplace(potential, dr, dz, tolerance, max_sweeps, converged, fixed, grounded_cuts, &
                                           method, sweeps, mirror)
        real(real64), intent(inout) :: potential(0:,0:)
        real(real64), intent(in) :: dr, dz, tolerance
        integer, intent(in) :: max_sweeps
        logical, intent(out) :: converged
        logical, intent(in), optional :: fixed(0:,0:)
        real(real64), intent(in), optional :: grounded_cuts(1:,0:,0:)
        class(gauss_seidel), optional, intent(in) :: method
        integer, optional, intent(out) :: sweeps
        logical, optional, intent(in) :: mirror
        logical :: reflect
        real(real64) :: omega
        logical :: held(0:ubound(potential,1),0:ubound(potential,2))
        integer :: nr, nz, i, j, sweep
        real(real64) :: radial, axial, outward, inward, previous, max_update
        real(real64) :: below, above, inward_step, lower_step, inward_value, lower_value, inverse_i

        converged = .false.
        if (present(sweeps)) sweeps = 0
        omega = 1.0_real64
        if (present(method)) omega = method%factor()
        if (.not. ieee_is_finite(omega)) return
        if (omega <= 0 .or. omega >= 2) return
        nr = ubound(potential, 1)
        nz = ubound(potential, 2)
        if (nr < 1 .or. nz < 2 .or. max_sweeps < 1) return
        if (.not. all(ieee_is_finite([dr, dz, tolerance]))) return
        if (min(dr, dz, tolerance) <= 0.0_real64) return
        if (.not. all(ieee_is_finite(potential))) return
        reflect = .false.
        if (present(mirror)) reflect = mirror
        held = .false.
        if (present(fixed)) then
            if (any(shape(fixed) /= shape(potential))) return
            held = fixed
        end if

        if (present(grounded_cuts)) then
            if (any(shape(grounded_cuts) /= [2, nr + 1, nz + 1])) return
            if (.not. all(ieee_is_finite(grounded_cuts))) return
            if (any(grounded_cuts <= 0.0_real64) .or. any(grounded_cuts > 1.0_real64)) return
            if (any(grounded_cuts(:,0,:) < 1.0_real64)) return
        end if

        ! Scale the stencil by min(dr,dz)**2 to keep its weights bounded.
        radial = (min(dr, dz) / dr)**2
        axial = (min(dr, dz) / dz)**2
        do sweep = 1, max_sweeps
            if (present(sweeps)) sweeps = sweep
            max_update = 0.0_real64
            do j = 1, nz - 1
                if (.not. held(0,j)) then
                    previous = potential(0,j)
                    ! Symmetry doubles the radial second derivative at r=0.
                    potential(0,j) = (4.0_real64 * radial * potential(1,j) + &
                        axial * (potential(0,j-1) + potential(0,j+1))) / (4.0_real64 * radial + 2.0_real64 * axial)
                    if (present(method)) potential(0,j) = previous + omega*(potential(0,j) - previous)
                    max_update = max(max_update, abs(potential(0,j) - previous))
                end if
                do i = 1, nr - 1
                    if (held(i,j)) cycle
                    previous = potential(i,j)
                    ! The cylindrical (1/r)*dV/dr term makes the radial weights unequal.
                    outward = radial * (1.0_real64 + 0.5_real64 / i)
                    inward = radial * (1.0_real64 - 0.5_real64 / i)
                    below = axial
                    above = axial
                    inward_value = potential(i-1,j)
                    lower_value = potential(i,j-1)
                    if (present(grounded_cuts)) then
                        inward_step = grounded_cuts(1,i,j)
                        lower_step = grounded_cuts(2,i,j)
                        ! Unequal-spacing differences use the grounded intersection instead of a node in metal.
                        if (inward_step < 1.0_real64) then
                            inverse_i = 1.0_real64 / i
                            outward = radial * (2.0_real64 + inward_step * inverse_i) / (1.0_real64 + inward_step)
                            inward = radial * (2.0_real64 - inverse_i) / (inward_step * (1.0_real64 + inward_step))
                            inward_value = 0.0_real64
                        end if
                        if (lower_step < 1.0_real64) then
                            above = 2.0_real64 * axial / (1.0_real64 + lower_step)
                            below = above / lower_step
                            lower_value = 0.0_real64
                        end if
                    end if
                    potential(i,j) = (outward * potential(i+1,j) + inward * inward_value + &
                        below * lower_value + above * potential(i,j+1)) / (outward + inward + below + above)
                    if (present(method)) potential(i,j) = previous + omega*(potential(i,j) - previous)
                    max_update = max(max_update, abs(potential(i,j) - previous))
                end do
                ! Even ghost extension imposes zero radial flux on the outer cell wall.
                if (reflect .and. .not. held(nr,j)) then
                    previous = potential(nr,j)
                    potential(nr,j) = (2*radial*potential(nr-1,j)+axial*(potential(nr,j-1)+potential(nr,j+1))) &
                                      /(2*(radial+axial))
                    potential(nr,j) = previous+omega*(potential(nr,j)-previous)
                    max_update = max(max_update,abs(potential(nr,j)-previous))
                end if
            end do
            if (.not. ieee_is_finite(max_update)) return
            if (max_update <= tolerance) then
                if (.not. all(ieee_is_finite(potential))) return
                converged = .true.
                return
            end if
        end do
    end subroutine solve_axisymmetric_laplace

end module laplace

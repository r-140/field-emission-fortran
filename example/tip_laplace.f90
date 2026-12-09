!> Measure apex field enhancement for a grounded rounded cone below a planar anode.
program tip_laplace
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip, valid_tip, surface_point
    use laplace, only: solve_axisymmetric_laplace
    implicit none

    real(real64), parameter :: radius = 100.0e-9_real64, voltage = 100.0_real64
    type(rounded_tip), parameter :: tip = rounded_tip(4.0_real64 * radius, radius, acos(-1.0_real64) / 12)
    integer, parameter :: resolutions(*) = [8, 16, 24, 32]
    integer, parameter :: outer_radii(*) = [8, 12, 16]
    integer :: k

    if (.not. valid_tip(tip)) error stop 'Invalid example geometry.'
    print '(a)', 'cells_per_apex_radius,outer_radius_m,apex_field_v_m,apex_enhancement'
    ! Refine the mesh while keeping the physical domain fixed.
    do k = 1, size(resolutions)
        call report_grid(resolutions(k), outer_radii(1))
    end do
    ! Move the outer boundary at fixed mesh spacing to isolate its influence.
    do k = 2, size(outer_radii)
        call report_grid(resolutions(2), outer_radii(k))
    end do

contains

    subroutine report_grid(cells, outer_radius_in_tip_radii)
        integer, intent(in) :: cells, outer_radius_in_tip_radii
        real(real64) :: field, beta

        call run_grid(cells, outer_radius_in_tip_radii * cells, field, beta)
        print '(i0,3(",",es15.7))', cells, outer_radius_in_tip_radii * radius, field, beta
    end subroutine report_grid

    subroutine run_grid(cells, nr, field, beta)
        integer, intent(in) :: cells, nr
        real(real64), intent(out) :: field, beta
        real(real64) :: potential(0:nr,0:6*cells)
        logical :: fixed(0:nr,0:6*cells), converged
        real(real64) :: step, z, width, cap_angle, join_z, s, surface_z, normal_r, normal_z
        integer :: i, j, apex

        step = radius / cells
        apex = 4 * cells
        cap_angle = acos(0.0_real64) - tip%half_angle_rad
        call surface_point(tip, radius * cap_angle, width, join_z, normal_r, normal_z)
        fixed = .false.
        do j = 0, ubound(potential,2)
            z = j * step
            potential(:,j) = voltage * j / ubound(potential,2)
            if (j > apex) cycle

            ! Invert the cap/cone height to get surface arc length at this grid plane.
            if (z >= join_z) then
                s = radius * acos(max(0.0_real64, 1.0_real64 - (tip%height_m - z) / radius))
            else
                s = radius * cap_angle + (join_z - z) / cos(tip%half_angle_rad)
            end if
            call surface_point(tip, s, width, surface_z, normal_r, normal_z)

            ! Ground each node on or inside the metal. The grid approximates the curved surface in steps.
            do i = 0, ubound(potential,1)
                fixed(i,j) = i * step <= width
            end do
            where (fixed(:,j)) potential(:,j) = 0.0_real64
        end do

        call solve_axisymmetric_laplace(potential, step, step, 1.0e-10_real64, 100000, converged, fixed)
        if (.not. converged) error stop 'Tip potential failed to converge.'

        ! On the apex the normal is axial. Use a second-order forward derivative into the vacuum.
        field = (-3 * potential(0,apex) + 4 * potential(0,apex+1) - potential(0,apex+2)) / (2 * step)
        beta = field / (voltage / (ubound(potential,2) * step))
    end subroutine run_grid

end program tip_laplace

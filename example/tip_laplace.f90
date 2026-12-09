!> Measure apex field enhancement for a grounded rounded cone below a planar anode.
program tip_laplace
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip, valid_tip, surface_point
    use laplace, only: solve_axisymmetric_laplace
    implicit none

    real(real64), parameter :: radius = 100.0e-9_real64, voltage = 100.0_real64
    type(rounded_tip), parameter :: tip = rounded_tip(4.0_real64 * radius, radius, acos(-1.0_real64) / 12)
    integer, parameter :: resolutions(*) = [8, 12, 16]
    real(real64) :: apex_field, enhancement
    integer :: k

    if (.not. valid_tip(tip)) error stop 'Invalid example geometry.'
    print '(a)', 'cells_per_apex_radius,apex_field_v_m,apex_enhancement'
    do k = 1, size(resolutions)
        call run_grid(resolutions(k), apex_field, enhancement)
        print '(i0,2(",",es15.7))', resolutions(k), apex_field, enhancement
    end do

contains

    subroutine run_grid(cells, field, beta)
        integer, intent(in) :: cells
        real(real64), intent(out) :: field, beta
        real(real64) :: potential(0:8*cells,0:6*cells)
        logical :: fixed(0:8*cells,0:6*cells), converged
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

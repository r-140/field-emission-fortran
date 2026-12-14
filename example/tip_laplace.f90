!> Measure apex field enhancement for a grounded rounded cone below a planar anode.
program tip_laplace
    use iso_fortran_env, only: real64
    use experiment_parameters, only: tip => grid_tip, voltage_v, anode_z_m, resolutions, outer_radii, &
                                    tolerance_v, max_sweeps
    use tip_grid, only: run_grid
    implicit none

    integer :: k
    character(16) :: mode
    logical :: use_cuts

    mode = 'staircase'
    if (command_argument_count() == 1) call get_command_argument(1, mode)
    if (command_argument_count() > 1 .or. (mode /= 'staircase' .and. mode /= 'intersections')) &
        error stop 'Usage: tip_laplace [staircase|intersections]'
    use_cuts = mode == 'intersections'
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
        logical :: converged

        call run_grid(tip, voltage_v, anode_z_m, cells, outer_radius_in_tip_radii * cells, use_cuts, &
                      tolerance_v, max_sweeps, field, beta, converged)
        if (.not. converged) error stop 'Invalid grid or tip potential failed to converge.'
        print '(i0,3(",",es15.7))', cells, outer_radius_in_tip_radii * tip%apex_radius_m, field, beta
    end subroutine report_grid

end program tip_laplace

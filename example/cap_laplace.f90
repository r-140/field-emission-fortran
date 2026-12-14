program cap_laplace
    use iso_fortran_env, only: real64
    use experiment_parameters, only: tip => grid_tip, voltage_v, anode_z_m, resolutions, outer_radii, &
                                    tolerance_v, max_sweeps, intervals
    use tip_grid, only: run_grid
    use cap_current, only: integrate_cap, cosine_field, measured_field
    use normal_field, only: laplace_field
    use materials, only: metals
    implicit none
    type(laplace_field), target :: grid
    type(cosine_field) :: reference
    type(measured_field) :: measured
    real(real64) :: apex, beta, current, cosine, phi, axis
    integer :: k, cells, w
    logical :: ok

    do w = 1, size(metals)
        if (metals(w)%symbol == 'W') exit
    end do
    if (w > size(metals)) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    print '(a)', 'cells_per_radius,apex_v_m,normal_at_apex_v_m,cap_a,cosine_cap_a,peak_ring_v_m'
    do k = 1, size(resolutions)
        cells = resolutions(k)
        call run_grid(tip, voltage_v, anode_z_m, cells, outer_radii(1)*cells, .true., &
                      tolerance_v, max_sweeps, apex, beta, ok, grid%potential)
        if (.not. ok) error stop 'Grid solve failed'
        grid%step_m = tip%apex_radius_m / cells
        ! Match both profiles at the pole using exactly the same derivative stencil.
        axis = grid%evaluate(0.0_real64,tip%height_m,0.0_real64,1.0_real64)
        reference%apex_v_m = axis
        measured%inner => grid
        measured%calls = 0
        measured%peak_v_m = 0
        current = integrate_cap(tip,phi,intervals,measured)
        cosine = integrate_cap(tip,phi,intervals,reference)
        print '(i0,5(",",es18.10e3))', cells, apex, axis, current, cosine, measured%peak_v_m
    end do
end program cap_laplace

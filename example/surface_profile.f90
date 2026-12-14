program surface_profile
    use iso_fortran_env, only: real64
    use experiment_parameters, only: tip => grid_tip, voltage_v, anode_z_m, outer_radii, &
                                    tolerance_v, max_sweeps, intervals
    use tip_grid, only: run_grid
    use laplace, only: sor
    use cap_current, only: integrate_band, ring_sample
    use geometry, only: tip_arc_length
    use emission, only: log_current_density
    use normal_field, only: laplace_field, cone_corrected, curvature_corrected
    use materials, only: metals
    implicit none
    integer, parameter :: meshes(*) = [32,48,72]
    type(laplace_field) :: grid
    real(real64) :: apex, beta, omega, phi, join, pole, part, bounds(0:2)
    integer :: k, cells, w, sweeps, m
    type(ring_sample), allocatable :: rings(:)
    integer :: i
    logical :: ok

    do w = 1, size(metals)
        if (metals(w)%symbol == 'W') exit
    end do
    if (w > size(metals)) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    allocate(rings(intervals))
    join = tip%apex_radius_m*(acos(0.0_real64)-tip%half_angle_rad)
    bounds = [0.0_real64,join,tip_arc_length(tip)]
    print '(a)', 'cells,band,s_m,r_m,z_m,field_v_m,ln_j,ring_a,pole_ln_j'
    do k = 1, size(meshes)
        cells = meshes(k)
        grid%step_m = tip%apex_radius_m / cells
        ! Empirical relaxation factor for the demonstration domain.
        omega = 2.0_real64/(1 + 4*grid%step_m/anode_z_m)
        call run_grid(tip, voltage_v, anode_z_m, cells, outer_radii(1)*cells, .true., &
                      tolerance_v, max_sweeps, apex, beta, ok, grid%potential, sor(omega), sweeps)
        if (.not. ok) error stop 'Grid solve failed'
        ! The two surface bands share one vacuum solution and a common work function.
        do m = 1, 2
            if (m == 1) then
                allocate(grid%derivative, source=curvature_corrected(tip%apex_radius_m))
                ! Normalize effective area by the density at the pole, not the first midpoint.
                pole = log_current_density(grid%evaluate(0.0_real64,tip%height_m,0.0_real64,1.0_real64),phi)
            else
                allocate(grid%derivative, source=cone_corrected(tip%apex_radius_m*cos(tip%half_angle_rad)))
            end if
            part = integrate_band(tip,phi,intervals,grid,bounds(m-1),bounds(m),rings)
            if (.not. (part > 0)) error stop 'Nonpositive band current'
            do i = 1, intervals
                associate (q => rings(i))
                    print '(i0,",",a,7(",",es24.16e3))', cells,trim(merge('cap ','cone',m==1)), &
                        q%s_m,q%r_m,q%z_m,q%field_v_m,q%log_j,q%current_a,pole
                end associate
            end do
            deallocate(grid%derivative)
        end do
    end do
end program surface_profile

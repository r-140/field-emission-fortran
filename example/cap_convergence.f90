program cap_convergence
    use iso_fortran_env, only: real64
    use experiment_parameters, only: tip => grid_tip, voltage_v, anode_z_m, outer_radii, &
                                    tolerance_v, max_sweeps, intervals
    use tip_grid, only: run_grid
    use laplace, only: sor
    use cap_current, only: integrate_cap
    use normal_field, only: laplace_field, forward_derivative, curvature_corrected
    use materials, only: metals
    implicit none
    integer, parameter :: meshes(*) = [16,24,32,36,48,54,64,72]
    type(laplace_field) :: grid
    real(real64) :: apex, beta, omega, phi, fields(2), currents(2)
    integer :: k, cells, w, sweeps, m
    logical :: ok

    do w = 1, size(metals)
        if (metals(w)%symbol == 'W') exit
    end do
    if (w > size(metals)) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    print '(a)', 'cells,omega,sweeps,forward_v_m,corrected_v_m,forward_a,corrected_a'
    do k = 1, size(meshes)
        cells = meshes(k)
        grid%step_m = tip%apex_radius_m / cells
        ! Empirical relaxation factor for the demonstration domain.
        omega = 2.0_real64/(1 + 4*grid%step_m/anode_z_m)
        call run_grid(tip, voltage_v, anode_z_m, cells, outer_radii(1)*cells, .true., &
                      tolerance_v, max_sweeps, apex, beta, ok, grid%potential, sor(omega), sweeps)
        if (.not. ok) error stop 'Grid solve failed'
        ! Both strategies see exactly the same potential, material and rings.
        do m = 1, 2
            if (m == 1) then
                allocate(grid%derivative, source=forward_derivative())
            else
                allocate(grid%derivative, source=curvature_corrected(tip%apex_radius_m))
            end if
            fields(m) = grid%evaluate(0.0_real64,tip%height_m,0.0_real64,1.0_real64)
            currents(m) = integrate_cap(tip,phi,intervals,grid)
            deallocate(grid%derivative)
        end do
        print '(i0,",",f12.9,",",i0,4(",",es21.13e3))', cells,omega,sweeps,fields,currents
    end do
end program cap_convergence

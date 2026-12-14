!> Sweep prescribed apex fields for W, Mo, and Pt on the same rounded tip.
!> Integrate the local Fowler–Nordheim current density over spherical cap rings
!> using midpoint quadrature and the approximation F_local = F_apex * normal_z.
!> Standard output is CSV with metal, work function (eV), apex field (V/m),
!> and integrated cap current (A). See experiments/cap-sweep.md.
program cap_sweep
    use iso_fortran_env, only: real64
    use cap_current, only: integrate_cap, cosine_field
    use materials, only: metals
    use experiment_parameters, only: tip => cap_tip, intervals, start_gv_m, increment_gv_m, field_steps
    implicit none

    type(cosine_field) :: model
    real(real64) :: field, phi_ev, current
    integer :: metal_index, field_index

    print '(a)', 'metal,work_function_ev,apex_field_v_m,current_a'
    do metal_index = 1, size(metals)
        phi_ev = metals(metal_index)%work_function_ev
        do field_index = 0, field_steps
            field = (start_gv_m + increment_gv_m * field_index) * 1.0e9_real64
            model%apex_v_m = field
            current = integrate_cap(tip,phi_ev,intervals,model)
            print '(a,3(",",es24.16e3))', trim(metals(metal_index)%symbol), phi_ev, field, current
        end do
    end do
end program cap_sweep

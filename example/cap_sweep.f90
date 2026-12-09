!> Sweep prescribed apex fields for W, Mo, and Pt on the same rounded tip.
!> Integrate the local Fowler–Nordheim current density over spherical cap rings
!> using midpoint quadrature and the approximation F_local = F_apex * normal_z.
!> Standard output is CSV with metal, work function (eV), apex field (V/m),
!> and integrated cap current (A). See experiments/cap-sweep.md.
program cap_sweep
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip, valid_tip, surface_point
    use emission, only: log_current_density
    implicit none

    integer, parameter :: intervals = 8192
    real(real64), parameter :: pi = acos(-1.0_real64)

    character(2), parameter :: metals(*) = ['W ', 'Mo', 'Pt']

    ! Representative work functions in eV, in the same order as metals: W, Mo, Pt.
    ! All three values are listed in Table III of Michaelson (1977), https://doi.org/10.1063/1.323539.
    real(real64), parameter :: work_functions_ev(*) = [4.55_real64, 4.60_real64, 5.65_real64]

    type(rounded_tip), parameter :: tip = rounded_tip(10.0e-6_real64, 100.0e-9_real64, pi / 12.0_real64)
    real(real64) :: field, phi_ev, ds, s, r, z, normal_r, normal_z, current
    integer :: metal_index, field_index, ring

    if (.not. valid_tip(tip)) error stop 'Invalid example geometry.'
    ds = tip%apex_radius_m * (pi / 2.0_real64 - tip%half_angle_rad) / intervals

    print '(a)', 'metal,work_function_ev,apex_field_v_m,current_a'
    do metal_index = 1, size(metals)
        phi_ev = work_functions_ev(metal_index)
        do field_index = 0, 40
            field = (3.0_real64 + 0.05_real64 * field_index) * 1.0e9_real64
            current = 0.0_real64
            ! Apply midpoint quadrature over the spherical cap, using one sample per ring.
            do ring = 1, intervals
                s = (real(ring, real64) - 0.5_real64) * ds
                call surface_point(tip, s, r, z, normal_r, normal_z)
                ! Approximate the local field as F_apex * cos(theta), with cos(theta) = normal_z.
                ! Recover J from ln(J) and multiply by the ring area 2*pi*r*ds.
                current = current + exp(log_current_density(field * normal_z, phi_ev)) * (2.0_real64 * pi * r * ds)
            end do
            print '(a,3(",",es24.16e3))', trim(metals(metal_index)), phi_ev, field, current
        end do
    end do
end program cap_sweep

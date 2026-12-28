module tip_grid
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use geometry, only: rounded_tip, valid_tip, surface_point
    use laplace, only: solve_axisymmetric_laplace, gauss_seidel
    implicit none
    private
    public :: run_grid, annular_gate
    type :: annular_gate
        real(real64) :: height_m, opening_m, bias_v
    end type
contains
    !> Grounded rounded cone below a positive planar anode. cells counts steps
    !> per apex radius, nr counts radial steps. Both heights must align with
    !> the mesh. Use field (V/m) and beta only when converged is true.
    subroutine run_grid(tip, voltage, anode_z_m, cells, nr, use_cuts, tolerance_v, max_sweeps, field, beta, converged, &
                        mesh, method, sweeps, mirror, gate)
        type(rounded_tip), intent(in) :: tip
        real(real64), intent(in) :: voltage, anode_z_m, tolerance_v
        integer, intent(in) :: cells, nr, max_sweeps
        logical, intent(in) :: use_cuts
        real(real64), intent(out) :: field, beta
        logical, intent(out) :: converged
        ! Optional potential in volts, indexed from zero in r and z.
        real(real64), allocatable, optional, intent(out) :: mesh(:,:)
        class(gauss_seidel), optional, intent(in) :: method
        integer, optional, intent(out) :: sweeps
        logical, optional, intent(in) :: mirror
        type(annular_gate), optional, intent(in) :: gate
        integer :: ig,jg
        real(real64) :: radius
        real(real64), allocatable :: potential(:,:)
        real(real64), allocatable :: cuts(:,:,:)
        real(real64), allocatable :: widths(:)
        real(real64) :: r, surface_height, join_r
        logical, allocatable :: fixed(:,:)
        real(real64) :: step, z, width, cap_angle, join_z, s, surface_z, normal_r, normal_z
        integer :: i, j, apex, nz

        converged = .false.
        if (present(sweeps)) sweeps = 0
        if (.not. valid_tip(tip) .or. cells < 1 .or. nr < 2) return
        if (.not. all(ieee_is_finite([voltage, anode_z_m]))) return
        if (voltage <= 0 .or. anode_z_m <= tip%height_m) return
        radius = tip%apex_radius_m
        step = radius / cells
        if (step <= 0 .or. anode_z_m / step >= huge(nz)) return
        apex = nint(tip%height_m / step)
        nz = nint(anode_z_m / step)
        if (apex < 1 .or. nz - apex < 2) return
        if (abs(apex * step - tip%height_m) > 16 * spacing(tip%height_m)) return
        if (abs(nz * step - anode_z_m) > 16 * spacing(anode_z_m)) return
        allocate(potential(0:nr,0:nz), fixed(0:nr,0:nz), widths(0:nz))
        cap_angle = acos(0.0_real64) - tip%half_angle_rad
        call surface_point(tip, radius * cap_angle, width, join_z, normal_r, normal_z)
        join_r = width
        fixed = .false.
        widths = 0.0_real64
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

            if (width >= nr * step) return
            widths(j) = width
            ! Ground each node on or inside the metal. The grid approximates the curved surface in steps.
            do i = 0, ubound(potential,1)
                fixed(i,j) = i * step <= width
            end do
            where (fixed(:,j)) potential(:,j) = 0.0_real64
        end do

        ! A zero-thickness annular electrode occupies fixed vacuum nodes above the apex.
        if (present(gate)) then
            if (.not.all(ieee_is_finite([gate%height_m,gate%opening_m,gate%bias_v]))) return
            if (gate%height_m>=anode_z_m .or. gate%height_m<=tip%height_m) return
            if (gate%opening_m<=0 .or. gate%opening_m>=nr*step) return
            ig = nint(gate%opening_m/step)
            jg = nint(gate%height_m/step)
            if (abs(ig*step-gate%opening_m)>16*spacing(gate%opening_m)) return
            if (abs(jg*step-gate%height_m)>16*spacing(gate%height_m)) return
            fixed(ig:,jg) = .true.
            potential(ig:,jg) = gate%bias_v
        end if
        if (use_cuts) then
            allocate(cuts(2,0:nr,0:nz))
            cuts = 1.0_real64
            do j = 1, apex
                do i = 1, nr - 1
                    if (fixed(i,j)) cycle
                    r = i * step
                    if (fixed(i-1,j)) cuts(1,i,j) = min(1.0_real64, (r - widths(j)) / step)
                    if (.not. fixed(i,j-1)) cycle
                    ! Invert r(s) on the spherical cap or straight cone for the vertical cut.
                    if (r <= join_r) then
                        s = radius * asin(r / radius)
                    else
                        s = radius * cap_angle + (r - join_r) / sin(tip%half_angle_rad)
                    end if
                    call surface_point(tip, s, width, surface_height, normal_r, normal_z)
                    ! Roundoff can place a nominally coincident intersection just above the node.
                    cuts(2,i,j) = max(epsilon(step), min(1.0_real64, (j * step - surface_height) / step))
                end do
            end do
            call solve_axisymmetric_laplace(potential, step, step, tolerance_v, max_sweeps, converged, fixed, cuts, &
                                            method, sweeps, mirror)
        else
            call solve_axisymmetric_laplace(potential, step, step, tolerance_v, max_sweeps, converged, fixed, &
                                            method=method, sweeps=sweeps, mirror=mirror)
        end if
        if (.not. converged) return

        ! On the apex the normal is axial. Use a second-order forward derivative into the vacuum.
        field = (-3 * potential(0,apex) + 4 * potential(0,apex+1) - potential(0,apex+2)) / (2 * step)
        beta = field / (voltage / (ubound(potential,2) * step))
        if (present(mesh)) call move_alloc(potential, mesh)
    end subroutine run_grid
end module tip_grid

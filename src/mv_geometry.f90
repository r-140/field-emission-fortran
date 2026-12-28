module mv_geometry
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite
    use geometry, only: surface_point, tip_arc_length
    use experiment_parameters, only: tip => grid_tip, anode_z_m, max_sweeps
    use tip_grid, only: run_grid, annular_gate
    use laplace, only: sor
    use normal_field, only: laplace_field, cone_corrected, curvature_corrected
    use emission, only: log_current_density
    use murphy_good, only: log_mg
    implicit none
    private
    public :: ring, solve_tip, sample_band, densities, radius, reference_v
    real(dp), parameter :: radius=tip%apex_radius_m, pi=acos(-1.0_dp), reference_v=400.0_dp
    type :: ring
        real(dp) :: s, area, field
    end type
contains
    subroutine solve_tip(name,cells,grid,pole)
        character(*), intent(in) :: name
        integer, intent(in) :: cells
        type(laplace_field), intent(out) :: grid
        real(dp), intent(out) :: pole
        real(dp) :: apex,beta
        integer :: nr
        logical :: ok
        type(sor) :: method
        type(annular_gate) :: gate
        if (cells<16 .or. mod(cells,2)/=0) error stop 'Use even resolution >=16'
        grid%step_m = radius/cells
        method%omega = 2.0_dp/(1+4*grid%step_m/anode_z_m)
        nr = 8*cells
        select case(name)
        case('gate','array')
            ! A circular reflecting cell approximates an interior array site.
            if (name=='array') nr = 3*cells
            gate = annular_gate(4.5_dp*radius,2*radius,reference_v/2)
            call run_grid(tip,reference_v,anode_z_m,cells,nr,.true.,1e-8_dp,max_sweeps,apex,beta,ok, &
                          grid%potential,method,mirror=.true.,gate=gate)
        case('cone')
            call run_grid(tip,reference_v,anode_z_m,cells,nr,.true.,1e-8_dp,max_sweeps,apex,beta,ok, &
                          grid%potential,method,mirror=.true.)
        case default
            error stop 'Unknown tip'
        end select
        if (.not.ok) error stop 'Laplace solve failed'
        allocate(grid%derivative,source=curvature_corrected(radius))
        pole = grid%evaluate(0.0_dp,tip%height_m,0.0_dp,1.0_dp)
        if (.not.ieee_is_finite(pole).or.pole<=0) error stop 'Invalid pole field'
    end subroutine

    subroutine sample_band(name,band,grid,rings)
        character(*), intent(in) :: name
        integer, intent(in) :: band
        type(laplace_field), intent(inout) :: grid
        type(ring), intent(out) :: rings(:)
        real(dp) :: a,b,ds,s,r,z,nr,nz,field,join
        integer :: i
        a = 0
        if (allocated(grid%derivative)) deallocate(grid%derivative)
        select case(name)
        case('disk')
            b = radius
        case('sphere')
            b = pi*radius/2
        case default
            join = radius*(pi/2-tip%half_angle_rad)
            if (band==1) then
                b = join
                allocate(grid%derivative,source=curvature_corrected(radius))
            else
                a = join
                b = tip_arc_length(tip)
                allocate(grid%derivative,source=cone_corrected(radius*cos(tip%half_angle_rad)))
            end if
        end select
        ! Midpoint quadrature in meridional arc length on each smooth band.
        ds = (b-a)/size(rings)
        do i=1,size(rings)
            s = a+(i-0.5_dp)*ds
            select case(name)
            case('disk')
                ! Uniform parallel plates, emitting disk only.
                r = s
                field = reference_v/anode_z_m
            case('sphere')
                ! Exact grounded hemisphere in an asymptotically uniform field.
                r = radius*sin(s/radius)
                field = 3*reference_v/anode_z_m*cos(s/radius)
            case default
                call surface_point(tip,s,r,z,nr,nz)
                field = grid%evaluate(r,z,nr,nz)
            end select
            if (.not.ieee_is_finite(field).or.field<0) error stop 'Invalid extracting field'
            ! Revolve the strip around the symmetry axis to obtain dA.
            rings(i) = ring(s,2*pi*r*ds,field)
        end do
    end subroutine

    function densities(field,phi) result(j)
        real(dp), intent(in) :: field,phi
        real(dp) :: j(2)
        ! Both laws use the very same normal field. Convert ln(J) to A/m².
        j = exp([log_current_density(field,phi),log_mg(field,phi)])
        if (.not.all(ieee_is_finite(j))) error stop 'Outside common emission domain'
    end function
end module

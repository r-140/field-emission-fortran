module geometry
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: rounded_tip, valid_tip, tip_arc_length, surface_point

    real(real64), parameter :: half_pi = acos(0.0_real64)

    !> Axisymmetric cone with a tangential spherical cap and base at z = 0.
    type :: rounded_tip
        real(real64) :: height_m       !! Cathode-to-apex height in meters.
        real(real64) :: apex_radius_m  !! Spherical cap radius in meters.
        real(real64) :: half_angle_rad !! Cone half-angle from the symmetry axis in radians.
    end type rounded_tip

contains

    !> Check finite dimensions, positive height and radius, and a half-angle
    !> strictly between zero and pi/2. The cap-to-cone junction must lie above z = 0.
    pure logical function valid_tip(tip)
        type(rounded_tip), intent(in) :: tip
        real(real64) :: cap_angle

        valid_tip = .false.
        if (.not. all(ieee_is_finite([tip%height_m, tip%apex_radius_m, tip%half_angle_rad]))) return
        if (tip%height_m <= 0.0_real64 .or. tip%apex_radius_m <= 0.0_real64) return
        if (tip%half_angle_rad <= 0.0_real64 .or. tip%half_angle_rad >= half_pi) return

        cap_angle = half_pi - tip%half_angle_rad
        valid_tip = tip%height_m > cap_height(tip, cap_angle)
    end function valid_tip

    !> Return the surface arc length in meters from the apex to z = 0.
    !> The caller must pass a tip accepted by valid_tip.
    pure function tip_arc_length(tip) result(length_m)
        type(rounded_tip), intent(in) :: tip
        real(real64) :: length_m, cap_angle, join_z_m

        cap_angle = half_pi - tip%half_angle_rad
        join_z_m = tip%height_m - cap_height(tip, cap_angle)
        length_m = tip%apex_radius_m * cap_angle + join_z_m / cos(tip%half_angle_rad)
    end function tip_arc_length

    !> Sample a valid tip at arc distance s_m from the apex in meters.
    !> The caller must ensure 0 <= s_m <= tip_arc_length(tip).
    !> Return cylindrical coordinates r_m and z_m in meters, and the radial
    !> and axial components of the outward unit normal into the vacuum.
    pure subroutine surface_point(tip, s_m, r_m, z_m, normal_r, normal_z)
        type(rounded_tip), intent(in) :: tip
        real(real64), intent(in) :: s_m
        real(real64), intent(out) :: r_m, z_m, normal_r, normal_z
        real(real64) :: cap_angle, join_s_m, angle, cone_s_m

        cap_angle = half_pi - tip%half_angle_rad
        join_s_m = tip%apex_radius_m * cap_angle

        if (s_m <= join_s_m) then
            angle = s_m / tip%apex_radius_m
            r_m = tip%apex_radius_m * sin(angle)
            z_m = tip%height_m - cap_height(tip, angle)
            normal_r = sin(angle)
            normal_z = cos(angle)
        else
            cone_s_m = s_m - join_s_m
            normal_r = cos(tip%half_angle_rad)
            normal_z = sin(tip%half_angle_rad)
            r_m = tip%apex_radius_m * normal_r + cone_s_m * normal_z
            z_m = tip%height_m - cap_height(tip, cap_angle) - cone_s_m * normal_r
        end if
    end subroutine surface_point

    pure function cap_height(tip, angle) result(height_m)
        type(rounded_tip), intent(in) :: tip
        real(real64), intent(in) :: angle
        real(real64) :: height_m

        height_m = tip%apex_radius_m * (2.0_real64 * sin(angle / 2.0_real64)**2)
    end function cap_height
end module geometry

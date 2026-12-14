!> Compile-time inputs for the two example experiments. SI units unless indicated.
module experiment_parameters
    use iso_fortran_env, only: real64
    use geometry, only: rounded_tip
    implicit none
    private
    public :: cap_tip, intervals, start_gv_m, increment_gv_m, field_steps
    public :: grid_tip, voltage_v, anode_z_m, resolutions, outer_radii, tolerance_v, max_sweeps

    real(real64), parameter :: radius_m = 100.0e-9_real64
    real(real64), parameter :: half_angle_rad = acos(-1.0_real64) / 12  ! 15 degrees

    ! Prescribed field sweep, including both endpoints.
    type(rounded_tip), parameter :: cap_tip = rounded_tip(10.0e-6_real64, radius_m, half_angle_rad)
    integer, parameter :: intervals = 8192, field_steps = 40
    real(real64), parameter :: start_gv_m = 3.0_real64, increment_gv_m = 0.05_real64

    ! Grounded tip. Heights measured from the cathode must be whole grid steps.
    type(rounded_tip), parameter :: grid_tip = rounded_tip(4 * radius_m, radius_m, half_angle_rad)
    real(real64), parameter :: anode_z_m = 6 * radius_m, voltage_v = 100.0_real64
    integer, parameter :: resolutions(*) = [8, 16, 24, 32] ! cells per apex radius
    integer, parameter :: outer_radii(*) = [8, 12, 16]      ! multiples of apex radius
    real(real64), parameter :: tolerance_v = 1.0e-10_real64
    integer, parameter :: max_sweeps = 100000
end module experiment_parameters

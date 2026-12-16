module parallel_plates
    use iso_fortran_env, only: real64
    implicit none
    private
    public :: electric_field
contains
    !> Signed extracting gradient dV/dz (V/m) for ideal plates, gap_m > 0.
    pure elemental real(real64) function electric_field(voltage_v, gap_m) result(field)
        real(real64), intent(in) :: voltage_v, gap_m
        field = voltage_v / gap_m
    end function electric_field
end module parallel_plates

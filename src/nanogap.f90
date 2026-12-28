module nanogap
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use emission, only: log_current_density
    use murphy_good, only: log_mg, scaled_field
    implicit none
    private
    public :: emitted_na, tungsten_ev
    ! Uniform W work function in eV, following Li et al. (2025), discussion of Fig. 3.
    ! https://doi.org/10.1038/s41467-025-60607-6 . No fit to the measured I-V curves.
    real(dp), parameter :: tungsten_ev = 4.5_dp
contains
    function emitted_na(volts,unit_field,area) result(current)
        real(dp), intent(in) :: volts,unit_field(:),area(:)
        real(dp) :: current(2),field,logs(2)
        integer :: i
        current = ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(area)==0 .or. size(area)/=size(unit_field)) return
        if (.not.ieee_is_finite(volts) .or. volts<0) return
        if (.not.all(ieee_is_finite(unit_field)) .or. .not.all(ieee_is_finite(area))) return
        if (any(unit_field<0) .or. any(area<=0)) return
        current = 0
        do i=1,size(area)
            ! Scale the shared unit-bias Laplace solution and convert V/nm to V/m.
            field = volts*unit_field(i)*1e9_dp
            if (field==0) cycle
            ! Reject the entire pair if any ring loses the tunnelling barrier.
            if (scaled_field(field,tungsten_ev)>=1) then
                current = ieee_value(0.0_dp,ieee_quiet_nan)
                return
            end if
            ! Local planar FN and cold MG return natural logs of J in A/m².
            logs = [log_current_density(field,tungsten_ev),log_mg(field,tungsten_ev)]
            ! Midpoint quadrature over exposed sphere and flank. Multiply by 2πr ds
            ! in nm², then convert A/m² × nm² to nA. The rear disk is excluded.
            current = current+exp(logs)*area(i)*1e-9_dp
        end do
    end function
end module

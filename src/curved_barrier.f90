module curved_barrier
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use emission, only: fn_a, fn_b
    implicit none
    private
    public :: barrier_terms
contains
    pure function barrier_terms(field_nm, phi, barrier_ev, weights_nm) result(terms)
        real(dp), intent(in) :: field_nm, phi, barrier_ev(:), weights_nm(:)
        real(dp) :: terms(3), action, t, log_j, wkb_nm
        terms = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not.all(ieee_is_finite([field_nm,phi]))) return
        if (min(field_nm,phi)<=0 .or. size(barrier_ev)==0) return
        if (size(barrier_ev)/=size(weights_nm)) return
        if (.not.all(ieee_is_finite(barrier_ev))) return
        if (.not.all(ieee_is_finite(weights_nm))) return
        if (any(barrier_ev<=0) .or. any(weights_nm<=0)) return
        ! WKB coefficient 2 sqrt(2 m_e e)/hbar in nm^-1 eV^-1/2,
        ! consistent with the elementary FN constant b in V/m/eV^(3/2).
        wkb_nm = 1.5_dp*fn_b*1e-9_dp
        ! Integrate between turning points; weights include the coordinate
        ! Jacobian dx/dtheta and the Gauss-Legendre angular weights (nm).
        action = wkb_nm*sum(weights_nm*sqrt(barrier_ev))
        ! Normalize the energy derivative dG/d(phi) by its triangular value.
        t = field_nm*sum(weights_nm/sqrt(barrier_ev))/(2*sqrt(phi))
        if (min(action,t)<=0 .or. .not.all(ieee_is_finite([action,t]))) return
        ! Cold free-electron tangent-supply approximation; local field in V/m.
        ! ln J = ln(a F^2/phi) - 2 ln t - G (G itself, not ln G).
        log_j = log(fn_a)+2*log(field_nm*1e9_dp)-log(phi)-2*log(t)-action
        terms = [action,t,log_j]
    end function
end module

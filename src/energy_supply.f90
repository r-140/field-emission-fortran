module energy_supply
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use emission, only: fn_a, fn_b
    implicit none
    private
    public :: supply_constant, energy_ratios, log_tangent_density
    ! Free-electron zero-temperature supply in A/(m² eV²), using the same
    ! elementary FN constants as emission.f90 (energy deficit in eV).
    real(dp), parameter :: supply_constant = fn_a*(1.5_dp*fn_b)**2
contains
    pure function log_tangent_density(g0, derivative) result(log_j)
        real(dp), intent(in) :: g0, derivative
        real(dp) :: log_j
        log_j = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not.all(ieee_is_finite([g0,derivative]))) return
        if (g0<0 .or. derivative<=0) return
        ! Analytic integral of epsilon exp(-G0-G' epsilon) over [0,infinity).
        log_j = log(supply_constant)-2*log(derivative)-g0
    end function

    pure function energy_ratios(g0,u,w,action,tu,tw) result(ratio)
        real(dp), intent(in) :: g0,u(:),w(:),action(:),tu(:),tw(:)
        real(dp) :: ratio(4), tangent(size(tu)), nonlinear(size(u)), delta(size(u))
        ratio = ieee_value(0.0_dp, ieee_quiet_nan)
        if (.not.ieee_is_finite(g0) .or. g0<0 .or. size(u)==0) return
        if (size(w)/=size(u) .or. size(action)/=size(u)) return
        if (size(tu)==0 .or. size(tu)/=size(tw)) return
        if (.not.all(ieee_is_finite(tu)) .or. .not.all(ieee_is_finite(tw))) return
        if (any(tu<=0) .or. any(tw<=0)) return
        if (.not.all(ieee_is_finite(u)) .or. .not.all(ieee_is_finite(w))) return
        if (.not.all(ieee_is_finite(action))) return
        if (any(u<=0) .or. any(w<=0) .or. any(action<g0-1e-9_dp)) return
        ! u = G'(0) * energy deficit, w = Gauss weights in u. Normalize the
        ! cold-supply integral by J_MG = Z exp(-G0)/(G'(0))^2. The scaled
        ! integrands remain resolved even when exp(-G0) underflows.
        delta = max(action-g0,0.0_dp)
        ! Tangent variants use the full assumed supply band, independently of
        ! the turning-point domain of the nonlinear barrier.
        tangent = tw*tu*exp(-tu)
        nonlinear = w*u*exp(-delta)
        ratio(1) = sum(tangent)
        ! Kemble transmission 1/(1+exp(G)) written without exp(+G).
        ratio(2) = sum(tangent/(1+exp(-g0-tu)))
        ratio(3) = sum(nonlinear)
        ratio(4) = sum(nonlinear/(1+exp(-action)))
    end function
end module

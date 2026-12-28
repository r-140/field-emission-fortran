module mv_error
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use materials, only: material
    use mv_sweep, only: comparison, with_law, with_barrier, evaluate, fn_law
    use murphy_good, only: log_mg
    implicit none
    private
    public :: sample, compare_at, refine, thresholds
    real(dp), parameter :: thresholds(*) = [1,5,10,50]
    type :: sample
        real(dp) :: field, f, fn, mg, decades, pct
        character(12) :: state
    end type
contains
    pure function compare_at(metal,field,floor_j) result(p)
        type(material), intent(in) :: metal
        real(dp), intent(in) :: field, floor_j
        type(sample) :: p
        type(comparison) :: row
        real(dp) :: d, nan
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        p = sample(field,nan,nan,nan,nan,nan,'unresolved')
        if (.not.all(ieee_is_finite([field,metal%work_function_ev,floor_j]))) return
        if (min(field,metal%work_function_ev,floor_j)<=0) return
        ! Convert prescribed local field from V/nm to V/m for both laws.
        row = with_law(with_barrier(evaluate(metal,field*1e9_dp,fn_law)),log_mg)
        p%f = row%barrier%f
        if (p%f>=1) then
            p%state = 'masked'
            return
        end if
        p%fn = row%barrier%base%log_j
        p%mg = row%second_log_j
        if (.not.all(ieee_is_finite([p%fn,p%mg]))) return
        ! Difference of natural logs gives ln(J_FN/J_MG) without forming either density.
        d = p%fn-p%mg
        p%decades = -d/log(10.0_dp)
        if (d>=log(huge(d)/100)) return
        ! Evaluate |exp(d)-1| accurately near equality via the half-angle identity.
        if (d < -1) then
            p%pct = 100*(1-exp(d))
        else
            p%pct = 200*abs(sinh(d/2))*exp(d/2)
        end if
        p%state = 'eligible'
        if (p%mg<log(floor_j)) p%state = 'below_floor'
    end function

    ! Bisect a strict sign change, recomputing the two laws at each midpoint.
    pure function refine(metal,left,right,floor_j,target) result(mid)
        type(material), intent(in) :: metal
        type(sample), intent(in) :: left,right
        real(dp), intent(in) :: floor_j,target
        type(sample) :: mid,a,b
        a = left
        b = right
        do
            mid = compare_at(metal,(a%field+b%field)/2,floor_j)
            if (mid%state/='eligible' .or. b%field-a%field<=1e-8_dp .or. mid%pct==target) return
            if ((mid%pct<target).eqv.(a%pct<target)) then
                a = mid
            else
                b = mid
            end if
        end do
    end function
end module

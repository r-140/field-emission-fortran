module mv_slopes
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use emission, only: fn_b
    use mv_sweep, only: fn_law
    use murphy_good, only: log_mg, scaled_field
    implicit none
    private
    public :: estimate, measure, analytic_fn, relative_error

    type :: estimate
        real(dp) :: slope(2), curvature(2), pct
        character(12) :: state
    end type
contains
    pure function analytic_fn(phi) result(s)
        real(dp), intent(in) :: phi
        real(dp) :: s
        ! Convert the triangular-barrier slope from V/m to V/nm.
        s = -fn_b*1e-9_dp*phi**1.5_dp
    end function

    pure function relative_error(fn,mg) result(pct)
        real(dp), intent(in) :: fn,mg
        real(dp) :: pct
        pct = ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([fn,mg]))) return
        if (mg/=0) pct = 100*abs((fn-mg)/mg)
    end function

    pure function measure(phi,field,width,n) result(r)
        real(dp), intent(in) :: phi,field,width
        integer, intent(in) :: n
        type(estimate) :: r
        real(dp) :: x,h,dx,f,lj(2),y(2),sum_xy(2),sum_xx,second(2),nan
        integer :: i
        logical :: low
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        r%state = 'unresolved'
        r%slope = nan
        r%curvature = nan
        r%pct = nan
        if (.not.all(ieee_is_finite([phi,field,width]))) return
        if (min(phi,field,width)<=0 .or. width>=1 .or. n<1) return
        ! Equal spacing in reciprocal field (nm/V), with n points per side.
        x = 1/field
        h = width*x/n
        sum_xy = 0
        sum_xx = 0
        second = 0
        low = .false.
        do i=-n,n
            dx = i*h
            ! Convert each sample to V/m for the two local emission kernels.
            f = 1e9_dp/(x+dx)
            if (scaled_field(f,phi)>=1) then
                r%state = 'masked'
                return
            end if
            lj = [fn_law(f,phi),log_mg(f,phi)]
            if (.not.all(ieee_is_finite(lj))) return
            ! Require MG density >= 1 A/m² throughout the stencil (MV-02 default).
            low = low.or.lj(2)<0
            ! Remove the F² prefactor using SI field values in the logarithm.
            y = lj-2*log(f)
            ! Symmetry centers the least-squares fit. For n=1 this is a central difference.
            sum_xy = sum_xy+dx*y
            sum_xx = sum_xx+dx**2
            ! Three-point second derivative only for the local stencil.
            if (n==1) second = second+(3*i*i-2)*y
        end do
        r%slope = sum_xy/sum_xx
        if (n==1) r%curvature = second/h**2
        r%pct = relative_error(r%slope(1),r%slope(2))
        if (ieee_is_finite(r%pct)) r%state = merge('below_floor','eligible   ',low)
    end function
end module

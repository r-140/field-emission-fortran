module space_charge
    use iso_fortran_env, only: dp=>real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    implicit none
    private
    public :: child_langmuir, transport_ratio, solve_planar_charge
    real(dp), parameter :: eps0=8.8541878128e-12_dp, e=1.602176634e-19_dp, me=9.1093837015e-31_dp
    abstract interface
        function log_current_law(field) result(log_j)
            import dp
            real(dp), intent(in) :: field
            real(dp) :: log_j
        end function
    end interface
contains
    pure function child_langmuir(voltage,gap_m) result(j)
        real(dp), intent(in) :: voltage,gap_m
        real(dp) :: j
        j=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([voltage,gap_m]))) return
        if (voltage<0.or.gap_m<=0) return
        ! Classical, nonrelativistic, zero-injection planar transport limit.
        j=4.0_dp/9*eps0*sqrt(2*e/me)*voltage**1.5_dp/gap_m**2
    end function

    pure function transport_ratio(theta) result(j)
        real(dp), intent(in) :: theta
        real(dp) :: j,s
        j=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(theta)) return
        if (theta<0.or.theta>1) return
        ! Exact j = J/J_CL on the monotone planar Poisson branch.
        ! Factorized expression avoids cancellation when theta approaches 1.
        s=sqrt(1+3*theta)
        j=3*(1-theta)*(1+s)**2/(4*(2+s))
    end function

    subroutine solve_planar_charge(law,voltage,gap_m,delta,log_l,log_p,status)
        procedure(log_current_law) :: law
        real(dp), intent(in) :: voltage,gap_m
        real(dp), intent(out) :: delta,log_l,log_p
        integer, intent(out) :: status
        real(dp) :: f,jcl,a,b,m,s,j,log_trial,approx
        integer :: k
        status=1
        delta=ieee_value(0.0_dp,ieee_quiet_nan)
        log_l=delta;log_p=delta
        if (.not.all(ieee_is_finite([voltage,gap_m]))) return
        if (voltage<=0.or.gap_m<=0) return
        f=voltage/gap_m
        jcl=child_langmuir(voltage,gap_m)
        log_l=law(f)
        if (.not.ieee_is_finite(log_l)) return
        ! Solve for deficit delta=1-Fc/F_L, not theta, to resolve small losses.
        approx=16.0_dp/27*exp(min(log_l-log(jcl),0.0_dp))
        if (approx<1e-12_dp) then
            delta=approx
            log_p=law((1-delta)*f)
            status=0
            return
        end if
        a=0;b=1
        do k=1,100
            m=a+(b-a)/2
            s=sqrt(4-3*m)
            j=3*m*(1+s)**2/(4*(2+s))
            log_trial=law((1-m)*f)
            if (.not.ieee_is_finite(log_trial)) return
            ! Compare log currents without overflow in the high-field limit.
            if (log_trial-log(jcl)>log(j)) then
                a=m
            else
                b=m
            end if
            if (b-a<=1e-15_dp) exit
        end do
        delta=(a+b)/2
        log_p=law((1-delta)*f)
        if (ieee_is_finite(log_p)) status=0
    end subroutine
end module

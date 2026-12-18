module murphy_good
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use emission, only: log_current_density, fn_a, fn_b
    implicit none
    private
    public :: log_mg, sn_factors, image_q, scaled_field, sn_roots_nm, log_corrected
    ! Classical image potential -Q/z, Q in eV nm.
    real(real64), parameter :: image_q = 0.35999113696_real64
contains
    pure function scaled_field(field,phi) result(f)
        real(real64), intent(in) :: field,phi
        real(real64) :: f
        ! Convert V/m to V/nm. At f=1 the barrier maximum reaches the Fermi level.
        f = 4*image_q*(field*1e-9_real64)/phi**2
    end function

    pure function sn_roots_nm(field,phi) result(z)
        real(real64), intent(in) :: field,phi
        real(real64) :: z(2),f,h
        z = ieee_value(0.0_real64,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([field,phi]))) return
        if (min(field,phi)<=0) return
        f = scaled_field(field,phi)
        if (f>=1) return
        ! Solve phi - F*z - Q/z = 0, rationalizing the smaller root.
        h = phi*(1+sqrt(1-f))
        z = [2*image_q/h,h/(2e-9_real64*field)]
    end function

    pure subroutine sn_factors(f,v,t)
        real(real64), intent(in) :: f
        real(real64), intent(out) :: v,t
        integer :: n
        real(real64) :: step
        real(real64) :: d,lo,angle,u,s,c
        integer :: i
        v = ieee_value(0.0_real64,ieee_quiet_nan)
        t = v
        if (.not.ieee_is_finite(f)) return
        if (f<0 .or. f>=1) return
        if (f==0) then
            v=1
            t=1
            return
        end if
        ! u=F*z/phi runs between the two scaled turning points.
        ! Resolve the inner turning point on the angular scale sqrt(f).
        n=ceiling(min(16384.0_real64,max(64.0_real64,16/sqrt(f))))
        step=acos(0.0_real64)/n
        d=sqrt(1-f)
        lo=f/(2*(1+d))
        v=0
        t=0
        ! Angular midpoint rule on [0,pi/2] removes both endpoint singularities.
        do i=1,n
            angle=(i-0.5_real64)*step
            s=sin(angle)
            c=cos(angle)
            u=sqrt(lo+d*s*s)
            ! Integrate the normalized barrier action and its energy derivative.
            v=v+(s*c)**2/u
            t=t+u
        end do
        v=3*(1-f)*step*v
        t=step*t
    end subroutine

    ! Requires positive field, work function and correction factors.
    pure function log_corrected(field,phi,v,t) result(lj)
        real(real64), intent(in) :: field,phi,v,t
        real(real64) :: lj,log_g
        ! Log of the positive WKB exponent G, including the barrier factor v.
        log_g=log(fn_b)+1.5_real64*log(phi)-log(field)+log(v)
        ! Subtract G from ln(A F^2 / phi) with the supply correction t^-2.
        lj=log(fn_a)+2*log(field)-log(phi)-2*log(t)-exp(log_g)
    end function

    pure function log_mg(field,phi) result(lj)
        real(real64), intent(in) :: field,phi
        real(real64) :: lj,v,t,f
        ! Preserve FN conventions for invalid inputs, zero field and exponent overflow.
        lj=log_current_density(field,phi)
        if (.not.ieee_is_finite(lj)) return
        f=scaled_field(field,phi)
        if (f>=1) then
            lj=ieee_value(0.0_real64,ieee_quiet_nan)
            return
        end if
        call sn_factors(f,v,t)
        lj=log_corrected(field,phi,v,t)
    end function
end module

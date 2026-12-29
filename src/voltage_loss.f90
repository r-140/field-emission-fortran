module voltage_loss
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    implicit none
    private
    public :: terminal_voltage, shank_resistance, solve_voltage, voltage_at_current
    abstract interface
        function current_law(v) result(i)
            import dp
            real(dp), intent(in) :: v
            real(dp) :: i
        end function
    end interface
contains
    pure function terminal_voltage(vacuum_v, delta_v, resistance_ohm, current_a) result(v)
        real(dp), intent(in) :: vacuum_v, delta_v, resistance_ohm, current_a
        real(dp) :: v
        ! The vacuum bias plus contact potential plus the Ohmic voltage drop.
        v = vacuum_v + delta_v + resistance_ohm*current_a
    end function

    pure function shank_resistance(rho_ohm_m, neck_m, base_m, length_m) result(r)
        real(dp), intent(in) :: rho_ohm_m, neck_m, base_m, length_m
        real(dp) :: r
        r=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.all(ieee_is_finite([rho_ohm_m,neck_m,base_m,length_m]))) return
        if (rho_ohm_m<0.or.neck_m<=0.or.base_m<=0.or.length_m<0) return
        ! Axial one-dimensional resistance integral rho*dz/(pi*r(z)^2)
        ! over a conical frustum; also exact for the cylindrical limit.
        r=rho_ohm_m*length_m/(acos(-1.0_dp)*neck_m*base_m)
    end function

    subroutine solve_voltage(law,lo,hi,applied,delta,resistance,vacuum,current,status)
        procedure(current_law) :: law
        real(dp), intent(in) :: lo,hi,applied,delta,resistance
        real(dp), intent(out) :: vacuum,current
        integer, intent(out) :: status
        ! Solve the circuit in voltage space. For positive R and a monotone
        ! current law, Vvac + R I(Vvac) + delta is strictly increasing.
        call bisect(law,lo,hi,applied,delta,resistance,.false.,vacuum,current,status)
    end subroutine

    subroutine voltage_at_current(law,lo,hi,target,vacuum,current,status)
        procedure(current_law) :: law
        real(dp), intent(in) :: lo,hi,target
        real(dp), intent(out) :: vacuum,current
        integer, intent(out) :: status
        ! Inverse experiment: determine voltage at prescribed emission current.
        call bisect(law,lo,hi,target,0.0_dp,0.0_dp,.true.,vacuum,current,status)
    end subroutine

    subroutine bisect(law,lo,hi,target,delta,resistance,inverse,vacuum,current,status)
        procedure(current_law) :: law
        real(dp), intent(in) :: lo,hi,target,delta,resistance
        logical, intent(in) :: inverse
        real(dp), intent(out) :: vacuum,current
        integer, intent(out) :: status
        real(dp) :: a,b,m,ia,ib,im,fa,fb,fm,eps
        integer :: k
        vacuum=ieee_value(0.0_dp,ieee_quiet_nan)
        current=vacuum
        status=2 ! Invalid input or invalid current law.
        if (.not.all(ieee_is_finite([lo,hi,target,delta,resistance]))) return
        if (lo<=0.or.hi<=lo.or.resistance<0.or.(inverse.and.target<=0)) return
        a=lo; b=hi
        ia=law(a); ib=law(b)
        if (.not.all(ieee_is_finite([ia,ib]))) return
        if (ia<0.or.ib<ia) return
        fa=residual(a,ia); fb=residual(b,ib)
        if (.not.all(ieee_is_finite([fa,fb]))) return
        eps=32*epsilon(1.0_dp)*max(abs(target),tiny(1.0_dp))
        status=1 ! Root outside the validated interval: never extrapolate.
        if (fa>eps.or.fb< -eps) return
        status=0
        if (abs(fa)<=eps) then
            vacuum=a; current=ia; return
        else if (abs(fb)<=eps) then
            vacuum=b; current=ib; return
        end if
        do k=1,100
            m=a+(b-a)/2
            im=law(m)
            if (.not.ieee_is_finite(im).or.im<0) then
                status=2; return
            end if
            fm=residual(m,im)
            if (.not.ieee_is_finite(fm)) then
                status=2; return
            end if
            if (abs(fm)<=eps.or.b-a<=1e-12_dp*max(1.0_dp,abs(m))) then
                vacuum=m; current=im; return
            end if
            if (fm>0) then
                b=m
            else
                a=m
            end if
        end do
        status=2
    contains
        pure function residual(v,i) result(f)
            real(dp), intent(in) :: v,i
            real(dp) :: f
            if (inverse) then
                f=i-target
            else
                f=terminal_voltage(v,delta,resistance,i)-target
            end if
        end function
    end subroutine
end module

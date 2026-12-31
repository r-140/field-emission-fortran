! Independent scalar ring potential for MV-08B.5. No field derivatives
! or trajectories are imported from the production C evaluator.
module mv08b5_potential
    use iso_c_binding, only: dp=>c_double, c_int
    implicit none
    private
    public :: b5_drop
contains
    pure function kernel(r,s,dz,soft) result(k)
        real(dp), intent(in) :: r,s,dz,soft
        real(dp) :: k,a,b,d2,den,tmp
        integer :: i
        ! Angular average via K(m)=pi/[2 AGM(1,sqrt(1-m))].
        ! The source weights already include the azimuthal normalization.
        d2=dz**2+soft**2
        den=(r+s)**2+d2
        a=1
        b=sqrt(((r-s)**2+d2)/den)
        do i=1,20
            if (abs(a-b)<4*epsilon(a)*a) exit
            tmp=(a+b)/2
            b=sqrt(a*b)
            a=tmp
        end do
        k=acos(0.0_dp)/(a*sqrt(den))
    end function

    subroutine b5_drop(n,m,gap,volts,r,z,s,h,soft,w,out) bind(c)
        integer(c_int),value :: n,m
        real(dp),value :: gap,volts
        real(dp),intent(in) :: r(n),z(n),s(m),h(m),soft(m),w(m)
        real(dp),intent(out) :: out(n)
        real(dp) :: total,ri
        integer :: i,j
        do i=1,n
            total=0
            ri=abs(r(i))
            do j=1,m
                ! Subtract the reflected ring to impose the anode potential.
                total=total+w(j)*(kernel(ri,s(j),z(i)-h(j),soft(j)) &
                                  -kernel(ri,s(j),z(i)+h(j)-2*gap,soft(j)))
            end do
            out(i)=volts-total
        end do
    end subroutine
end module

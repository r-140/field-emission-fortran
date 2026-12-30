! Independent MV-08B.4 check. Input rows carry law, phi (eV), voltage (V),
! gap (nm), cap count. For n>0 the next record holds n normal fields (V/nm).
program mv08b4_reference
    use iso_fortran_env, only: dp=>real64, iostat_end
    use ieee_arithmetic, only: ieee_is_finite
    use emission, only: log_current_density, fn_b
    use murphy_good, only: log_mg, sn_factors, scaled_field
    use energy_supply, only: supply_constant
    use space_charge, only: child_langmuir
    implicit none
    integer :: law,n,ios
    real(dp) :: phi,v,gap,theta,jl,jp,total
    real(dp), allocatable :: fields(:)
    do
        read(*,*,iostat=ios) law,phi,v,gap,n
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'invalid reference input'
        if (min(phi,v,gap)<=0 .or. n<0 .or. law<1 .or. law>3) error stop 'invalid domain'
        if (n>0) then
            if (law>2) error stop 'local cap integration only supports FN and planar MG'
            allocate(fields(n))
            read(*,*) fields
            total=cap_current(fields)
            write(*,'(es26.17e3)') total
            deallocate(fields)
        else
            call planar(theta,jl,jp)
            write(*,'(3(es26.17e3,1x))') theta,jl,jp
        end if
    end do
contains
    function density(field) result(lj)
        real(dp),intent(in) :: field
        real(dp) :: lj,eps,h,t,u,action,trans,moment,factor,unused
        integer :: k
        ! Same assumed supply span as EV-04C, not a measured Fermi energy.
        real(dp),parameter :: band=10.0_dp
        integer,parameter :: steps=256
        if (field<=0 .or. scaled_field(field,phi)>=1) error stop 'outside SN domain'
        select case(law)
        case(1)
            lj=log_current_density(field,phi)
        case(2)
            lj=log_mg(field,phi)
        case default
            ! Direct cold supply integral of eps*T(eps) in eV^2. Transform
            ! eps=band*u^2 to resolve the Fermi edge and use Simpson weights.
            h=1.0_dp/steps
            moment=0
            do k=1,steps
                u=h*k
                eps=band*u*u
                ! SN action at shifted barrier height, followed by Kemble T.
                call sn_factors(scaled_field(field,phi+eps),factor,unused)
                action=fn_b*(phi+eps)**1.5_dp*factor/field
                t=exp(-action)
                trans=t/(1+t)
                moment=moment+merge(1,merge(4,2,mod(k,2)==1),k==steps)*eps*trans*2*band*u
            end do
            lj=log(supply_constant*moment*h/3)
        end select
        if (.not.ieee_is_finite(lj)) error stop 'invalid log current'
    end function

    subroutine planar(ratio,log_l,log_p)
        real(dp),intent(out) :: ratio,log_l,log_p
        real(dp) :: left,right,f0,jcl,j,x,t,step
        integer :: i
        integer,parameter :: steps=256
        integer :: k
        ! Use SI field and the classical Child-Langmuir density. Find the
        ! cathode field ratio by requiring the integrated distance to equal d.
        f0=v/(gap*1.e-9_dp)
        jcl=child_langmuir(v,gap*1.e-9_dp)
        log_l=density(f0)
        left=0
        right=1
        step=1.0_dp/steps
        do i=1,48
            ratio=(left+right)/2
            j=exp(density(f0*ratio))/jcl
            ! First integral of planar Poisson with U/V=t^4, Simpson on
            ! [0,1]. Zero injection speed and monotone potential are assumed.
            x=0
            do k=1,steps
                t=k*step
                x=x+merge(1,merge(4,2,mod(k,2)==1),k==steps)*4*t**3/sqrt(ratio**2+16*j*t*t/9)
            end do
            if (x*step/3>1) then
                left=ratio
            else
                right=ratio
            end if
        end do
        ratio=(left+right)/2
        log_p=density(f0*ratio)
    end subroutine

    function cap_current(f) result(current)
        real(dp),intent(in) :: f(:)
        real(dp) :: current,pi,da,ds,mid_r,area
        integer :: k
        ! EV-02 Li-type pilot geometry in nm, 135 degree cap as in ev02_field.py.
        real(dp),parameter :: radius=4.0_dp
        pi=acos(-1.0_dp)
        da=0.75_dp*pi/size(f)
        ds=2*radius*sin(da/2)
        current=0
        do k=1,size(f)
            ! Revolved polygonal panel area. Sum J[A/m^2]*area[nm^2] in nA.
            mid_r=radius*(sin(da*k)+sin(da*(k-1)))/2
            area=2*pi*mid_r*ds
            current=current+area*exp(density(f(k)*1.e9_dp))*1.e-9_dp
        end do
    end function
end program

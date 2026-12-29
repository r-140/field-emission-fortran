program ev05
    use iso_fortran_env, only: dp => real64, iostat_end
    use ieee_arithmetic, only: ieee_quiet_nan, ieee_value
    use voltage_loss, only: solve_voltage, voltage_at_current
    implicit none
    integer :: input, output, ios, key, mode, n, j, status
    real(dp) :: target, delta, resistance, vacuum, current, lo, hi
    real(dp), allocatable :: knots(:), c(:,:)
    character(4096) :: path
    if (command_argument_count()/=2) error stop 'Usage: ev05 voltage.txt results.txt'
    call get_command_argument(1,path)
    open(newunit=input,file=trim(path),status='old',action='read')
    call get_command_argument(2,path)
    open(newunit=output,file=trim(path),status='replace',action='write')
    do
        read(input,*,iostat=ios) key,mode,n,target,delta,resistance
        if (ios==iostat_end) exit
        if (ios/=0.or.n<2.or.(mode/=0.and.mode/=1)) error stop 'Invalid voltage header'
        allocate(knots(n),c(4,n-1))
        read(input,*) knots
        do j=1,n-1
            read(input,*) c(:,j)
        end do
        lo=1/knots(n); hi=1/knots(1)
        if (mode==0) then
            call solve_voltage(law,lo,hi,target,delta,resistance,vacuum,current,status)
        else
            call voltage_at_current(law,lo,hi,target,vacuum,current,status)
        end if
        write(output,'(i0,1x,i0,1x,2(es25.16e3,1x))') key,status,vacuum,current
        deallocate(knots,c)
    end do
contains
    function law(v) result(i)
        real(dp), intent(in) :: v
        real(dp) :: i,x,t
        integer :: j
        ! The monotone PCHIP coefficients of ln(I in nA) against 1/V are
        ! generated from the direct emission calculations in Python.
        ! No extrapolation: tolerate only roundoff at exact endpoints.
        x=1/v
        i=ieee_value(0.0_dp,ieee_quiet_nan)
        if (x<knots(1)*(1-1e-14_dp).or.x>knots(n)*(1+1e-14_dp)) return
        x=max(knots(1),min(knots(n),x))
        j=1
        do while(j<n-1)
            if (x<=knots(j+1)) exit
            j=j+1
        end do
        t=x-knots(j)
        ! Horner evaluation and nA to A conversion.
        i=exp(((c(1,j)*t+c(2,j))*t+c(3,j))*t+c(4,j))*1e-9_dp
    end function
end program

program ev04c
    use iso_fortran_env, only: dp => real64, iostat_end
    use energy_supply, only: energy_ratios, log_tangent_density
    implicit none
    integer :: input, output, ios, key, n, m, i
    real(dp) :: g0, derivative
    real(dp), allocatable :: u(:),w(:),action(:),tu(:),tw(:)
    character(4096) :: path
    if (command_argument_count()/=2) error stop 'Usage: ev04c supply.txt results.txt'
    call get_command_argument(1,path)
    open(newunit=input,file=trim(path),status='old',action='read')
    call get_command_argument(2,path)
    open(newunit=output,file=trim(path),status='replace',action='write')
    do
        read(input,*,iostat=ios) key,n,m,g0,derivative
        if (ios==iostat_end) exit
        if (ios/=0 .or. n<1 .or. m<1) error stop 'Invalid energy quadrature header'
        allocate(u(n),w(n),action(n),tu(m),tw(m))
        do i=1,n
            read(input,*) u(i),w(i),action(i)
        end do
        do i=1,m
            read(input,*) tu(i),tw(i)
        end do
        write(output,'(i0,1x,5(es25.16e3,1x))') key,log_tangent_density(g0,derivative), &
            energy_ratios(g0,u,w,action,tu,tw)
        deallocate(u,w,action,tu,tw)
    end do
end program

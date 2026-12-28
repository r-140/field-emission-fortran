program ev02
    use iso_fortran_env, only: dp => real64
    use nanogap, only: emitted_na
    implicit none
    real(dp), allocatable :: field(:),area(:)
    real(dp) :: voltage
    integer :: input,output,ios,gap,n,m,i
    character(4096) :: path
    if (command_argument_count()/=2) error stop 'Usage: ev02 panels.txt predictions.txt'
    call get_command_argument(1,path)
    open(newunit=input,file=trim(path),status='old',action='read')
    call get_command_argument(2,path)
    open(newunit=output,file=trim(path),status='replace',action='write')
    do
        read(input,*,iostat=ios) gap,n,m
        if (is_iostat_end(ios)) exit
        if (ios/=0) error stop 'Invalid panel file'
        if (n<1.or.m<1) error stop 'Empty sweep'
        allocate(field(n),area(n))
        do i=1,n
            read(input,*) field(i),area(i)
        end do
        do i=1,m
            read(input,*) voltage
            write(output,'(2(i0,1x),3(es25.16e3,1x))') gap,n,voltage,emitted_na(voltage,field,area)
        end do
        deallocate(field,area)
    end do
end program

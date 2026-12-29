program ev04
    use iso_fortran_env, only: dp => real64, iostat_end
    use curved_barrier, only: barrier_terms
    implicit none
    integer :: input, output, ios, key, n, i
    real(dp) :: field_nm, phi
    real(dp), allocatable :: h(:), w(:)
    character(4096) :: path
    if (command_argument_count()/=2) error stop 'Usage: ev04 quadrature.txt results.txt'
    call get_command_argument(1,path)
    open(newunit=input,file=trim(path),status='old',action='read')
    call get_command_argument(2,path)
    open(newunit=output,file=trim(path),status='replace',action='write')
    do
        read(input,*,iostat=ios) key,n,field_nm,phi
        if (ios==iostat_end) exit
        if (ios/=0.or.n<1) error stop 'Invalid barrier quadrature header'
        allocate(h(n),w(n))
        do i=1,n
            read(input,*) h(i),w(i)
        end do
        write(output,'(i0,1x,3(es25.16e3,1x))') key,barrier_terms(field_nm,phi,h,w)
        deallocate(h,w)
    end do
end program

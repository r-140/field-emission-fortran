program ev06
    use iso_fortran_env, only: dp=>real64, iostat_end
    use emission, only: log_current_density
    use murphy_good, only: log_mg
    use space_charge, only: solve_planar_charge
    implicit none
    integer :: input,output,ios,key,mode,status
    real(dp) :: v,d,phi,delta,ll,lp
    character(4096) :: path
    if (command_argument_count()/=2) error stop 'Usage: ev06 planar-input.txt planar-output.txt'
    call get_command_argument(1,path)
    open(newunit=input,file=trim(path),status='old',action='read')
    call get_command_argument(2,path)
    open(newunit=output,file=trim(path),status='replace',action='write')
    do
        read(input,*,iostat=ios) key,mode,v,d,phi
        if (ios==iostat_end) exit
        if (ios/=0.or.(mode/=1.and.mode/=2)) error stop 'Invalid planar row'
        call solve_planar_charge(law,v,d,delta,ll,lp,status)
        write(output,'(i0,1x,i0,1x,3(es25.16e3,1x))') key,status,delta,ll,lp
    end do
contains
    function law(field) result(lj)
        real(dp), intent(in) :: field
        real(dp) :: lj
        if (mode==1) then
            lj=log_current_density(field,phi)
        else
            lj=log_mg(field,phi)
        end if
    end function
end program

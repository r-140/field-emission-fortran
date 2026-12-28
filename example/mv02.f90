program mv02
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite
    use materials, only: material, metals
    use mv_error
    implicit none
    real(dp) :: floor_j
    integer :: i, ios
    character(80) :: arg
    character(*), parameter :: usage = 'Usage: mv02 [positive J_min in A/m^2]'
    floor_j = 1.0_dp
    if (command_argument_count()>1) error stop usage
    if (command_argument_count()==1) then
        call get_command_argument(1,arg,status=ios)
        if (ios/=0 .or. verify(trim(adjustl(arg)),'0123456789.+-EeDd')/=0) error stop usage
        read(arg,*,iostat=ios) floor_j
        if (ios/=0) error stop usage
        if (.not.ieee_is_finite(floor_j)) error stop usage
        if (floor_j<=0) error stop usage
    end if
    print '(a)', 'metal,phi_ev,field_v_nm,f,ln_j_fn,ln_j_mg,log10_mg_fn,error_pct,floor_a_m2,target_pct,state'
    do i=1,size(metals)
        call sweep(metals(i))
    end do
    ! Hypothetical uniform work functions in eV on the MV-01.2 grid.
    do i=20,60
        call sweep(material('--',i/10.0_dp))
    end do
contains
    subroutine sweep(metal)
        type(material), intent(in) :: metal
        type(sample) :: prev,p
        integer :: k,j
        real(dp) :: t
        prev%state = 'start'
        do k=1,100
            p = compare_at(metal,k/10.0_dp,floor_j)
            call emit(metal,p,0.0_dp)
            if (p%state=='eligible') then
                do j=1,size(thresholds)
                    t = thresholds(j)
                    if (p%pct==t) call emit(metal,p,t)
                    if (prev%state/='eligible') cycle
                    if ((prev%pct-t)*(p%pct-t)<0) call emit(metal,refine(metal,prev,p,floor_j,t),t)
                end do
            end if
            prev = p
        end do
    end subroutine

    subroutine emit(metal,p,target)
        type(material), intent(in) :: metal
        type(sample), intent(in) :: p
        real(dp), intent(in) :: target
        print '(a,9(",",es24.16e3),",",a)', trim(metal%symbol),metal%work_function_ev,p%field,p%f, &
            p%fn,p%mg,p%decades,p%pct,floor_j,target,trim(p%state)
    end subroutine
end program

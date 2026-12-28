program mv03
    use iso_fortran_env, only: dp => real64
    use materials, only: metals,material
    use mv_slopes
    use murphy_good, only: scaled_field,image_q,log_mg
    use mv_sweep, only: fn_law
    implicit none
    integer :: m,k
    real(dp) :: phi
    print '(a)', 'metal,phi_ev,grid,field_v_nm,f,y_fn,y_mg,method,half_width,s_fn,s_mg,error_pct,c_fn,c_mg,state'
    do m=1,size(metals)
        call sweep(metals(m))
        phi = metals(m)%work_function_ev
        ! Invert f = 4 Q F / phi² to compare metals at exactly matched scaled fields.
        do k=15,40
            call report(metals(m),'scaled',k*0.01_dp*phi**2/(4*image_q))
        end do
    end do
    ! Hypothetical uniform work functions (eV) from the MV-01.2 grid.
    do k=20,60
        call sweep(material('--',k/10.0_dp))
    end do
contains
    subroutine sweep(metal)
        type(material), intent(in) :: metal
        integer :: i
        do i=1,100
            call report(metal,'field',i/10.0_dp)
        end do
    end subroutine

    subroutine report(metal,grid,field)
        type(material), intent(in) :: metal
        character(*), intent(in) :: grid
        real(dp), intent(in) :: field
        real(dp), parameter :: widths(*) = [0.005_dp,0.01_dp,0.05_dp,0.10_dp]
        integer, parameter :: counts(*) = [1,1,4,4]
        integer :: j
        real(dp) :: work,si,y(2)
        type(estimate) :: r
        work = metal%work_function_ev
        si = field*1e9_dp
        ! Central FN plot ordinates use natural logs and SI field values.
        y = [fn_law(si,work),log_mg(si,work)]-2*log(si)
        do j=1,size(widths)
            r = measure(work,field,widths(j),counts(j))
            print '(a,",",f5.2,",",a,4(",",es24.16e3),",",a,6(",",es24.16e3),",",a)', &
                trim(metal%symbol),work,grid,field,scaled_field(si,work),y,merge('diff','fit ',counts(j)==1), &
                widths(j),r%slope,r%pct,r%curvature,trim(r%state)
        end do
    end subroutine
end program

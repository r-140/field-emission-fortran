program test_mv01
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_nan
    use materials, only: material, metals
    use murphy_good, only: log_mg, image_q
    use emission, only: log_current_density
    use cap_current, only: integrate_cap, cosine_field
    use experiment_parameters, only: cap_tip, intervals
    use mv_sweep
    implicit none
    ! c90536f, uniform polycrystalline W from materials, ln(J in A/m^2) at 3, 6, 9 GV/m.
    real(dp), parameter :: fn(*) = [6.6468056524581094_dp,19.082612993493857_dp,23.576714203015513_dp]
    real(dp), parameter :: mg(*) = [12.438670465980170_dp,24.262286009101331_dp,28.396151486154857_dp]
    type(local_result) :: base
    type(comparison) :: row, other
    type(cosine_field) :: model
    integer :: w,i
    real(dp) :: field, phi, current
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    do i=1,100
        field = i*1e8_dp
        base = evaluate(metals(w),field,fn_law)
        row = with_law(with_barrier(base),log_mg)
        if (.not.row%barrier%tunnelling) error stop 'Unexpected W mask'
        associate (raw => row%barrier%base)
            if (raw%field_v_m/=field .or. raw%metal%symbol/='W' .or. raw%metal%work_function_ev/=phi) &
                error stop 'Changed input'
            if (raw%log_j/=log_current_density(field,phi)) error stop 'Changed FN'
        end associate
        other = with_law(with_barrier(evaluate(material('--',phi),field,fn_law)),log_mg)
        if (other%barrier%base%log_j/=base%log_j .or. other%second_log_j/=row%second_log_j) error stop 'Label dependence'
        if (mod(i,30)==0) then
            if (.not.(abs(base%log_j-fn(i/30))<1e-11_dp)) error stop 'W FN reference'
            if (.not.(abs(row%second_log_j-mg(i/30))<1e-10_dp)) error stop 'W MG reference'
        end if
    end do
    ! Original cap_sweep midpoint integral over the W cap at a prescribed cosine field.
    model%apex_v_m = 3e9_dp
    current = integrate_cap(cap_tip,phi,intervals,model)
    if (.not.(abs(current/1.8647943569565767e-12_dp-1)<1e-10_dp)) error stop 'W cap current'
    ! Synthetic uniform work function of 2 eV, lower endpoint of MV-01.
    phi = 2.0_dp
    do i=0,1
        field = (phi**2/(4*image_q)+i)*1e9_dp
        row = with_law(with_barrier(evaluate(material('--',phi),field,fn_law)),log_mg)
        if (row%barrier%tunnelling .or. .not.ieee_is_nan(row%second_log_j)) error stop 'Suppressed barrier'
        if (.not.all(ieee_is_nan(row%barrier%roots_nm))) error stop 'Suppressed roots'
        if (row%barrier%base%log_j/=log_current_density(field,phi)) error stop 'Masked raw FN'
    end do
end program

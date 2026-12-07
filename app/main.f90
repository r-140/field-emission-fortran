program planar_emitter
    use iso_fortran_env, only: real64, error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use emission, only: log_current_density
    implicit none

    real(real64) :: field_v_m, work_function_ev, log_j

    if (command_argument_count() /= 2) then
        write (error_unit, '(a)') 'Usage: field-emission-fortran FIELD_V_M WORK_FUNCTION_EV'
        stop 1
    end if

    field_v_m = read_number(1, 'FIELD_V_M')
    work_function_ev = read_number(2, 'WORK_FUNCTION_EV')

    if (field_v_m < 0.0_real64 .or. work_function_ev <= 0.0_real64) then
        write (error_unit, '(a)') 'The field must be nonnegative and the work function must be positive.'
        stop 1
    end if

    log_j = log_current_density(field_v_m, work_function_ev)
    print '(a)', 'field_v_m,work_function_ev,log10_current_density_a_m2'
    print '(es24.16e3,a,es24.16e3,a,es24.16e3)', &
        field_v_m, ',', work_function_ev, ',', log_j / log(10.0_real64)

contains

    function read_number(index, name) result(value)
        integer, intent(in) :: index
        character(*), intent(in) :: name
        character(:), allocatable :: argument
        integer :: length, status
        real(real64) :: value

        call get_command_argument(index, length=length, status=status)
        if (status == 0 .and. length > 0) then
            allocate(character(length) :: argument)
            call get_command_argument(index, value=argument, status=status)
            if (status == 0 .and. verify(argument, '0123456789.+-EeDd') == 0) then
                read (argument, *, iostat=status) value
                if (status == 0) then
                    if (ieee_is_finite(value)) return
                end if
            end if
        end if

        write (error_unit, '(a)') name // ' must be a finite number.'
        stop 1
    end function read_number

end program planar_emitter

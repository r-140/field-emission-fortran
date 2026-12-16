program test_parallel_plates
    use iso_fortran_env, only: real64, error_unit
    use parallel_plates, only: electric_field
    use testdrive, only: run_testsuite, new_unittest, unittest_type, error_type, check
    implicit none

    type :: plate_case
        real(real64) :: voltage_v, gap_m, expected_v_m
    end type
    type(plate_case), parameter :: cases(*) = [ &
        plate_case(100.0_real64, 100e-9_real64, 1e9_real64), &
        plate_case(100.0_real64, 200e-9_real64, 5e8_real64), &
        plate_case(100.0_real64, 500e-9_real64, 2e8_real64), &
        plate_case(1000.0_real64, 1e-3_real64, 1e6_real64), &
        plate_case(0.0_real64, 100e-9_real64, 0.0_real64), &
        plate_case(-100.0_real64, 100e-9_real64, -1e9_real64)]
    integer :: failures

    failures = 0
    call run_testsuite(collect, error_unit, failures)
    if (failures /= 0) error stop 1
contains
    subroutine collect(tests)
        type(unittest_type), allocatable, intent(out) :: tests(:)
        allocate(tests(2))
        tests(1) = new_unittest("Reference gradients", reference_fields)
        tests(2) = new_unittest("Voltage and gap scaling", scaling)
    end subroutine

    subroutine reference_fields(error)
        type(error_type), allocatable, intent(out) :: error
        integer :: i
        real(real64) :: actual
        character(120) :: label
        do i = 1, size(cases)
            actual = electric_field(cases(i)%voltage_v, cases(i)%gap_m)
            write(label,'(a,es12.4,a,es12.4,a)') "U=", cases(i)%voltage_v, " V, gap=", cases(i)%gap_m, " m"
            call check(error, actual, cases(i)%expected_v_m, trim(label), &
                       thr=1e-12_real64 * max(1.0_real64, abs(cases(i)%expected_v_m)))
            if (allocated(error)) return
        end do
    end subroutine

    subroutine scaling(error)
        type(error_type), allocatable, intent(out) :: error
        real(real64), parameter :: u = 37.0_real64, d = 73e-9_real64
        real(real64) :: f
        f = electric_field(u, d)
        call check(error, electric_field(2*u, d), 2*f, "Double voltage", thr=1e-12_real64*f)
        if (allocated(error)) return
        call check(error, electric_field(u, 2*d), f/2, "Double gap", thr=1e-12_real64*f)
    end subroutine
end program test_parallel_plates

module mv_series
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use materials, only: material, metals
    use murphy_good, only: log_mg
    use mv_sweep
    implicit none
    private
    public :: experiment, series, material_grid, phi_grid, write_csv

    type, abstract :: experiment
    contains
        procedure(run_rows), deferred :: run
    end type

    type, extends(experiment) :: material_grid
    contains
        procedure :: run => run_materials
    end type

    type, extends(experiment) :: phi_grid
    contains
        procedure :: run => run_phi
    end type

    ! Binary composition preserves order and permits nesting of arbitrary length.
    type, extends(experiment) :: series
        class(experiment), allocatable :: first, second
    contains
        procedure :: run => run_series
    end type

    abstract interface
        subroutine run_rows(self,unit)
            import experiment
            class(experiment), intent(in) :: self
            integer, intent(in) :: unit
        end subroutine
    end interface
contains
    subroutine write_csv(job,unit)
        class(experiment), intent(in) :: job
        integer, intent(in) :: unit
        write(unit,'(a)') 'metal,phi_ev,field_v_nm,f,tunnelling,z1_nm,z2_nm,ln_j_fn,ln_j_mg'
        call job%run(unit)
    end subroutine

    recursive subroutine run_series(self,unit)
        class(series), intent(in) :: self
        integer, intent(in) :: unit
        if (allocated(self%first)) call self%first%run(unit)
        if (allocated(self%second)) call self%second%run(unit)
    end subroutine

    subroutine run_materials(self,unit)
        class(material_grid), intent(in) :: self
        integer, intent(in) :: unit
        integer :: i
        do i=1,size(metals)
            call sweep(metals(i),unit)
        end do
    end subroutine

    subroutine run_phi(self,unit)
        class(phi_grid), intent(in) :: self
        integer, intent(in) :: unit
        integer :: i
        ! Hypothetical uniform work functions in eV from the MV-01 roadmap.
        do i=20,60
            call sweep(material('--',i/10.0_dp),unit)
        end do
    end subroutine

    subroutine sweep(metal,unit)
        integer, intent(in) :: unit
        type(material), intent(in) :: metal
        type(comparison) :: row
        integer :: k
        real(dp) :: fn
        do k=1,100
            ! Prescribed normal field in steps of 0.1 V/nm, converted to V/m.
            row = with_law(with_barrier(evaluate(metal,k*1e8_dp,fn_law)),log_mg)
            associate (b => row%barrier)
                ! Mask both CSV columns outside the comparison domain. Keep raw FN intact.
                fn = merge(b%base%log_j,ieee_value(0.0_dp,ieee_quiet_nan),b%tunnelling)
                write(unit,'(a,3(",",es24.16e3),",",l1,4(",",es24.16e3))') trim(metal%symbol), &
                    metal%work_function_ev,k/10.0_dp,b%f,b%tunnelling,b%roots_nm,fn,row%second_log_j
            end associate
        end do
    end subroutine
end module

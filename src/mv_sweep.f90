module mv_sweep
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use materials, only: material
    use emission, only: log_current_density
    use murphy_good, only: scaled_field, sn_roots_nm
    implicit none
    private
    public :: local_result, barrier_result, comparison, evaluate, with_barrier, with_law
    public :: fn_law

    abstract interface
        pure function law(field,phi) result(lj)
            import dp
            real(dp), intent(in) :: field,phi
            real(dp) :: lj
        end function
    end interface

    type :: local_result
        type(material) :: metal
        real(dp) :: field_v_m, log_j
    end type
    type :: barrier_result
        type(local_result) :: base
        real(dp) :: f, roots_nm(2)
        logical :: tunnelling
    end type
    type :: comparison
        type(barrier_result) :: barrier
        real(dp) :: second_log_j
    end type
contains
    ! Scalar strategy adapter for the elemental FN kernel.
    pure function fn_law(field,phi) result(lj)
        real(dp), intent(in) :: field,phi
        real(dp) :: lj
        lj = log_current_density(field,phi)
    end function

    pure function evaluate(metal,field,model) result(row)
        type(material), intent(in) :: metal
        real(dp), intent(in) :: field
        procedure(law) :: model
        type(local_result) :: row
        ! Store ln(J in A/m^2) without exponentiating small currents.
        row = local_result(metal,field,model(field,metal%work_function_ev))
    end function

    pure function with_barrier(row) result(out)
        type(local_result), intent(in) :: row
        type(barrier_result) :: out
        real(dp) :: phi
        out%base = row
        phi = row%metal%work_function_ev
        out%tunnelling = .false.
        out%f = ieee_value(0.0_dp,ieee_quiet_nan)
        out%roots_nm = out%f
        if (.not.all(ieee_is_finite([phi,row%field_v_m]))) return
        if (min(phi,row%field_v_m)<=0) return
        ! The SN barrier has two distinct turning points only below suppression.
        out%f = scaled_field(row%field_v_m,phi)
        out%tunnelling = out%f < 1
        if (out%tunnelling) out%roots_nm = sn_roots_nm(row%field_v_m,phi)
    end function

    pure function with_law(row,model) result(out)
        type(barrier_result), intent(in) :: row
        procedure(law) :: model
        type(comparison) :: out
        out%barrier = row
        out%second_log_j = ieee_value(0.0_dp,ieee_quiet_nan)
        ! Compare at the same local field and uniform work function.
        if (row%tunnelling) out%second_log_j = model(row%base%field_v_m,row%base%metal%work_function_ev)
    end function
end module

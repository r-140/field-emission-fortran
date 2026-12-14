module cap_current
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use geometry, only: rounded_tip, valid_tip, surface_point
    use emission, only: log_current_density
    implicit none
    private
    public :: field_model, cosine_field, measured_field, integrate_cap

    type, abstract :: field_model
    contains
        procedure(sample), deferred :: evaluate
    end type
    abstract interface
        function sample(self,r,z,nr,nz) result(f)
            import :: field_model, real64
            class(field_model), intent(inout) :: self
            real(real64), intent(in) :: r,z,nr,nz
            real(real64) :: f
        end function
    end interface

    type, extends(field_model) :: cosine_field
        real(real64) :: apex_v_m
    contains
        procedure :: evaluate => cosine_sample
    end type

    ! Non-owning decorator. The target must outlive the wrapper.
    type, extends(field_model) :: measured_field
        class(field_model), pointer :: inner => null()
        integer :: calls = 0
        real(real64) :: peak_v_m = 0
    contains
        procedure :: evaluate => measured_sample
    end type
contains
    function cosine_sample(self,r,z,nr,nz) result(f)
        class(cosine_field), intent(inout) :: self
        real(real64), intent(in) :: r,z,nr,nz
        real(real64) :: f
        if (.not. all(ieee_is_finite([r,z,nr,nz]))) error stop "Invalid surface point"
        ! On the spherical cap the axial normal component equals cos(theta).
        f = self%apex_v_m*nz
    end function

    function measured_sample(self,r,z,nr,nz) result(f)
        class(measured_field), intent(inout) :: self
        real(real64), intent(in) :: r,z,nr,nz
        real(real64) :: f
        if (.not. associated(self%inner)) error stop 'Missing field strategy'
        f = self%inner%evaluate(r,z,nr,nz)
        self%calls = self%calls + 1
        self%peak_v_m = max(self%peak_v_m,f)
    end function

    function integrate_cap(tip,phi_ev,intervals,model) result(current)
        type(rounded_tip), intent(in) :: tip
        real(real64), intent(in) :: phi_ev
        integer, intent(in) :: intervals
        class(field_model), intent(inout) :: model
        real(real64), parameter :: pi = acos(-1.0_real64)
        real(real64) :: current,ds,s,r,z,nr,nz,f
        integer :: ring
        if (.not. valid_tip(tip) .or. intervals < 1) error stop 'Invalid cap quadrature'
        if (.not. ieee_is_finite(phi_ev) .or. phi_ev <= 0) error stop 'Invalid work function'
        ! Midpoint quadrature in arc length from the pole to the tangent junction.
        ds = tip%apex_radius_m*(pi/2 - tip%half_angle_rad)/intervals
        current = 0
        do ring = 1, intervals
            s = (ring - 0.5_real64)*ds
            call surface_point(tip,s,r,z,nr,nz)
            f = model%evaluate(r,z,nr,nz)
            if (.not. ieee_is_finite(f) .or. f < 0) error stop 'Invalid field magnitude'
            ! Recover elementary FN density from ln(J) and sum J times ring area dA=2*pi*r*ds.
            current = current + exp(log_current_density(f,phi_ev))*(2*pi*r*ds)
        end do
    end function
end module cap_current

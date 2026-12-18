module cap_current
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use geometry, only: rounded_tip, valid_tip, surface_point, tip_arc_length
    use emission, only: log_current_density
    implicit none
    private
    public :: field_model, cosine_field, measured_field, integrate_cap

    type, public :: ring_sample
        real(real64) :: s_m, r_m, z_m  !! Midpoint arc length and coordinates in meters.
        real(real64) :: field_v_m      !! Extracting field in V/m.
        real(real64) :: log_j          !! Natural log of current density in A/m^2.
        real(real64) :: current_a      !! Ring current in amperes.
    end type
    public :: integrate_band

    type, abstract :: field_model
    contains
        procedure(sample), deferred :: evaluate
    end type
    abstract interface
        pure function density(field,phi) result(lj)
            import :: real64
            real(real64), intent(in) :: field,phi
            real(real64) :: lj
        end function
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
        real(real64) :: current, join
        join = tip%apex_radius_m*(pi/2 - tip%half_angle_rad)
        current = integrate_band(tip,phi_ev,intervals,model,0.0_real64,join)
    end function

    function integrate_band(tip,phi_ev,intervals,model,first,last,profile,law) result(current)
        type(rounded_tip), intent(in) :: tip
        real(real64), intent(in) :: phi_ev,first,last
        integer, intent(in) :: intervals
        class(field_model), intent(inout) :: model
        procedure(density), optional :: law
        type(ring_sample), optional, intent(out) :: profile(:)
        real(real64), parameter :: pi = acos(-1.0_real64)
        real(real64) :: current,ds,s,r,z,nr,nz,f,log_j,di
        integer :: ring
        if (.not. valid_tip(tip) .or. intervals < 1) error stop 'Invalid cap quadrature'
        if (.not. ieee_is_finite(phi_ev) .or. phi_ev <= 0) error stop 'Invalid work function'
        if (first < 0 .or. last <= first .or. last > tip_arc_length(tip)) error stop 'Invalid surface band'
        if (present(profile)) then
            if (size(profile) /= intervals) error stop 'Incorrect profile length'
        end if
        ! Midpoint quadrature in arc length, with separate bands on each side of the junction.
        ds = (last-first)/intervals
        current = 0
        do ring = 1, intervals
            s = first + (ring - 0.5_real64)*ds
            call surface_point(tip,s,r,z,nr,nz)
            f = model%evaluate(r,z,nr,nz)
            if (.not. ieee_is_finite(f) .or. f < 0) error stop 'Invalid field magnitude'
            ! Apply the selected local law to the same normal field.
            if (present(law)) then
                log_j = law(f,phi_ev)
                if (ieee_is_nan(log_j)) error stop 'Emission law outside its domain'
            else
                log_j = log_current_density(f,phi_ev)
            end if
            ! Add local density times the midpoint ring area dA=2*pi*r*ds.
            di = exp(log_j)*(2*pi*r*ds)
            current = current + di
            if (present(profile)) profile(ring) = ring_sample(s,r,z,f,log_j,di)
        end do
    end function
end module cap_current

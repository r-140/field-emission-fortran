module normal_field
    use iso_fortran_env, only: real64
    use cap_current, only: field_model
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: grounded_field, laplace_field
    public :: normal_derivative, forward_derivative, curvature_corrected
    type, abstract :: normal_derivative
    contains
        procedure(estimate), deferred :: evaluate
    end type
    abstract interface
        function estimate(self,v,h,r,z,nr,nz) result(field)
            import :: normal_derivative, real64
            class(normal_derivative), intent(in) :: self
            real(real64), intent(in) :: v(0:,0:), h,r,z,nr,nz
            real(real64) :: field
        end function
    end interface
    type, extends(normal_derivative) :: forward_derivative
        integer :: stride = 3
    contains
        procedure :: evaluate => forward
    end type
    type, extends(normal_derivative) :: curvature_corrected
        real(real64) :: radius_m = 0  !! Radius of the grounded spherical cap in meters.
    contains
        procedure :: evaluate => corrected
    end type
    type, extends(normal_derivative), public :: cone_corrected
        real(real64) :: join_radius_m = 0  !! Minimum cone radius at the cap junction, in meters.
    contains
        procedure :: evaluate => cone_field
    end type
    type, extends(field_model) :: laplace_field
        class(normal_derivative), allocatable :: derivative
        real(real64), allocatable :: potential(:,:) !! Grounded solution in volts, indexed from zero.
        real(real64) :: step_m                     !! Square mesh spacing in meters.
    contains
        procedure :: evaluate => grid_sample
    end type
contains
    function grid_sample(self,r,z,nr,nz) result(f)
        class(laplace_field), intent(inout) :: self
        real(real64), intent(in) :: r,z,nr,nz
        real(real64) :: f
        if (allocated(self%derivative)) then
            f = self%derivative%evaluate(self%potential,self%step_m,r,z,nr,nz)
        else
            f = grounded_field(self%potential,self%step_m,r,z,nr,nz)
        end if
    end function

    ! Cubic Lagrange weights on nodes -1, 0, 1, 2 relative to floor(x).
    pure function weights(t) result(w)
        real(real64), intent(in) :: t
        real(real64) :: w(4)
        w = [-(t-1)*(t-2)*t, 3*(t+1)*(t-1)*(t-2), -3*(t+1)*t*(t-2), (t+1)*t*(t-1)] / 6
    end function weights

    ! Outward derivative of V (V/m) at a grounded surface point (r,z) in m.
    ! Requires a vacuum stencil and a unit outward normal on a square mesh.
    function grounded_field(v, h, r, z, nr, nz) result(field)
        real(real64), intent(in) :: v(0:,0:), h, r, z, nr, nz
        real(real64) :: field
        type(forward_derivative) :: baseline
        field = baseline%evaluate(v,h,r,z,nr,nz)
    end function

    function forward(self,v,h,r,z,nr,nz) result(field)
        class(forward_derivative), intent(in) :: self
        real(real64), intent(in) :: v(0:,0:), h,r,z,nr,nz
        real(real64) :: field, p(3)
        integer :: k
        if (self%stride < 3) error stop 'Insufficient stencil clearance'
        p = samples(v,h,r,z,nr,nz,[(k*self%stride,k=1,3)])
        ! Third-order forward difference with V(0)=0.
        field = (18*p(1) - 9*p(2) + 2*p(3)) / (6*self%stride*h)
    end function

    function corrected(self,v,h,r,z,nr,nz) result(field)
        class(curvature_corrected), intent(in) :: self
        real(real64), intent(in) :: v(0:,0:), h,r,z,nr,nz
        integer, parameter :: steps(3) = [3,4,6]
        real(real64) :: field, p(3), d(3), g(3)
        if (.not. ieee_is_finite(self%radius_m) .or. self%radius_m <= 0) error stop 'Invalid cap radius'
        p = samples(v,h,r,z,nr,nz,steps)
        d = steps*h
        ! On a grounded sphere V''(0) = -2 V'(0)/R along the outward normal.
        ! Multiplying V(d)/d by (1+d/R) cancels its linear term.
        g = (1 + d/self%radius_m)*p/d
        ! Extrapolate G to zero with weights for distances 3h, 4h and 6h.
        field = 8*g(1) - 9*g(2) + 2*g(3)
    end function

    function cone_field(self,v,h,r,z,nr,nz) result(field)
        class(cone_corrected), intent(in) :: self
        real(real64), intent(in) :: v(0:,0:), h,r,z,nr,nz
        real(real64) :: field
        type(curvature_corrected) :: local
        if (r < self%join_radius_m .or. r <= 0 .or. nr <= 0) error stop 'Invalid cone point'
        ! The cone has principal curvatures 0 and nr/r. Reuse the spherical
        ! extrapolation with the same mean curvature, 1/R_eff = nr/(2*r).
        local%radius_m = 2*r/nr
        field = local%evaluate(v,h,r,z,nr,nz)
    end function

    function samples(v,h,r,z,nr,nz,steps) result(p)
        real(real64), intent(in) :: v(0:,0:), h,r,z,nr,nz
        integer, intent(in) :: steps(3)
        real(real64) :: x,y,p(3),row(4)
        integer :: k,i,j,m
        do k = 1, 3
            x = r/h + steps(k)*nr
            y = z/h + steps(k)*nz
            i = floor(x)
            ! Near the grounded base use axial nodes 0:3 for the first cell.
            j = max(1,floor(y))
            if (i < 0 .or. i+2 > ubound(v,1) .or. y < 0 .or. j+2 > ubound(v,2)) &
                error stop 'Normal field stencil outside mesh'
            ! Reflect negative radial indices using axial symmetry.
            do m = -1, 2
                row(m+2) = dot_product(weights(y-j), v(abs(i+m),j-1:j+2))
            end do
            p(k) = dot_product(weights(x-i), row)
        end do
    end function
end module normal_field

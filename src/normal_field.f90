module normal_field
    use iso_fortran_env, only: real64
    use cap_current, only: field_model
    implicit none
    private
    public :: grounded_field, laplace_field
    type, extends(field_model) :: laplace_field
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
        f = grounded_field(self%potential,self%step_m,r,z,nr,nz)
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
        real(real64) :: field, x, y, p(3), row(4)
        integer :: k, i, j, m
        ! Start three cells away so the interpolation stencil clears the convex metal.
        do k = 1, 3
            x = r/h + 3*k*nr
            y = z/h + 3*k*nz
            i = floor(x)
            j = floor(y)
            if (i < 0 .or. i+2 > ubound(v,1) .or. j < 1 .or. j+2 > ubound(v,2)) &
                error stop 'Normal field stencil outside mesh'
            ! Reflect negative radial indices using axial symmetry.
            do m = -1, 2
                row(m+2) = dot_product(weights(y-j), v(abs(i+m),j-1:j+2))
            end do
            p(k) = dot_product(weights(x-i), row)
        end do
        ! Forward derivative at zero with V(0)=0 and sample spacing 3h.
        field = (18*p(1) - 9*p(2) + 2*p(3)) / (18*h)
    end function grounded_field
end module normal_field

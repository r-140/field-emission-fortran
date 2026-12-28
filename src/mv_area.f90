module mv_area
    use iso_fortran_env, only: dp => real64
    use ieee_arithmetic, only: ieee_is_finite
    use mv_geometry, only: ring, densities
    implicit none
    private
    public :: footprint, measure_area
    type :: footprint
        real(dp) :: current, area, distance(3)
    end type
contains
    subroutine measure_area(rings,phi,pole,scale,result)
        type(ring), intent(in) :: rings(:)
        real(dp), intent(in) :: phi,pole,scale
        type(footprint), intent(out) :: result(2)
        real(dp), parameter :: fractions(*) = [0.5_dp,0.9_dp,0.99_dp]
        real(dp) :: contributions(2,size(rings)),edges(0:size(rings)),peak(2)
        real(dp) :: target,previous,next
        integer :: i,law,k
        ! Use the true pole field, independent of the first midpoint.
        peak = densities(pole*scale,phi)
        if (any(peak<=0)) error stop 'Undefined pole-normalized area'
        edges(0) = 0
        do i=1,size(rings)
            ! Recover the right edge from the midpoint, including changes of band spacing.
            edges(i) = 2*rings(i)%s-edges(i-1)
            if (edges(i)<=edges(i-1).or.rings(i)%area<=0) error stop 'Invalid ring order or area'
            ! Midpoint integral over the full meridian, dA = 2 pi r ds for each ring.
            contributions(:,i) = densities(rings(i)%field*scale,phi)*rings(i)%area
        end do
        do law=1,2
            associate(r=>result(law))
                r%current = sum(contributions(law,:))
                if (.not.ieee_is_finite(r%current).or.r%current<=0) error stop 'Undefined current fractions'
                r%area = r%current/peak(law)
                do k=1,3
                    target = fractions(k)*r%current
                    previous = 0
                    do i=1,size(rings)
                        next = previous+contributions(law,i)
                        if (next>=target.and.next>previous) exit
                        previous = next
                    end do
                    if (i>size(rings)) error stop 'Fraction not bracketed'
                    ! Linear interpolation of cumulative current inside the crossing ring.
                    r%distance(k) = edges(i-1)+(edges(i)-edges(i-1))*(target-previous)/(next-previous)
                end do
            end associate
        end do
    end subroutine
end module

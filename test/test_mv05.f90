program test_mv05
    use iso_fortran_env, only: dp => real64
    use materials, only: metals
    use mv_area
    use mv_geometry
    use normal_field, only: laplace_field
    implicit none
    type(laplace_field) :: grid
    type(ring) :: rings(1024)
    type(footprint) :: r(2)
    real(dp) :: phi,expected(3),pole
    integer :: w,i
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    call sample_band('disk',1,grid,rings)
    call measure_area(rings,phi,rings(1)%field,1.0_dp,r)
    ! On a uniform disk the fraction inside s is (s/R)^2.
    expected = radius*sqrt([0.5_dp,0.9_dp,0.99_dp])
    do i=1,2
        if (.not.(abs(r(i)%area/(acos(-1.0_dp)*radius**2)-1)<1e-12_dp)) error stop 'Disk area'
        if (.not.all(abs(r(i)%distance/expected-1)<1e-6_dp)) error stop 'Disk distances'
    end do
    call solve_tip('cone',16,grid,pole)
    call sample_band('cone',1,grid,rings(:512))
    call sample_band('cone',2,grid,rings(513:))
    call measure_area(rings,phi,pole,5e9_dp/pole,r)
    if (.not.(abs(r(1)%current/1.01085e-7_dp-1)<1e-5_dp)) error stop 'MV-04 FN'
    if (.not.(abs(r(2)%current/2.21883e-5_dp-1)<1e-5_dp)) error stop 'MV-04 MG'
    if (.not.all(abs(r(2)%distance*1e9_dp-[39.24_dp,69.31_dp,93.76_dp])<0.02_dp)) error stop 'MG distances'
    if (.not.(abs(r(2)%area*1e18_dp-7196.74_dp)<0.2_dp)) error stop 'MG pole area'
end program

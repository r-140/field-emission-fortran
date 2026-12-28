program test_mv04
    use iso_fortran_env, only: dp => real64
    use materials, only: metals
    use laplace, only: solve_axisymmetric_laplace
    use normal_field, only: laplace_field
    use mv_geometry
    implicit none
    type(laplace_field) :: grid
    type(ring) :: strip(512)
    real(dp) :: phi,pole,total(2),exact(2),j(2),v(0:8,0:8),pi
    integer :: w,i,b
    logical :: ok
    character(6), parameter :: names(*)=['cone  ','gate  ','array ']
    ! Baseline pole fields (V/m) at 400 V on the 16-cell mesh, independent of emission law.
    real(dp), parameter :: poles(*)=[4.69531e9_dp,4.30809e9_dp,4.27687e9_dp]
    ! Integrated FN and MG currents in A on the same reference mesh.
    real(dp), parameter :: fn(*)=[3.58942e-8_dp,5.78118e-9_dp,4.82518e-9_dp]
    real(dp), parameter :: mg(*)=[8.30923e-6_dp,1.44131e-6_dp,1.21006e-6_dp]
    pi = acos(-1.0_dp)
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    v = 0
    v(:,8) = 8
    call solve_axisymmetric_laplace(v,1.0_dp,1.0_dp,1e-11_dp,5000,ok,mirror=.true.)
    if (.not.ok) error stop 'Reflecting wall'
    do i=0,8
        if (.not.all(abs(v(:,i)-i)<1e-8_dp)) error stop 'Uniform plate solution'
    end do
    call sample_band('disk',1,grid,strip)
    ! Midpoint sum over the emitting disk must equal its exact area times J.
    exact = pi*radius**2*densities(5e9_dp,phi)
    total = 0
    do i=1,size(strip)
        total = total+strip(i)%area*densities(5e9_dp,phi)
    end do
    if (.not.all(abs(total/exact-1)<1e-12_dp)) error stop 'Plate I = JA'
    call sample_band('sphere',1,grid,strip)
    if (.not.(abs(sum(strip%area)/(2*pi*radius**2)-1)<1e-6_dp)) error stop 'Hemisphere area'
    do w=1,size(names)
        call solve_tip(trim(names(w)),16,grid,pole)
        if (.not.(abs(pole/poles(w)-1)<2e-5_dp)) error stop 'Apex regression'
        if (w>1) then
            if (any(grid%potential(32:,72)/=200.0_dp)) error stop 'Gate potential'
        end if
        total = 0
        do b=1,2
            call sample_band(trim(names(w)),b,grid,strip)
            do i=1,size(strip)
                j = densities(strip(i)%field,phi)
                total = total+strip(i)%area*j
            end do
        end do
        if (.not.(total(1)>0.and.total(1)<total(2))) error stop 'Paired currents'
        if (.not.(abs(total(1)/fn(w)-1)<2e-5_dp)) error stop "Integrated FN regression"
        if (.not.(abs(total(2)/mg(w)-1)<2e-5_dp)) error stop 'Integrated MG regression'
    end do
end program

program mv04
    use iso_fortran_env, only: dp => real64, output_unit
    use materials, only: metals
    use normal_field, only: laplace_field
    use experiment_parameters, only: anode_z_m
    use mv_geometry
    implicit none
    character(6), parameter :: names(*)=['disk  ','sphere','cone  ','gate  ','array ']
    integer, parameter :: meshes(*)=[16,32,48], targets(*)=[0,3,4,5]
    type(laplace_field) :: grid
    type(ring), allocatable :: rings(:)
    real(dp) :: pole,phi,factor,j(2),total(2,2),field
    integer :: m,k,n,i,b,w,v,bands
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    print '(a)', 'geometry,cells,n,target,pole_v_nm,scale,band,s_nm,field_v_nm,area_m2,fn_a_m2,mg_a_m2,fn_a,mg_a'
    do m=1,size(names)
        bands = merge(1,2,m<=2)
        do k=1,size(meshes)
            if (m<=2 .and. k<size(meshes)) cycle
            if (m<=2) then
                pole = merge(1,3,m==1)*reference_v/anode_z_m
            else
                call solve_tip(trim(names(m)),meshes(k),grid,pole)
            end if
            do n=256,512,256
                allocate(rings(n))
                do v=1,size(targets)
                    ! Target zero keeps the original electrode biases.
                    factor = merge(1.0_dp,targets(v)*1e9_dp/pole,targets(v)==0)
                    total = 0
                    do b=1,bands
                        call sample_band(trim(names(m)),b,grid,rings)
                        do i=1,n
                            ! Linearity scales all biases together without another grid solve.
                            field = factor*rings(i)%field
                            j = densities(field,phi)
                            ! Add each local J dA to its band for both laws.
                            total(:,b) = total(:,b)+j*rings(i)%area
                            if (k==size(meshes).and.n==512.and.targets(v)==5) then
                                call emit(merge('top  ','flank',b==1),rings(i)%s*1e9_dp,field*1e-9_dp, &
                                          rings(i)%area,j,j*rings(i)%area)
                            end if
                        end do
                        call emit(merge('top_I  ','flank_I',b==1),0.0_dp,0.0_dp,sum(rings%area),[0.0_dp,0.0_dp],total(:,b))
                    end do
                    call emit('total',0.0_dp,0.0_dp,0.0_dp,[0.0_dp,0.0_dp],sum(total,dim=2))
                end do
                deallocate(rings)
            end do
            flush(output_unit)
        end do
    end do
contains
    subroutine emit(label,s,f,area,density,current)
        character(*), intent(in) :: label
        real(dp), intent(in) :: s,f,area,density(2),current(2)
        print '(a,3(",",i0),2(",",es23.15e3),",",a,7(",",es23.15e3))',trim(names(m)), &
            merge(0,meshes(k),m<=2),n,targets(v),pole*factor*1e-9_dp,factor,trim(label),s,f,area,density,current
    end subroutine
end program

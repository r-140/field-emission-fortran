program mv05
    use iso_fortran_env, only: dp => real64, output_unit
    use materials, only: metals
    use normal_field, only: laplace_field
    use experiment_parameters, only: anode_z_m
    use mv_geometry
    use mv_area
    implicit none
    character(6), parameter :: names(*)=['disk  ','sphere','cone  ','gate  ','array ']
    integer, parameter :: meshes(*)=[16,32,48], counts(*)=[256,512,1024], targets(*)=[0,3,4,5]
    type(laplace_field) :: grid
    type(ring), allocatable :: rings(:)
    type(footprint) :: result(2)
    real(dp) :: pole,phi,scale
    integer :: m,k,n,i,b,w,v,bands,law
    w = findloc(metals%symbol,'W',dim=1)
    if (w==0) error stop 'Missing tungsten'
    phi = metals(w)%work_function_ev
    print '(a)', 'geometry,cells,n,target,law,pole_v_nm,current_a,area_nm2,s50_nm,s90_nm,s99_nm'
    do m=1,size(names)
        bands = merge(1,2,m<=2)
        do k=1,size(meshes)
            if (m<=2 .and. k<size(meshes)) cycle
            if (m<=2) then
                pole = merge(1,3,m==1)*reference_v/anode_z_m
            else
                call solve_tip(trim(names(m)),meshes(k),grid,pole)
            end if
            do i=1,size(counts)
                n = counts(i)
                allocate(rings(n*bands))
                do b=1,bands
                    call sample_band(trim(names(m)),b,grid,rings((b-1)*n+1:b*n))
                end do
                do v=1,size(targets)
                    ! Scale all Laplace boundary voltages together to match the pole field.
                    scale = merge(1.0_dp,targets(v)*1e9_dp/pole,targets(v)==0)
                    call measure_area(rings,phi,pole,scale,result)
                    do law=1,2
                        associate(r=>result(law))
                            print '(a,3(",",i0),",",a,6(",",es23.15e3))',trim(names(m)), &
                                merge(0,meshes(k),m<=2),n,targets(v),merge('FN','MG',law==1), &
                                pole*scale*1e-9_dp,r%current,r%area*1e18_dp,r%distance*1e9_dp
                        end associate
                    end do
                end do
                deallocate(rings)
            end do
            flush(output_unit)
        end do
    end do
end program

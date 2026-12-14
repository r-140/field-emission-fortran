program test_relaxation
    use iso_fortran_env, only: real64
    use laplace, only: gauss_seidel, sor
    use tip_grid, only: run_grid
    use experiment_parameters, only: grid_tip, voltage_v, anode_z_m, tolerance_v, max_sweeps
    implicit none
    real(real64) :: f, g, beta
    real(real64), allocatable :: a(:,:), b(:,:)
    logical :: ok
    integer :: n,m
    call run_grid(grid_tip,voltage_v,anode_z_m,8,64,.true.,tolerance_v,max_sweeps,f,beta,ok,a,gauss_seidel(),n)
    if (.not. ok) error stop 'Gauss-Seidel failed'
    call run_grid(grid_tip,voltage_v,anode_z_m,8,64,.true.,tolerance_v,max_sweeps,g,beta,ok,b,sor(1.8_real64),m)
    if (.not. ok) error stop 'SOR failed'
    if (m >= n .or. abs(g/f-1) > 1e-7_real64 .or. maxval(abs(a-b)) > 1e-6_real64) error stop 'SOR comparison'
    print '(a,2i8)', 'Gauss-Seidel and SOR sweeps:',n,m
    call run_grid(grid_tip,voltage_v,anode_z_m,8,64,.true.,tolerance_v,max_sweeps,g,beta,ok,method=sor(2.0_real64))
    if (ok) error stop 'Invalid SOR factor accepted'
end program

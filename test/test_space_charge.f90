program test_space_charge
    use iso_fortran_env, only: dp=>real64
    use space_charge, only: child_langmuir,transport_ratio,solve_planar_charge
    implicit none
    real(dp) :: jcl,delta,ll,lp
    integer :: status
    if (abs(transport_ratio(0.0_dp)-1)>1e-15_dp) error stop 'Child Langmuir'
    if (abs(transport_ratio(1.0_dp))>1e-15_dp) error stop 'Laplace'
    if (abs(transport_ratio(0.5_dp)-(2+0.5_dp*sqrt(2.5_dp))/4)>1e-15_dp) error stop 'Forbes'
    jcl=child_langmuir(10.0_dp,1e-8_dp)
    if (jcl<7e11_dp.or.jcl>8e11_dp) error stop 'CL units'
    call solve_planar_charge(law,10.0_dp,1e-8_dp,delta,ll,lp,status)
    if (status/=0.or.delta<=0.or.delta>=1) error stop 'Root'
    if (abs(exp(lp)/jcl-transport_ratio(1-delta))>1e-12_dp) error stop 'Closure'
    if (lp>=ll) error stop 'Feedback'
contains
    function law(field) result(lj)
        real(dp), intent(in) :: field
        real(dp) :: lj
        lj=log(1e12_dp)+2*log(field/1e9_dp)
    end function
end program

program mv01
    use iso_fortran_env, only: output_unit
    use mv_series
    implicit none
    character(32) :: selection
    integer :: status
    type(series) :: batch
    type(material_grid) :: metals
    type(phi_grid) :: grid
    character(*), parameter :: usage = 'Usage: mv01 [all|MV-01.1|MV-01.2]'

    selection = 'all'
    if (command_argument_count()>1) error stop usage
    if (command_argument_count()==1) then
        call get_command_argument(1,selection,status=status)
        if (status/=0) error stop usage
    end if
    select case(selection)
    case('all')
        allocate(material_grid :: batch%first)
        allocate(phi_grid :: batch%second)
        call write_csv(batch,output_unit)
    case('MV-01.1')
        call write_csv(metals,output_unit)
    case('MV-01.2')
        call write_csv(grid,output_unit)
    case default
        error stop usage
    end select
end program

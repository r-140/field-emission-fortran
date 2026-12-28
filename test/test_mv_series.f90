program test_mv_series
    use iso_fortran_env, only: iostat_end
    use mv_series
    implicit none
    integer :: actual, expected
    character(256) :: line
    type(phi_grid) :: grid
    type(material_grid) :: metals
    type(series) :: batch, nested
    open(newunit=actual,status='scratch',form='formatted')
    open(newunit=expected,status='scratch',form='formatted')
    allocate(material_grid :: batch%first)
    allocate(phi_grid :: batch%second)
    call write_csv(batch,actual)
    call write_csv(metals,expected)
    call grid%run(expected)
    call compare(4400)

    rewind actual
    rewind expected
    allocate(series :: nested%first)
    select type (child => nested%first)
    type is (series)
        allocate(phi_grid :: child%first)
        allocate(material_grid :: child%second)
    end select
    allocate(material_grid :: nested%second)
    call write_csv(nested,actual)
    call write_csv(grid,expected)
    call metals%run(expected)
    call metals%run(expected)
    call compare(4700)
contains

    subroutine compare(n)
        integer, intent(in) :: n
        integer :: i, status
        character(256) :: reference
        rewind actual
        rewind expected
        do i=0,n
            read(actual,'(a)') line
            read(expected,'(a)') reference
            if (line/=reference) error stop 'Series changed row or order'
            if ((i==0).neqv.(index(line,'metal,')==1)) error stop 'CSV header'
        end do
        read(actual,'(a)',iostat=status) line
        if (status/=iostat_end) error stop 'Unexpected row count'
    end subroutine
end program

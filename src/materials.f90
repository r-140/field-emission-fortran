module materials
    use iso_fortran_env, only: real64
    implicit none
    private
    public :: material, metals

    type :: material
        character(2) :: symbol            !! Chemical symbol of the emitter.
        real(real64) :: work_function_ev   !! Uniform surface work function in eV.
    end type material

    ! Representative values for polycrystalline metals, independent of crystal face
    ! in this model. Michaelson (1977), Table III, https://doi.org/10.1063/1.323539
    type(material), parameter :: metals(*) = [ &
        material('W ', 4.55_real64), &
        material('Mo', 4.60_real64), &
        material('Pt', 5.65_real64)]
end module materials

module test_hamiltonian

    use envir
    use hamiltonian
    use zofu
    implicit none

    contains

    subroutine test_THamiltonian(test)
        class(unit_test_type), intent(inout) :: test
        type(THamiltonian) :: ham
        integer :: ns, nt, nb

        ns = 30
        nt = 20
        nb = 60

        ham = THamiltonian(ns, nt, nb, 'freeze_bending')

    end subroutine test_THamiltonian


end module test_hamiltonian

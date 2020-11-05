module test_wf_tools

    use envir
    use model_params
    use wf_tools
    use hamiltonian
    use zofu

    contains

    subroutine test_save_wf_to_file(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi(:,:,:,:,:)
        type(THamiltonian) :: ham
        integer :: ns, nb, nt, lb_max, nd
        real(rp) :: ele_in, tot_energy

        ele_in = 1.0_rp / phys_h0
        tot_energy = ele_in + neutral_energy(0, 0, 0)
        ns = 30
        nt = 20
        nb = 60
        lb_max = 2
        nd = 3

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -lb_max:lb_max, nd))

        call ham%init(ns, nt, nb)
        call ham%get_initial_state(ele_in, 'all', psi)

        call save_wf_to_file(psi, tot_energy, 'psi.dt')

        deallocate(psi)

    end subroutine test_save_wf_to_file

end module

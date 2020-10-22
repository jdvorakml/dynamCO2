module test_iter_methods

    use envir
    use basis
    use vde
    use h0_and_hd
    use hamiltonian
    use iter_methods
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi2(:,:,:,:,:), vib_in(:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi2, mold=psi)
        allocate(vib_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi2, vib_in)

    end subroutine teardown

    
    subroutine test_cocg_solve(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: vde_params
        real(rp) :: tot_energy, ele_in

        ele_in = 0.006_rp
        tot_energy = ele_in + neutral_energy(0,0,0)

        call init_ham_calc()
        call init_vde_params(vde_params)

        call vde_in(tot_energy, 'Pi+', 's', vib_in, psi_in, vde_params)

        psi = (0.0_rp, 0.0_rp)
        call cocg_solve(psi_in, psi, tot_energy, info=.true.)

    end subroutine test_cocg_solve

end module test_iter_methods

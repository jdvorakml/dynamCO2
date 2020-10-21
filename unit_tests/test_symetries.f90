module test_symmetries

    use envir
    use general
    use basis
    use lho_operators
    use vde
    use h0_and_hd
    use hamiltonian
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi_out(:,:,:,:,:), vib_in(:,:,:,:), &
        & vib_out(:,:,:,:), vib(:,:,:,:) 

    contains

    subroutine setup()
        integer :: ns, nt, nb

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)
        call precalc_sqrt_for_lho_ops(80)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_out, mold=psi)
        allocate(vib_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        allocate(vib_out, mold=vib_in)
        allocate(vib, mold=vib_in)
        psi = (0.0_rp, 0.0_rp)
        psi_out = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_out = (0.0_rp, 0.0_rp)
        vib = (0.0_rp, 0.0_rp)

        vib_in(0,0,0,0) = 1.0_rp

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi_out, vib_in, vib_out, vib)

    end subroutine teardown


    subroutine test_example1(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: energy_in, energy_out, tot_energy
        complex(rp) :: tmat
        type(TVdeParams) :: vde_params

        energy_in = 0.0367_rp
        tot_energy = energy_in + neutral_energy(0, 0, 0)
        energy_out = tot_energy - neutral_energy(0, 0, 0)

        call init_vde_params(vde_params)

        call init_ham_calc()

        ! entry amplitude
        call vde_in(energy_in, 'Sigma', 's', vib_in, psi_in, vde_params)

        call full_op(psi_in, psi, tot_energy)

        ! Sigma pz
        print *, sum(psi(:,:,:,:,1))
        print *, sum(psi(:,0::2,:,-1,1))

        print *

        print *, sum(psi(:,:,:,:,2))
        print *, sum(psi(:,0::2,:,0,2))

        print *

        print *, sum(psi(:,:,:,:,3))
        print *, sum(psi(:,0::2,:,1,3))

        ! entry amplitude
        call vde_in(energy_in, 'Sigma', 'pz', vib_in, psi_in, vde_params)

        call full_op(psi_in, psi, tot_energy)

        ! Sigma s
        print *, sum(psi(:,:,:,:,1))
        print *, sum(psi(:,1::2,:,-1,1))

        print *

        print *, sum(psi(:,:,:,:,2))
        print *, sum(psi(:,1::2,:,0,2))

        print *

        print *, sum(psi(:,:,:,:,3))
        print *, sum(psi(:,1::2,:,1,3))

        ! entry amplitude
        ! Sigma s|0>  + Sigma pz|0>
        call vde_in(energy_in, 'Sigma', 's', vib_in, psi_in, vde_params)
        psi_out = psi_in
        call vde_in(energy_in, 'Sigma', 'pz', vib_in, psi_in, vde_params)
        psi_in = psi_in + psi_out

        call full_op(psi_in, psi, tot_energy)
        ! Sigma s
        print *, sum(psi(:,:,:,:,1))
        print *, sum(psi(:,0::2,:,-1,1))
        print *, sum(psi(:,1::2,:,-1,1))

        print *

        print *, sum(psi(:,:,:,:,2))
        print *, sum(psi(:,0::2,:,0,2))
        print *, sum(psi(:,1::2,:,0,2))

        print *

        print *, sum(psi(:,:,:,:,3))
        print *, sum(psi(:,0::2,:,1,3))
        print *, sum(psi(:,1::2,:,1,3))


!        ! Pi+ p+
!        print *, sum(psi(:,:,:,:,1))
!        print *, sum(psi(:,0::2,:,0,1))
!        print *, sum(psi(:,1::2,:,0,1))
!        print *, sum(psi(:,:,:,1:2,1))
!        print *, sum(psi(:,:,:,-2:-1,1))
!
!        print *
!
!        print *, sum(psi(:,:,:,:,2))
!        print *, sum(psi(:,0::2,:,1,2))
!        print *, sum(psi(:,1::2,:,1,2))
!        print *, sum(psi(:,:,:,2,2))
!        print *, sum(psi(:,:,:,-2:0,2))
!
!        print *
!
!        print *, sum(psi(:,:,:,:,3))
!        print *, sum(psi(:,0::2,:,2,3))

        ! exit amplitude
        vib_out = (0.0_rp, 0.0_rp)
        !vib_out(0,0,0,0) = 1.0_rp
        vib_out(0,0,1,1) = 1.0_rp

        call vde_out(energy_out, 'Sigma', 's', psi, vib, vde_params)

        !print *, sum(psi_in(:,:,:,2,:))
        !print *, sum(psi_in(:,:,:,1,:))
        !print *, sum(psi_in(:,:,:,0,:))
        !print *, sum(psi_in(:,:,:,-1,:))
        !print *, sum(psi_in(:,:,:,-2,:))

        !print *

        !print *, sum(psi_out(:,:,:,2,:))
        !print *, sum(psi_out(:,:,:,1,:))
        !print *, sum(psi_out(:,:,:,0,:))
        !print *, sum(psi_out(:,:,:,-1,:))
        !print *, sum(psi_out(:,:,:,-2,:))

        tmat = sum(conjg(vib_out) * vib)

        !print *, 'tmat = ', tmat

    end subroutine test_example1

end module test_symmetries

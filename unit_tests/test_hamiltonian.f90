module test_hamiltonian

    use envir
    use general
    use basis
    use lho_operators
    use h0_and_hd_x_repr
    use fpotential_x_repr
    use hamiltonian
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi2(:,:,:,:,:), psi_in2(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, pp, d

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)
        call precalc_sqrt_for_lho_ops(80)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in2(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi2, mold=psi)
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        psi_in2 = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb_size - 1, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        pp = is+it+ib+lb+d
                        psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

        lb = 0
        do d = 1, 3
            do ib = 0, nb_size - 1, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        pp = is+it+ib+lb+d
                        psi_in2(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.198_rp, 0.0_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi2)

    end subroutine teardown


    subroutine test_full_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy
        type(THdParams) :: hd_params
        type(TVdeParams) :: vde_params
        complex(rp) :: g(3), g2(3), f(3)
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tot_energy = 0.0475_rp
        tol = 1.0e-10_rp
        s = 0.63_rp
        t = 0.32_rp
        rho = 0.91_rp
        phi = 3.16_rp

        call init_hd_params(hd_params)
        call init_vde_params(vde_params)

        ! x repr
        g = (0.0_rp, 0.0_rp)
        call emh0_op_x_repr(psi_in, tot_energy, s, t, rho, phi, g2)
        g = g + g2

        call hd_op_x_repr(psi_in, s, t, rho, phi, g2, hd_params)
        g = g - g2

        call full_f_op_x_repr(psi_in, tot_energy, s, t, rho, phi, g2, &
            & vde_params)
        g = g - g2

        ! oscil repr
        call init_ham_calc()
        call full_op(psi_in, psi, tot_energy)

        do d = 1, 3
            f(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        do d = 1, 3
            print *, g(d)
            print *, f(d)
            print *
    
            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do
 
        call full_op(psi_in2, psi, tot_energy, herm_conjg=.true.)
        g(1) = sum(psi)

        call full_op(psi_in2, psi, tot_energy)
        f(1) = conjg(sum(psi))

        print *, g(1)
        print *, f(1)

        call test%assert(real(g(1)), real(f(1)), tol=tol)
        call test%assert(aimag(g(1)), aimag(f(1)), tol=tol)


    end subroutine test_full_op


end module test_hamiltonian

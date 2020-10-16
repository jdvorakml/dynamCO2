module test_h0_and_hd

    use envir
    use general
    use basis
    use model
    use lho_operators
    use h0_and_hd
    use h0_and_hd_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi_in(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, d, pp

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)
        call precalc_sqrt_for_lho_ops(80)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb_size - 1, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        pp = is+it+ib+lb+d
                        psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.175_rp, -0.23_rp) * exp(-1.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in)

    end subroutine teardown


    subroutine test_hd_epi(test)
        class(unit_test_type), intent(inout) :: test
        type(THdParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_hd_params(params)

        do d = 1, 2, 3
            g = hd_epi_x_repr(psi_in(:,:,:,:,d), s, t, rho, phi, params)
            call hd_epi(psi_in(:,:,:,:,d), psi(:,:,:,:,d), params)
            f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

            !print *, g
            !print *, f

            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do
 
    end subroutine test_hd_epi


    subroutine test_hd_esigma(test)
        class(unit_test_type), intent(inout) :: test
        type(THdParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_hd_params(params)

        do d = 1, 3
            g = hd_esigma_x_repr(psi_in(:,:,:,:,d), s, t, rho, phi, params)
            call hd_esigma(psi_in(:,:,:,:,d), psi(:,:,:,:,d), params)
            f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

            !print *, g
            !print *, f

            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do
 
    end subroutine test_hd_esigma


    subroutine test_hd(test)
        class(unit_test_type), intent(inout) :: test
        type(THdParams) :: params
        complex(rp) :: g(3), f(3)
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_hd_params(params)

        call hd_op_x_repr(psi_in, s, t, rho, phi, g, params)

        call hd_op(psi_in, psi, params)
        do d = 1, 3
            f(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        do d = 1, 3
            !print *, g(d)
            !print *, f(d)

            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do

    end subroutine test_hd

    
    subroutine test_emh0_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tol, tot_energy, gg, ff, s, t, rho, phi
        type(THdParams) :: params
        complex(rp) :: g(3), f(3)
        integer :: d

        tot_energy = 0.036_rp
        tol = 1.0e-10_rp
        s = 0.73_rp
        t = 0.32_rp
        rho = 0.81_rp
        phi = -5.16_rp

        call init_hd_params(params)
        call emh0_op_x_repr(psi_in, tot_energy, s, t, rho, phi, g)

        call precalc_h0_energies(tot_energy)
        call emh0_op(psi_in, psi)
        do d = 1, 3
            f(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        do d = 1, 3
            !print *, g(d)
            !print *, f(d)

            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do

        tol = 1.0e-14_rp

        call h0(psi_in, psi)
        psi = tot_energy * psi_in - psi
        gg = abs(sum(psi))

        call precalc_h0_energies(tot_energy)
        call emh0_op(psi_in, psi)
        ff = abs(sum(psi))

        !print *, gg
        !print *, ff
        call test%assert(gg, ff, tol=tol)

    end subroutine test_emh0_op

end module test_h0_and_hd

module test_hamiltonian

    use envir
    use lho_operators
    use hamiltonian
    use emh0_operator_x_repr
    use hd_operator_x_repr
    use fpotential_x_repr
    use vde
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi2(:,:,:,:,:), psi_in2(:,:,:,:,:), &
        & vib_in(:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()
        integer :: is, it, ib, lb, pp, d

        call precalc_sqrt_for_lho_ops(80)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2, mold=psi)
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        psi_in2 = (0.0_rp, 0.0_rp)

        allocate(vib_in(0:ns-1,0:nt-1,0:nb-1,-2:2))
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        psi_in2(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.198_rp, 0.0_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi2, psi_in2, vib_in)

    end subroutine teardown


    subroutine test_THamiltonian(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, omegas(3)
        type(TModel) :: params
        type(THdParams) :: hd_params
        type(TVdeParams) :: vde_params
        type(THamiltonian) :: ham, ham2
        type(TBasisMask) :: basis_mask
        complex(rp) :: g(3), g2(3), f(3), c
        real(rp) :: s, t, rho, phi, tol, time
        integer :: d, is, it, ib

        tot_energy = 0.0475_rp
        tol = 1.0e-10_rp
        s = 0.63_rp
        t = 0.32_rp
        rho = 0.91_rp
        phi = 3.16_rp

        call get_model_parameters('model1', 'full', params)
        hd_params = params%hd_params
        vde_params = params%vde_params
        omegas = [params%omg_sym, params%omg_bend, params%omg_asym]

        call init_emh0_x_repr(omegas(1), omegas(2), omegas(3))
        call init_fpotential_x_repr(omegas(1), omegas(2), omegas(3))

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
        call ham%init(ns, nt, nb, params)
        call ham%apply_op(psi_in, psi, tot_energy)
        time = tick()
        call ham%apply_op(psi_in, psi, tot_energy)
        print *, 'time FULL BASIS = ', tock(time)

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

        ! reduce basis
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call ham2%init(ns, nt, nb, params, basis_mask)
        call ham2%apply_op(psi_in, psi, tot_energy)
        time = tick()
        call ham2%apply_op(psi_in, psi, tot_energy)
        print *, 'time REDUCED BASIS = ', tock(time)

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

        print *
        c = (0.0_rp, 0.0_rp)
        do ib = 0, nb - 1
            do it = 0, nt - 1
                do is = 0, ns - 1
                    if (.not. basis_mask%mask(is,it,ib)) then
                        c = c + sum(psi(is,it,ib,:,:))
                    end if
                end do
            end do
        end do
        print *, 'sum of unused elements = ', c
        call test%assert(0.0_rp, real(c), tol=tol)
        call test%assert(0.0_rp, aimag(c), tol=tol)
        print *

        tot_energy = 0.125_rp

        call ham%apply_op(psi_in2, psi, tot_energy, herm_conjg=.true.)
        g(1) = sum(psi)

        call ham%apply_op(psi_in2, psi, tot_energy)
        f(1) = conjg(sum(psi))

        print *, g(1)
        print *, f(1)

        call test%assert(real(g(1)), real(f(1)), tol=tol)
        call test%assert(aimag(g(1)), aimag(f(1)), tol=tol)

    end subroutine test_THamiltonian


    subroutine test_get_initial_state(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: ele_in, tol
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(THamiltonian) :: ham
        complex(rp) :: g

        tol = 1.0e-14_rp
        ele_in = 1.0_rp / phys_h0

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        call vde_in_all_states(ele_in, vib_in, psi2, vde_params)

        call ham%init(ns, nt, nb, params)
        call ham%get_initial_state(ele_in, 'all', psi)

        g = sum(conjg(psi2 - psi) * (psi2 - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


        call vde_in_one_e_sym(ele_in, 'p', vib_in, psi2, vde_params)

        call ham%get_initial_state(ele_in, 'p', psi)

        g = sum(conjg(psi2 - psi) * (psi2 - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


     end subroutine test_get_initial_state


end module test_hamiltonian

module test_f_operator

    use envir
    use basis
    use model_params
    use lho_operators
    use fpotential
    use fpotential_x_repr
    use f_operator
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi_in2(:,:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()
        integer :: is, it, ib, lb, pp, d

        call precalc_sqrt_for_lho_ops(max(ns,nt,nb)+10)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        psi_in2 = (0.0_rp, 0.0_rp)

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
                            & * (0.728_rp, 0.0_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi_in2)

    end subroutine teardown


    subroutine test_TOperatorF(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, time, s, t, rho, phi, omegas(3)
        complex(rp) :: gg, ff, g(3), f(3), g2, f2
        type(TAllParams) :: params
        type(TOperatorF) :: f_op, f_op2
        type(TBasisMask) :: basis_mask
        integer :: d

        tol = 1e-10_rp
        tot_energy = 0.203_rp

        call init_parameters_of_model1(params)
        omegas = [params%omg_sym, params%omg_bend, params%omg_asym]
        call f_op%init(ns, nt, nb, omegas, params%vde_params)

        call init_fpotential(omegas(1), omegas(2), omegas(3))
        call init_fpotential_x_repr(omegas(1), omegas(2), omegas(3))

        time = tick()
        call f_op%precalc_energy_terms(tot_energy)
        print *, 'energy time = ', tock(time)

        time = tick()
        call full_f_op(psi_in, psi, tot_energy, params%vde_params)
        print *, 'old time = ', tock(time)

        g2 = sum(psi)

        time = tick()
        call f_op%apply_op(psi_in, psi)
        print *, 'new time = ', tock(time)

        f2 = sum(psi)

        print *, g2
        print *, f2

        call test%assert(real(g2), real(f2), tol=tol)
        call test%assert(aimag(g2), aimag(f2), tol=tol)

        ! basis reduction
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call f_op2%init(ns, nt, nb, omegas, params%vde_params, basis_mask)
        call f_op2%precalc_energy_terms(tot_energy)

        time = tick()
        call f_op2%apply_op(psi_in, psi)
        print *, 'time basis reduced = ', tock(time)

        f2 = sum(psi)

        print *, g2
        print *, f2

        call test%assert(real(g2), real(f2), tol=tol)
        call test%assert(aimag(g2), aimag(f2), tol=tol)

      
        ! test hermitian conjugate
        call f_op%apply_op(psi_in2, psi, herm_conjg=.true.)
        gg = sum(psi)

        call f_op%apply_op(psi_in2, psi)
        ff = conjg(sum(psi))

        print *, gg
        print *, ff

        call test%assert(real(gg), real(ff), tol=tol)
        call test%assert(aimag(gg), aimag(ff), tol=tol)

       
        tol = 1.0e-10_rp
        tot_energy = 0.073_rp
        s = 1.02_rp
        t = -0.31_rp
        rho = 0.87_rp
        phi = 4.71_rp

        time = tick()
        call full_f_op_x_repr(psi_in, tot_energy, s, t, rho, phi, g, &
            & params%vde_params)
        print *, 'time = ', tock(time)

        call f_op%precalc_energy_terms(tot_energy)
        time = tick()
        call f_op%apply_op(psi_in, psi)
        print *, 'time = ', tock(time)

        f(1) = vib_fn_expansion_x_repr(psi(:,:,:,:,1), s, t, rho, phi)
        f(2) = vib_fn_expansion_x_repr(psi(:,:,:,:,2), s, t, rho, phi)
        f(3) = vib_fn_expansion_x_repr(psi(:,:,:,:,3), s, t, rho, phi)

        do d = 1, 3
            print *, g(d)
            print *, f(d)
            print *
    
            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do
 
    end subroutine test_TOperatorF

 
end module test_f_operator

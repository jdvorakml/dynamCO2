module test_emh0_operator

    use envir
    use basis
    use lho_operators
    use emh0_operator
    use emh0_operator_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi_in(:,:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()
        integer :: is, it, ib, lb, d, pp

        call precalc_sqrt_for_lho_ops(max(ns,nt,nb)+10)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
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


    subroutine test_TOperatorEmH0(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tol, tot_energy, s, t, rho, phi
        real(rp) :: omg_sym, omg_bend, omg_asym, time, time2, time3
        complex(rp) :: g(3), f(3)
        type(TOperatorEmH0) :: emh0_op
        type(TAllParams) :: params
        type(TBasisMask) :: basis_mask
        integer :: d

        tot_energy = 0.036_rp
        tol = 1.0e-10_rp
        s = 0.73_rp
        t = 0.32_rp
        rho = 0.81_rp
        phi = -5.16_rp

        call init_parameters_of_model1(params)
        omg_sym = params%omg_sym
        omg_bend = params%omg_bend
        omg_asym = params%omg_asym

        call init_emh0_x_repr(omg_sym, omg_bend, omg_asym)
        call emh0_op_x_repr(psi_in, tot_energy, s, t, rho, phi, g)

        !emh0_op = TOperatorEmH0(ns, nt, nb)
        call emh0_op%init(ns, nt, nb, [omg_sym, omg_bend, omg_asym])
        call emh0_op%precalc_energies(tot_energy)
        time3 = tick()
        call emh0_op%apply_op(psi_in, psi)
        time = tock(time3)
        print *, 'time - full basis = ', time, ' s'

        do d = 1, 3
            f(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        do d = 1, 3
            print *, g(d)
            print *, f(d)

            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do

        ! use basis reduction
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call emh0_op%init(ns, nt, nb, [omg_sym, omg_bend, omg_asym], &
            & basis_mask=basis_mask)
        call emh0_op%precalc_energies(tot_energy)
        time3 = tick()
        call emh0_op%apply_op(psi_in, psi)
        time2 = tock(time3)
        print *, 'time - reduced basis = ', time2, ' s'
        print *, 'time ratio = ', time / time2

        do d = 1, 3
            f(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        do d = 1, 3
            print *, g(d)
            print *, f(d)

            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do


    end subroutine test_TOperatorEmH0

end module test_emh0_operator

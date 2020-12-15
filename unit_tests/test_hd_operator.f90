module test_hd_operator

    use envir
    use basis
    use model_params
    use lho_operators
    use hd_operator
    use hd_operator_x_repr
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
                            & * (0.175_rp, -0.23_rp) * exp(-2.0_rp * pp)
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
        type(TModel) :: model
        type(THdParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call get_model_parameters('model1', 'full', model)
        params = model%hd_params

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
        type(TModel) :: model
        type(THdParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call get_model_parameters('model1', 'full', model)
        params = model%hd_params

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


    subroutine test_hd_op(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: model
        type(THdParams) :: params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g(3), f(3)
        real(rp) :: s, t, rho, phi, tol, time, time2, time3
        integer :: d

        tol = 1.0e-6
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call get_model_parameters('model1', 'full', model)
        params = model%hd_params

        call hd_op_x_repr(psi_in, s, t, rho, phi, g, params)

        time3 = tick()
        call hd_op(psi_in, psi, params)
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

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        time3 = tick()
        call hd_op(psi_in, psi, params, basis_mask)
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

    end subroutine test_hd_op


end module test_hd_operator

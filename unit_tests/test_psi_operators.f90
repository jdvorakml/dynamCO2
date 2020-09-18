module test_psi_operators

    use envir
    use basis
    use general
    use psi_operators
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi2(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, j, d, pp

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi2(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)

        do d = 1, 3
            do ib = 0, nb_size - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt_size - 1
                        do is = 0, ns_size - 1
                            pp = is+it+ib+lb+d
                            psi(is,it,ib,lb,d) = (-1)*pp &
                                & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                        end do
                    end do
                end do
            end do
        end do

        !psi = (0.0_rp, 0.0_rp)
        !psi(0,0,0,0,1) = (1.0_rp, 0.0_rp)


    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi2)

    end subroutine teardown


    subroutine test_s_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        do d = 1, 3
            g = xs * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
                
            call s_on_psi(d, psi, psi2, s0=s0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_s_on_psi

    
    subroutine test_spoly_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi, coefs(5), p
        integer :: d

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        coefs = [1.2_rp, -0.23_rp, 4.1_rp, 0.36_rp, -0.78_rp]
        p = polynomial_horner(xs, coefs)

        do d = 1, 3
            g = p * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
                
            call spoly_on_psi(d, psi, psi2, coefs, s0=s0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_spoly_on_psi


    subroutine test_t_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        do d = 1, 3
            g = xt * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
                
            call t_on_psi(d, psi, psi2, t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_t_on_psi


    subroutine test_t2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        do d = 1, 3
            g = xt**2 * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call t2_on_psi(d, psi, psi2, t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_t2_on_psi


    subroutine test_t4_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        do d = 1, 3
            g = xt**4 * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call t4_on_psi(d, psi, psi2, t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            print *, g
            print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_t4_on_psi


end module test_psi_operators

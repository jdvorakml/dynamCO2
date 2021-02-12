module test_psi_operators

    use envir
    use basis
    use lho_operators
    use psi_operators
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi2(:,:,:,:,:), &
        & psi_p(:,:,:,:,:), psi_m(:,:,:,:,:), psi3(:,:,:,:,:)
    type(TBasisMask) :: basis_mask
    integer, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()
        integer :: is, it, ib, lb, j, d, pp

        call precalc_sqrt_for_lho_ops(80)
        call init_basis_reduction(ns, nt, nb, basis_mask)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi3(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_p(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_m(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)
        psi_p = (0.0_rp, 0.0_rp)
        psi_m = (0.0_rp, 0.0_rp)

        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            pp = is+it+ib+lb+d
                            psi(is,it,ib,lb,d) = (-1)*pp &
                                & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                        end do
                    end do
                end do
            end do
        end do

        ! psi_p for Qp, Qp2
        do d = 1, 3
            do ib = 0, nb - 4
                j = lval(ib)
                do lb = -j, 0, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            pp = is+it+ib+lb+d
                            psi_p(is,it,ib,lb,d) = (-1)*pp &
                                & * (-0.218_rp, 0.097_rp) * exp(-1.4_rp * pp)
                        end do
                    end do
                end do
            end do
        end do

        ! psi_p for Qm, Qm2
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = 0, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            pp = is+it+ib+lb+d
                            psi_m(is,it,ib,lb,d) = (-1)*pp &
                                & * (-0.437_rp, -0.606_rp) * exp(-1.4_rp * pp)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi2, psi3, psi_p, psi_m)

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
                
            call s_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), s0=s0)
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
        complex(rp) :: g, f, f2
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
            
            call spoly_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), coefs, s0=s0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call spoly_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), coefs, s0=s0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            !print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
         end do

    end subroutine test_spoly_on_psi


    subroutine test_t_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, f2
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
                
            call t_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call t_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_t_on_psi


    subroutine test_t2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, f2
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
                
            call t2_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
 
            call t2_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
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
                
            call t4_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
        end do

    end subroutine test_t4_on_psi


    subroutine test_Qp_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q * vib_fn_expansion_x_repr(psi_p(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qp_on_psi(psi_p(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call Qp_on_psi(psi_p(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            !print *, g
            !print *, f
            !print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_Qp_on_psi


    subroutine test_Qm_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(-imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q * vib_fn_expansion_x_repr(psi_m(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qm_on_psi(psi_m(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call Qm_on_psi(psi_m(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            !print *, g
            !print *, f
            !print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_Qm_on_psi


    subroutine test_Qp2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, h, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q**2 * vib_fn_expansion_x_repr(psi_p(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qp2_on_psi(psi_p(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
 
            call Qp2_on_psi(psi_p(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call Qp_on_psi(psi_p(:,:,:,:,d), psi3(:,:,:,:,d), r0=r0)
            call Qp_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            h = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            !print *, f2
            !print *, h
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(real(g), real(h), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
            call test%assert(aimag(g), aimag(h), tol=tol)
        end do

    end subroutine test_Qp2_on_psi

    
    subroutine test_Qm2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, h, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(-imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q**2 * vib_fn_expansion_x_repr(psi_m(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qm2_on_psi(psi_m(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call Qm2_on_psi(psi_m(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call Qm_on_psi(psi_m(:,:,:,:,d), psi3(:,:,:,:,d), r0=r0)
            call Qm_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            h = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            !print *, g
            !print *, f
            !print *, f2
            !print *, h
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(real(g), real(h), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
            call test%assert(aimag(g), aimag(h), tol=tol)
        end do

    end subroutine test_Qm2_on_psi


    subroutine test_rho2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r**2

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call rho2_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
 
            call rho2_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0, &
                & basis_mask=basis_mask)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            !print *, g
            !print *, f
            !print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_rho2_on_psi


    subroutine test_rho4_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: g, f, h, q
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d

        tol = 1e-6_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r**4

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        do d = 1, 3
            g = q * vib_fn_expansion_x_repr(psi(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call rho4_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
 
            call rho2_on_psi(psi(:,:,:,:,d), psi3(:,:,:,:,d), r0=r0)
            call rho2_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            h = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
 
            !print *, g
            !print *, f
            !print *, h
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(real(g), real(h), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(aimag(g), aimag(h), tol=tol)
        end do

    end subroutine test_rho4_on_psi


    subroutine test_spoly_on_psi_time(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: f, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi, coefs(5), p, time, &
            & time2, time3
        integer :: d, i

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

        time3 = tick()
        f = (0.0_rp, 0.0_rp)
        do i = 1, 100
            do d = 1, 3
                call spoly_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), coefs, s0=s0)
                f = f + psi(0,0,0,0,d)
            end do
        end do
        time = tock(time3)

        time3 = tick()
        f2 = (0.0_rp, 0.0_rp)
        do i = 1, 100
            do d = 1, 3
                call spoly_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), coefs, s0=s0, &
                    & basis_mask=basis_mask)
                f2 = f2 + psi(0,0,0,0,d)
            end do
        end do
        time2 = tock(time3)

        print *, f
        print *, f2
        call test%assert(real(f), real(f2), tol=tol)
        call test%assert(aimag(f), aimag(f2), tol=tol)

        print *, 'time 1 = ', time, ' s'
        print *, 'time 2 = ', time2, ' s'
        print *, 'time ratio = ', time / time2

    end subroutine test_spoly_on_psi_time


    subroutine test_t_on_psi_time(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: f, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi, &
            & time, time2, time3
        integer :: d, i

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        d = 2 
        f = (0.0_rp, 0.0_rp)
        time3 = tick()
        do i = 1, 100
            call t_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = f + psi2(0,0,0,0,d)
        end do
        time = tock(time3)
        print *, 'TIME = ', time

        f2 = (0.0_rp, 0.0_rp)
        time3 = tick()
        do i = 1, 100
            call t_on_psi(psi(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0, &
                    & basis_mask=basis_mask)
            f2 = f2 + psi2(0,0,0,0,d)
        end do
        time2 = tock(time3)
        print *, 'TIME = ', time2
        print *, 'TIME ratio = ', time / time2
        print *, f
        print *, f2

        call test%assert(real(f), real(f2), tol=tol)
        call test%assert(aimag(f), aimag(f2), tol=tol)

    end subroutine test_t_on_psi_time


    subroutine test_restricted_spoly_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi, coefs(5), p
        integer :: d, nsmin, rns, ntmin, rnt, nsmax, ntmax, is, it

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

        is = 10
        nsmin = is - 4
        rns = 0
        nsmax = is + 4 !nsmin + rns - 1
        it = 7
        ntmin = it - 2
        rnt = nt
        ntmax = it + 2 !ntmin + rnt - 1

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
      !  print *, repeat('-', 50)
        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,0,0,d) = (5.87_rp, -9.87_rp)
            rpsi(is,it,0,0,d) = (5.87_rp, -9.87_rp)

            g = p * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call spoly_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), coefs, s0=s0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_spoly_on_psi(nsmin, ntmin, 0, rpsi(:,:,:,:,d), &
                & rpsi2(:,:,:,:,d), coefs, s0=s0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(nsmin:nsmax, ntmin:ntmax,:,:,:) = rpsi2(:,:,:,:,:)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
           
           ! print *
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
         end do

         deallocate(rpsi, rpsi2)

    end subroutine test_restricted_spoly_on_psi

    
    subroutine test_restricted_t_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi 
        integer :: d, nsmin, rns, ntmin, rnt, nsmax, ntmax, is, it

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        is = 10
        nsmin = is - 4
        rns = 0
        nsmax = is + 4 !nsmin + rns - 1
        it = 7
        ntmin = it - 2
        rnt = nt
        ntmax = it + 2 !ntmin + rnt - 1

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
        !print *, repeat('-', 50)
        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,0,0,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,0,0,d) = (0.347_rp, -8.24_rp)

            g = xt * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call t_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_t_on_psi(nsmin, ntmin, 0, rpsi(:,:,:,:,d), &
                & rpsi2(:,:,:,:,d), t0=t0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(nsmin:nsmax, ntmin:ntmax,:,:,:) = rpsi2(:,:,:,:,:)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
           
          !  print *
          !  print *, g
          !  print *, f
          !  print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
         end do

         deallocate(rpsi, rpsi2)

    end subroutine test_restricted_t_on_psi


    subroutine test_restricted_t2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi 
        integer :: d, nsmin, rns, ntmin, rnt, nsmax, ntmax, is, it

        tol = 1e-6_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        is = 10
        nsmin = is - 4
        rns = 0
        nsmax = is + 4 !nsmin + rns - 1
        it = 7
        ntmin = it - 2
        rnt = nt
        ntmax = it + 2 !ntmin + rnt - 1

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,0:nb-1,-2:2,3))
       ! print *, repeat('-', 50)
        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,0,0,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,0,0,d) = (0.347_rp, -8.24_rp)

            g = xt**2 * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
            
            call t2_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), t0=t0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_t2_on_psi(nsmin, ntmin, 0, rpsi(:,:,:,:,d), &
                & rpsi2(:,:,:,:,d), t0=t0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(nsmin:nsmax, ntmin:ntmax,:,:,:) = rpsi2(:,:,:,:,:)
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)
           
           ! print *
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
         end do

         deallocate(rpsi, rpsi2)

    end subroutine test_restricted_t2_on_psi


    subroutine test_restricted_Qp_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d, nbmin, nbmax, dnb, is, it, ib, lb

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        is = 0
        it = 0
        ib = 51
        lb = 1
        dnb = 4
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))
        allocate(rpsi2(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))

        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

            g = q * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qp_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_Qp_on_psi(nbmin, rpsi(:,:,:,:,d), rpsi2(:,:,:,:,d), r0=r0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(:,:,nbmin:nbmax,:,:) = rpsi2
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

           ! print *
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_restricted_Qp_on_psi


    subroutine test_restricted_Qm_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d, nbmin, nbmax, dnb, is, it, ib, lb

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(-imag_i * phi)

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        is = 0
        it = 0
        ib = 51
        lb = 1
        dnb = 4
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))
        allocate(rpsi2(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))

        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

            g = q * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qm_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_Qm_on_psi(nbmin, rpsi(:,:,:,:,d), rpsi2(:,:,:,:,d), r0=r0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(:,:,nbmin:nbmax,:,:) = rpsi2
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

          !  print *
          !  print *, g
          !  print *, f
          !  print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_restricted_Qm_on_psi


    subroutine test_restricted_Qp2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d, nbmin, nbmax, dnb, is, it, ib, lb

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(imag_i * phi)
        q = q**2

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        is = 0
        it = 0
        ib = 51
        lb = -1
        dnb = 4
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))
        allocate(rpsi2(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))

        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

            g = q * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qp2_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_Qp2_on_psi(nbmin, rpsi(:,:,:,:,d), rpsi2(:,:,:,:,d), r0=r0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(:,:,nbmin:nbmax,:,:) = rpsi2
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

           ! print *
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_restricted_Qp2_on_psi


    subroutine test_restricted_Qm2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d, nbmin, nbmax, dnb, is, it, ib, lb

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r * exp(-imag_i * phi)
        q = q**2

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        is = 0
        it = 0
        ib = 51
        lb = 1
        dnb = 4
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))
        allocate(rpsi2(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))

        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

            g = q * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call Qm2_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_Qm2_on_psi(nbmin, rpsi(:,:,:,:,d), rpsi2(:,:,:,:,d), r0=r0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(:,:,nbmin:nbmax,:,:) = rpsi2
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

           ! print *
           ! print *, g
           ! print *, f
           ! print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_restricted_Qm2_on_psi


    subroutine test_restricted_rho2_on_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f, q, f2
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: d, nbmin, nbmax, dnb, is, it, ib, lb

        tol = 1e-5_rp
        xs = -0.71_rp
        xt = 0.43_rp
        r = 0.13_rp
        phi = -9.12_rp
        q = r**2

        s0 = 0.29_rp
        t0 = 1.27_rp
        r0 = 0.875_rp

        is = 0
        it = 0
        ib = 51
        lb = 1
        dnb = 5
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))
        allocate(rpsi2(0:ns-1, 0:nt-1, nbmin:nbmax, -2:2, 3))

        do d = 1, 3
            rpsi = (0.0_rp, 0.0_rp)
            rpsi2 = (0.0_rp, 0.0_rp)
    
            psi3 = (0.0_rp, 0.0_rp)
            psi3(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
            rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

            g = q * vib_fn_expansion_x_repr(psi3(:,:,:,:,d), xs, xt, r, &
                phi, s0=s0, t0=t0, r0=r0)
                
            call rho2_on_psi(psi3(:,:,:,:,d), psi2(:,:,:,:,d), r0=r0)
            f = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

            call restricted_rho2_on_psi(nbmin, rpsi(:,:,:,:,d), rpsi2(:,:,:,:,d), r0=r0)
            psi2 = (0.0_rp, 0.0_rp)
            psi2(:,:,nbmin:nbmax,:,:) = rpsi2
            f2 = vib_fn_expansion_x_repr(psi2(:,:,:,:,d), xs, xt, r, phi, &
                & s0=s0, t0=t0, r0=r0)

          !  print *
          !  print *, g
          !  print *, f
          !  print *, f2
            call test%assert(real(g), real(f), tol=tol)
            call test%assert(aimag(g), aimag(f), tol=tol)
            call test%assert(real(g), real(f2), tol=tol)
            call test%assert(aimag(g), aimag(f2), tol=tol)
        end do

    end subroutine test_restricted_rho2_on_psi

end module test_psi_operators

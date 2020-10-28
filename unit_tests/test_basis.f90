module test_basis

    use envir
    use basis
    use zofu
    implicit none

    contains

    subroutine test_lval(test)
        class(unit_test_type), intent(inout) :: test

        call test%assert(0, lval(0))
        call test%assert(1, lval(1))
        call test%assert(1, lval(5))
        call test%assert(1, lval(131))
        call test%assert(2, lval(2))
        call test%assert(2, lval(4))
        call test%assert(2, lval(122))

    end subroutine test_lval


    subroutine test_vib_fn_expansion_x_repr(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi(:,:,:,:)
        complex(rp) :: c0, c1, c2, c3, c4, g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: ns, nt, nb

        ns = 10
        nt = 4
        nb = 5

        tol = 1e-8_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        c0 = 2.34_rp
        c1 = -3.68_rp
        c2 = 7.81_rp
        c3 = -0.26_rp * imag_i
        c4 = (-9.98_rp, 6.78_rp)

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        psi = (0.0_rp, 0.0_rp)
        psi(0,0,0,0) = c0
        psi(6,0,0,0) = c1
        psi(5,3,4,2) = c2
        psi(0,0,3,-1) = c3
        psi(2,3,4,0) = c4

        g = (0.0_rp, 0.0_rp)
        g = g + c0 * vib_basis_fn_x_repr(0,0,0,0,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c1 * vib_basis_fn_x_repr(6,0,0,0,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c2 * vib_basis_fn_x_repr(5,3,4,2,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c3 * vib_basis_fn_x_repr(0,0,3,-1,xs,xt,r,phi, s0=s0, t0=t0, &
            & r0=r0)
        g = g + c4 * vib_basis_fn_x_repr(2,3,4,0,xs,xt,r,phi, s0=s0, t0=t0, & 
            & r0=r0)
        f = vib_fn_expansion_x_repr(psi, xs, xt, r, phi, s0=s0, t0=t0, r0=r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        deallocate(psi)
        
    end subroutine test_vib_fn_expansion_x_repr


end module test_basis

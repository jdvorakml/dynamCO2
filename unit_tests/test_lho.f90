module test_lho

    use envir
    use general
    use lho
    use zofu
    implicit none

    contains

    ! factor 1.0 / sqrt(2**n * n! * sqrt(pi))
    real(rp) function hermite_norm(n)
        integer, intent(in) :: n

        hermite_norm = 1.0_rp / sqrt(2**n * factorial(n) * sqrt(pi))
         
    end function hermite_norm


    subroutine test_hermite(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: h0, h1, h5, tol, x

        tol = 1.0e-12_rp
        x = -0.7236_rp
        h0 = 1.0_rp * hermite_norm(0)
        h1 = 2.0_rp * x 
        h1 = h1 * hermite_norm(1)
        h5 = 32.0_rp * x**5 - 160.0_rp * x**3 + 120.0_rp * x
        h5 = h5 * hermite_norm(5)

        call test%assert(h0, hermite(0, x), tol=tol)
        call test%assert(h1, hermite(1, x), tol=tol)
        call test%assert(h5, hermite(5, x), tol=tol)

    end subroutine test_hermite


    subroutine test_laguerre(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: l0, l1, l3, alp, x, tol

        tol = 1.0e-12_rp
        alp = 0.658_rp
        x = -10.376_rp

        l0 = 1.0_rp
        l1 = 1.0  + alp - x
        l3 = 1.0_rp / 6.0_rp * (-x**3 + 3.0_rp * (alp + 3) * x**2 &
            & - 3.0_rp * (alp + 2) * (alp + 3) * x &
            & + (alp + 1) * (alp + 2) * (alp + 3))

        call test%assert(l0, laguerre(0, alp, x), tol=tol)
        call test%assert(l1, laguerre(1, alp, x), tol=tol)
        call test%assert(l3, laguerre(3, alp, x), tol=tol)

    end subroutine test_laguerre


    subroutine test_lho_basis_fn(test)
        class(unit_test_type), intent(inout) :: test
        real(rp), allocatable :: x(:), f03(:), f55(:)
        real(rp) :: x0, tol, h
        integer :: n, i
    
        tol = 1.0e-6_rp
        x0 = 0.8347_rp
        n = 1000

        allocate(x(n))
        allocate(f03(n))
        allocate(f55(n))
        do i = 1, n
            x(i) = -5.0_rp + (i - 1) * 10.0_rp / (n - 1)
        end do

        do i = 1, n
            f03(i) = lho_basis_fn(0, x(i), x0) * lho_basis_fn(3, x(i), x0)
            f55(i) = lho_basis_fn(5, x(i), x0)**2 
        end do
        h = x(2) - x(1)

        call test%assert(0.0_rp, integrate_trap(f03, h), tol=tol)
        call test%assert(1.0_rp, integrate_trap(f55, h), tol=tol)
    
        deallocate(x)
        deallocate(f03)
        deallocate(f55)

    end subroutine test_lho_basis_fn

    
    subroutine test_lho2d_basis_fn_radial(test)
        class(unit_test_type), intent(inout) :: test
        real(rp), allocatable :: x(:), f1(:), f2(:), f3(:)
        real(rp) :: x0, tol, h, s
        integer :: n, i
    
        tol = 1.0e-6_rp
        x0 = 0.2082_rp
        n = 1000

        allocate(x(n))
        allocate(f1(n), f2(n), f3(n))
        do i = 1, n
            x(i) = 0.0_rp + (i - 1) * 5.0_rp / (n - 1)
        end do

        ! dV = r dr
        do i = 1, n
            f1(i) = x(i) * lho2d_basis_fn_radial(4, 2, x(i), x0) &
                & * lho2d_basis_fn_radial(2, 2, x(i), x0)
            f2(i) = x(i) * lho2d_basis_fn_radial(1, -3, x(i), x0) &
                & * lho2d_basis_fn_radial(5, -3, x(i), x0)
            f3(i) = x(i) * lho2d_basis_fn_radial(7, -3, x(i), x0) &
                & * lho2d_basis_fn_radial(7, -3, x(i), x0)
          end do
        h = x(2) - x(1)
    
        s = integrate_trap(f1, h)
        call test%assert(0.0_rp, integrate_trap(f1, h), tol=tol)
        s = integrate_trap(f2, h)
        call test%assert(0.0_rp, integrate_trap(f2, h), tol=tol)
        s = integrate_trap(f3, h)
        call test%assert(1.0_rp, integrate_trap(f3, h), tol=tol)
    
        deallocate(x, f1, f2, f3)

    end subroutine test_lho2d_basis_fn_radial


    subroutine test_lho2d_basis_fn_angle(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: f1(:), f2(:)
        complex(rp) :: s
        real(rp), allocatable :: x(:)
        real(rp) :: tol, h
        integer :: n, i
    
        tol = 1.0e-6_rp
        n = 1000

        allocate(x(n))
        allocate(f1(n), f2(n))
        do i = 1, n
            x(i) = 0.0_rp + (i - 1) * 2.0_rp * pi / (n - 1)
        end do

        do i = 1, n
            f1(i) = conjg(lho2d_basis_fn_angle(3, x(i))) &
                & * lho2d_basis_fn_angle(-2, x(i))
            f2(i) = conjg(lho2d_basis_fn_angle(-2, x(i))) &
                & * lho2d_basis_fn_angle(-2, x(i))
           end do
        h = x(2) - x(1)

        s = integrate_trap(f1, h)
        call test%assert(0.0_rp, real(s), tol=tol)
        call test%assert(0.0_rp, aimag(s), tol=tol)
        s = integrate_trap(f2, h)
        call test%assert(1.0_rp, real(s), tol=tol)
        call test%assert(0.0_rp, aimag(s), tol=tol)
    
        deallocate(x)
        deallocate(f1)
        deallocate(f2)

    end subroutine test_lho2d_basis_fn_angle


    subroutine test_lho2d_basis_fn(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: f1(:,:), f2(:,:)
        complex(rp) :: res, s
        real(rp) :: x, y, tol, hx, hy, r0
        integer :: nx, ny, i, j
    
        tol = 1.0e-5_rp
        r0 = 0.434_rp
        nx = 2000
        ny = 2200

        allocate(f1(ny,nx), f2(ny,nx))
        do j = 1, nx
            x = 0.0_rp + (j - 1) * 5.0_rp / (nx - 1)
            do i = 1, ny
                y = 0.0_rp + (i - 1) * 2.0_rp * pi / (ny - 1) 
                f1(i,j) = x * conjg(lho2d_basis_fn(4, 2, x, y, r0)) &
                & * lho2d_basis_fn(4, 2, x, y, r0)
                f2(i,j) = x * conjg(lho2d_basis_fn(3, 3, x, y, r0)) &
                & * lho2d_basis_fn(6, -4, x, y, r0)
           end do
        end do
        hx = 5.0_rp / (nx - 1)
        hy = 2.0_rp * pi / (ny - 1)

        res = (1.0_rp, 0.0_rp)
        s = integrate_trap2d(f1, hx, hy)
        call test%assert(real(res), real(s), tol=tol)
        call test%assert(aimag(res), aimag(s), tol=tol)

        res = (0.0_rp, 0.0_rp)
        s = integrate_trap2d(f2, hx, hy)
        call test%assert(real(res), real(s), tol=tol)
        call test%assert(aimag(res), aimag(s), tol=tol)
    
        deallocate(f1, f2)

    end subroutine test_lho2d_basis_fn


    subroutine test_fn_expansion_in_lho_basis_real(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tol, coefs(0:7), f, g, x, x0

        tol = 1e-10_rp
        coefs = 0.0_rp
        coefs(0) = 5.07_rp
        coefs(6) = -2.24_rp
        x = -3.682_rp
        x0 = 1.209_rp
        g = 5.07_rp * lho_basis_fn(0, x, x0) &
            & - 2.24_rp * lho_basis_fn(6, x, x0)
        f = fn_expansion_in_lho_basis_real(coefs, x, x0)

        call test%assert(g, f, tol=tol)

    end subroutine test_fn_expansion_in_lho_basis_real


    subroutine test_fn_expansion_in_lho_basis_cmplx(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:7), f, g
        real(rp) :: tol, x, x0

        tol = 1e-10_rp
        coefs = (0.0_rp, 0.0_rp)
        coefs(0) = (5.07_rp, -8.367_rp)
        coefs(6) = (-2.24_rp, 5.398_rp)
        x = -3.682_rp
        x0 = 1.209_rp
        g = coefs(0) * lho_basis_fn(0, x, x0) &
            & + coefs(6) * lho_basis_fn(6, x, x0)
        f = fn_expansion_in_lho_basis_cmplx(coefs, x, x0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_fn_expansion_in_lho_basis_cmplx


    subroutine test_fn_expansion_in_lho2d_basis(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:15,-2:2)
        real(rp) :: tol, r, phi, r0
        complex(rp) :: f, g

        tol = 1e-10_rp
        r = 3.682_rp
        phi = 4.781_rp
        r0 = 1.209_rp
        f = (0.0_rp, 0.0_rp)
        g = (0.0_rp, 0.0_rp)
        coefs = 0.0_rp
        
        coefs(0,0) = (1.35_rp, -5.36_rp)
        coefs(1,-1) = (2.85_rp, 6.24_rp)
        coefs(6,2) = (-0.79_rp, -2.71_rp)
        g = g + coefs(0,0) * lho2d_basis_fn(0,0, r, phi, r0)
        g = g + coefs(1,-1) * lho2d_basis_fn(1,-1, r, phi, r0)
        g = g + coefs(6,2) * lho2d_basis_fn(6,2, r, phi, r0)

        f = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_fn_expansion_in_lho2d_basis


end module test_lho

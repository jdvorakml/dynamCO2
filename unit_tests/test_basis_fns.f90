module test_basis_fns

    use envir
    use general
    use basis_fns
    use zofu
    implicit none

    contains

    ! factor 1.0 / sqrt(2**n * n! * sqrt(pi))
    real(rp) function hermite_norm(n)
        integer, intent(in) :: n

        hermite_norm = 1.0_rp / sqrt(2**n * factorial(n) * sqrt(pi))
         
    end function hermite_norm


    subroutine test_factorial(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: fact0, fact1, fact5, fact10, tol

        tol = 1.0e-12_rp
        fact0 = 1.0_rp
        fact1 = 1.0_rp
        fact5 = 120.0_rp
        fact10 = 3628800.0_rp

        call test%assert(fact0, factorial(0), tol=tol)
        call test%assert(fact1, factorial(1), tol=tol)
        call test%assert(fact5, factorial(5), tol=tol)
        call test%assert(fact10, factorial(10), tol=tol)

    end subroutine test_factorial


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
        x = -2.376_rp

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
        x0 = 0.1347_rp
        n = 1000

        allocate(x(n))
        allocate(f03(n))
        allocate(f55(n))
        do i = 1, n
            x(i) = -1.0_rp + (i - 1) * 2.0_rp / (n - 1)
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
        real(rp) :: x0, tol, h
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

        call test%assert(0.0_rp, integrate_trap(f1, h), tol=tol)
        call test%assert(0.0_rp, integrate_trap(f2, h), tol=tol)
        call test%assert(1.0_rp, integrate_trap(f3, h), tol=tol)
    
        deallocate(x)
        deallocate(f1)
        deallocate(f2)
        deallocate(f3)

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
            f1(i) = lho2d_basis_fn_angle(3, x(i)) &
                & * lho2d_basis_fn_angle(-2, x(i))
            f2(i) = lho2d_basis_fn_angle(-5, x(i)) &
                & * lho2d_basis_fn_angle(-5, x(i))
           end do
        h = x(2) - x(1)

        s = integrate_trap(f1, h)
        call test%assert(0.0_rp, real(s), tol=tol)
        call test%assert(0.0_rp, aimag(s), tol=tol)
         s = integrate_trap(f2, h)
        call test%assert(0.0_rp, real(s), tol=tol)
        call test%assert(0.0_rp, aimag(s), tol=tol)
    
        deallocate(x)
        deallocate(f1)
        deallocate(f2)

    end subroutine test_lho2d_basis_fn_angle



end module test_basis_fns

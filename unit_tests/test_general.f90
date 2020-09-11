module test_general

    use envir
    use general
    use zofu
    implicit none

    contains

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


    subroutine test_integrate_trap_real(test)
        class(unit_test_type), intent(inout) :: test
        real(rp), allocatable :: f(:)
        real(rp) :: x, tol, h
        integer :: n, i
    
        tol = 1.0e-6_rp
        n = 1000
        allocate(f(n))
        do i = 1, n
            x = 0.0_rp + (i - 1) * pi / (n - 1)
            f(i) = sin(x)
        end do
        h = pi / (n - 1)

        call test%assert(2.0_rp, integrate_trap_real(f, h), tol=tol)
        deallocate(f)

    end subroutine test_integrate_trap_real


    subroutine test_integrate_trap_cmplx(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: f(:)
        complex(rp) :: s
        real(rp) :: x, tol, h
        integer :: n, i
    
        tol = 1.0e-6_rp
        n = 1000
        allocate(f(n))
        do i = 1, n
            x = 0.0_rp + (i - 1) * 0.5_rp * pi / (n - 1)
            f(i) = exp(imag_i * x)
        end do
        h = 0.5_rp * pi / (n - 1)
    
        s = integrate_trap_cmplx(f, h)
        call test%assert(1.0_rp, real(s), tol=tol)
        call test%assert(1.0_rp, aimag(s), tol=tol)
        deallocate(f)

    end subroutine test_integrate_trap_cmplx


end module test_general


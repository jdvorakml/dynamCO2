module test_general

    use envir
    use general
    use zofu
    implicit none

    contains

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


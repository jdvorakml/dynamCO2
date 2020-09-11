module general

    ! =========================================================================
    ! Auxiliary numerical procedures
    ! =========================================================================

    use envir
    implicit none

    interface integrate_trap
        module procedure integrate_trap_real, integrate_trap_cmplx
    end interface integrate_trap

    contains

    real(rp) function factorial(n)
        integer, intent(in) :: n
        real(rp) :: s
        integer :: i

        s = 1.0_rp
        do i = 2, n
            s = s * i
        end do
        factorial = s

    end function factorial

    ! -------------------------------------------------------------------------
    ! integration - trapezoidal rule
    ! -------------------------------------------------------------------------
    ! calculate integral \int f(x) dx using trapezoidal rule
    !   I = h * (\sum_i=1,N f_i - (f_1 + f_N) / 2)
    !   
    ! real version
    real(rp) function integrate_trap_real(f, h)
        real(rp), intent(in) :: f(:), h
        integer :: n
        real(rp) :: s

        n = size(f)
        s = sum(f)
        s = s - 0.5_rp * (f(1) + f(n))
        integrate_trap_real = s * h

    end function integrate_trap_real

    ! complex version
    complex(rp) function integrate_trap_cmplx(f, h)
        complex(rp), intent(in) :: f(:)
        real(rp), intent(in) :: h
        integer :: n
        complex(rp) :: s

        n = size(f)
        s = sum(f)
        s = s - 0.5_rp * (f(1) + f(n))
        integrate_trap_cmplx = s * h

    end function integrate_trap_cmplx
    ! -------------------------------------------------------------------------

end module general

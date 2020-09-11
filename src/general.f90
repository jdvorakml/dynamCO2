module general

    use envir
    implicit none

    interface integrate_trap
        module procedure integrate_trap_real, integrate_trap_cmplx
    end interface integrate_trap

    contains

    real(rp) function integrate_trap_real(f, h)
        real(rp), intent(in) :: f(:), h
        integer :: n
        real(rp) :: s

        n = size(f)
        s = sum(f)
        s = s - 0.5_rp * (f(1) + f(n))
        integrate_trap_real = s * h

    end function integrate_trap_real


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

end module general

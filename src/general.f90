module general

    ! =========================================================================
    ! Auxiliary numerical procedures
    ! =========================================================================

    use envir
    implicit none

    interface integrate_trap
        module procedure integrate_trap_real, integrate_trap_cmplx
    end interface integrate_trap

    interface integrate_trap2d
        module procedure integrate_trap2d_real, integrate_trap2d_cmplx
    end interface integrate_trap2d


    !interface sqrt
    !    module procedure int_sqrt
    !end interface sqrt

    contains

    ! for n = 0 return 0
    ! for n odd return 1
    ! for n even return 2
    integer function lval(n)
        integer, intent(in) :: n

        if (n > 0) then
            lval = 2 - mod(n,2)
        else
            lval = 0
        end if

    end function lval


    real(rp) function int_sqrt(x)
        integer, intent(in) :: x

        int_sqrt = sqrt(1.0_rp * x)

    end function int_sqrt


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

    ! evaluation of polynomial defined by coefficients coefs at point x
    real(rp) function polynomial(x, coefs)
        real(rp), intent(in) :: x, coefs(:)
        real(rp) :: p, z
        integer :: n, i

        n = size(coefs)
        p = coefs(1)
        z = x
        do i = 2, n
            p = p + coefs(i) * z
            z = z * x
        end do
        polynomial = p

    end function polynomial

    ! evaluation of polynomial defined by coefficients coefs at point x using 
    !   Horner's method
    real(rp) function polynomial_horner(x, coefs)
        real(rp), intent(in) :: x, coefs(:)
        real(rp) :: p
        integer :: n, i

        n = size(coefs)
        p = coefs(n)
        do i = n-1, 1, -1
            p = p * x + coefs(i)
        end do
        polynomial_horner = p

    end function polynomial_horner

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
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! 2D integration - trapezoidal rule
    ! -------------------------------------------------------------------------
    ! calculate 2D integral \int f(x,y) dx dy using trapezoidal rule 
    !   for x in [a,b] and y in [c,d]
    !   I = hx * hy / 4 * (f(a,c) + f(b,c) + f(a,d) + f(b,d) +
    !     + 2 * (\sum_i f(xi,a) + \sum_i f(xi,d) + \sum_j f(a,yj) + \sum_j f(b,yj) + 
    !     + 4 \sum_i\sum_j f(xi,yj)), i = 2,...,Nx-1, (x1 = a, Nx = b),
    !     j = 2,...,Ny-1, (y1 = c, Ny = d)

    ! real version
    real(rp) function integrate_trap2d_real(f, hx, hy)
        real(rp), intent(in) :: f(:,:), hx, hy
        integer :: nx, ny
        real(rp) :: s

        nx = size(f, 1)
        ny = size(f, 2)
        
        s = f(1,1) + f(nx,1) + f(1,ny) + f(nx,ny)
        s = s + 2.0_rp * (sum(f(2:nx-1,1)) + sum(f(2:nx-1,ny)) + sum(f(1,2:ny-1)) &
            & + sum(f(nx,2:ny-1)))
        s = s + 4.0_rp * sum(f(2:nx-1,2:ny-1))
        integrate_trap2d_real = 0.25_rp * hx * hy * s

    end function integrate_trap2d_real

    ! complex version
    complex(rp) function integrate_trap2d_cmplx(f, hx, hy)
        complex(rp), intent(in) :: f(:,:)
        real(rp), intent(in) :: hx, hy
        integer :: nx, ny
        complex(rp) :: s

        nx = size(f, 1)
        ny = size(f, 2)
       
        s = f(1,1) + f(nx,1) + f(1,ny) + f(nx,ny)
        s = s + 2.0_rp * (sum(f(2:nx-1,1)) + sum(f(2:nx-1,ny)) + sum(f(1,2:ny-1)) &
            & + sum(f(nx,2:ny-1)))
        s = s + 4.0_rp * sum(f(2:nx-1,2:ny-1))
        integrate_trap2d_cmplx = 0.25_rp * hx * hy * s

    end function integrate_trap2d_cmplx
    ! #########################################################################

end module general

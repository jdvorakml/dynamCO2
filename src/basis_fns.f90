module basis_fns

    use envir
    implicit none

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

    ! Calculates normalized Hermite polynomials by recurrent relation,
    ! see Num.Rec.4.5.19. The resulting h_n(x) equals 
    ! 1.0 / sqrt(2**n*n!*sqrt(pi)) * the usual Hermite H_n(x)
    ! and is normalized to kroneker delta integrated with the weigth exp(-x*x)
    real(rp) function hermite(n, x)
        integer, intent(in) :: n
        real(rp), intent(in) :: x
        real(rp) :: h0, h1, hh
        integer :: j

        h0 = 0.0_rp
        h1 = 1.0_rp / pi**0.25_rp
        if (n == 0) then
            hermite = h1    
        else
            do j = 0, n-1
                hh = sqrt(2.0_rp / (j+1) )* x * h1 - sqrt(j/(j+1.0_rp)) * h0
                h0 = h1
                h1 = hh
            enddo
            hermite = hh
        endif

    end function hermite

    ! Calculates Laguerre polynomials by recurrent relation, see Num.Rec.4.5.12.
    real(rp) function laguerre(n, alpha, x)
        integer, intent(in) :: n
        real(rp), intent(in) :: alpha, x
        real(rp) :: h0, h1, hh
        integer :: j
     
        h0 = 0.0_rp
        h1 = 1.0_rp
        if (n == 0) then
            laguerre = h1    
        else
            do j = 0, n-1
                hh = ((alpha + 1.0_rp+j+j-x) * h1 - (j+alpha)*h0) / (j+1.0_rp)
                h0 = h1
                h1 = hh
            enddo
            laguerre = hh
        endif

    end function laguerre


    real(rp) function lho_basis_fn(n, x, x0)
        integer, intent(in) :: n
        real(rp), intent(in) :: x, x0
        real(rp) :: q

        q = x / x0
        lho_basis_fn = 1.0_rp / sqrt(x0) * hermite(n, q) * exp(-0.5_rp * q**2)

    end function lho_basis_fn


    real(rp) function lho2d_basis_fn_radial(n, j, r, r0)
        integer, intent(in) :: n, j
        real(rp), intent(in) :: r, r0
        real(rp) :: q, q2, norm
        integer :: absj, nr
    
        absj = abs(j)
        nr = (n - absj) / 2
        norm = sqrt(2.0_rp * factorial(nr) / factorial(nr + absj)) / r0
        q = r / r0
        q2 = q * q

        lho2d_basis_fn_radial = norm * q**absj * laguerre(nr, 1.0_rp * absj, q2) &
            & * exp(-0.5_rp * q2)

    end function lho2d_basis_fn_radial


    complex(rp) function lho2d_basis_fn_angle(j, phi)
        integer, intent(in) :: j
        real(rp), intent(in) :: phi
    
        lho2d_basis_fn_angle = exp(imag_i * j * phi) / sqrt(2.0_rp * pi)

    end function lho2d_basis_fn_angle


    complex(rp) function lho2d_basis_fn(n, j, r, phi, r0)
        integer, intent(in) :: n, j
        real(rp), intent(in) :: r, phi, r0
        integer :: absj

        absj = abs(j)
        if (mod(n, 2) == 0) then
            if (mod(absj,2) /= 0 .or. absj > n) then
                print '(A)', 'lho2d_basis_fn: ERROR bad value of j for given n!'
                lho2d_basis_fn = (0.0_rp, 0.0_rp)
                return
            end if 
        else
            if (mod(absj,2) /= 1 .or. absj > n) then
                print '(A)', 'lho2d_basis_fn: ERROR bad value of j for given n!'
                lho2d_basis_fn = (0.0_rp, 0.0_rp)
                return
            end if 
        end if

        lho2d_basis_fn = lho2d_basis_fn_radial(n, j, r, r0) * lho2d_basis_fn_angle(j, phi)

    end function lho2d_basis_fn


end module basis_fns

module lho

    ! =========================================================================
    ! Basis functions of LHO and 2D LHO in polar coordinates
    ! =========================================================================

    use envir
    use general
    implicit none

    interface fn_expansion_in_lho_basis
        module procedure fn_expansion_in_lho_basis_real, &
            & fn_expansion_in_lho_basis_cmplx
    end interface fn_expansion_in_lho_basis

    contains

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
        hh = 0.0_rp
        if (n == 0) then
            hermite = h1    
        else
            do j = 0, n-1
                hh = sqrt(2.0_rp/(j+1))*x*h1 - sqrt(1.0_rp*j/(j+1.0_rp)) * h0
                h0 = h1
                h1 = hh
            enddo
            hermite = hh
        endif

    end function hermite

    ! Calculates Laguerre polynomials by recurrent relation,
    ! see Num.Rec.4.5.12.
    real(rp) function laguerre(n, alpha, x)
        integer, intent(in) :: n
        real(rp), intent(in) :: alpha, x
        real(rp) :: h0, h1, hh
        integer :: j
     
        h0 = 0.0_rp
        h1 = 1.0_rp
        hh = 0.0_rp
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

    ! -------------------------------------------------------------------------
    ! LHO wave function
    ! -------------------------------------------------------------------------
    ! wave function of LHO in x representation
    ! psi_n(x) = 1/sqrt(2^n*n!*x0*sqrt(pi)) * Hn(x/x0) * exp(-0.5*(x/x0)^2)
    !  where Hn(x) are Hermite polynomials, n = 0,1,2,...,
    !  x0 defines natural units x0 = sqrt(hbar/mass/frequency)
    ! ortonormality \int psi_n(x) * psi_m(x) dx = delta_nm
    real(rp) function lho_basis_fn(n, x, x0)
        integer, intent(in) :: n
        real(rp), intent(in) :: x, x0
        real(rp) :: q

        q = x / x0
        lho_basis_fn = 1.0_rp / sqrt(x0) * hermite(n, q) * exp(-0.5_rp * q**2)

    end function lho_basis_fn
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! 2D LHO wave function
    ! -------------------------------------------------------------------------
    ! wave function of 2D isotropic LHO in polar coordinates r, phi
    ! psi_nj(r, phi) = R_nj(r) * T_j(phi), n = 0, 1, 2, ...,
    !  j = -n, n+2, ..., n-2, n
    !  R_nj(r) = norm * q^abs(j) L(nr, abs(j), q^2) * exp(-q^2/2),
    !   norm = sqrt(2*nr! / (nr+abs(j))!) / r0,
    !   q = r / r0, r0 = sqrt(hbar / mass / frequency),
    !   L(n, alpha, x) = L_n^alpha(x) are associated Laguerre polynomials
    !  T_j(phi) = 1/sqrt(2*pi) * exp(i*j*phi)
    ! orthonormality \int conj(psi_nj) * psi_mk r*dr*dphi = delta_nm*delta_jk
    ! radial part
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

    ! angle part
    complex(rp) function lho2d_basis_fn_angle(j, phi)
        integer, intent(in) :: j
        real(rp), intent(in) :: phi
    
        lho2d_basis_fn_angle = exp(imag_i * j * phi) / sqrt(2.0_rp * pi)

    end function lho2d_basis_fn_angle

    ! 2D wave function
    complex(rp) function lho2d_basis_fn(n, j, r, phi, r0)
        integer, intent(in) :: n, j
        real(rp), intent(in) :: r, phi, r0
        integer :: absj

        absj = abs(j)
        ! check that j satisfies j = -n, -n+2,..., n-2, n
        if (mod(n, 2) == 0) then
            if (mod(absj,2) /= 0 .or. absj > n) then
                print '(A)', 'lho2d_basis_fn: ERROR bad value of j for given n!'
                print '(A)', 'STOP...'
                stop
            end if 
        else
            if (mod(absj,2) /= 1 .or. absj > n) then
                print '(A)', 'lho2d_basis_fn: ERROR bad value of j for given n!'
                print '(A)', 'STOP...'
                stop
            end if 
        end if

        lho2d_basis_fn = lho2d_basis_fn_radial(n, j, r, r0) & 
            & * lho2d_basis_fn_angle(j, phi)

    end function lho2d_basis_fn
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Expansion into LHO basis
    ! -------------------------------------------------------------------------
    ! return value of function given by coefficients into LHO basis
    ! f(x) = \sum_i=0^n-1 coefs(i) * psi_i(x)
    ! real coefficients
    real(rp) function fn_expansion_in_lho_basis_real(coefs, x, x0)
        real(rp), intent(in) :: coefs(0:), x, x0
        integer :: i, n
        real(rp) :: f

        f = 0.0_rp
        n = size(coefs)
        do i = 0, n-1
            f = f + coefs(i) * lho_basis_fn(i, x, x0)
        end do
        fn_expansion_in_lho_basis_real = f

    end function fn_expansion_in_lho_basis_real

    ! complex coefficients
    complex(rp) function fn_expansion_in_lho_basis_cmplx(coefs, x, x0)
        complex(rp), intent(in) :: coefs(0:)
        real(rp), intent(in) :: x, x0
        integer :: i, n
        complex(rp) :: f

        f = (0.0_rp, 0.0_rp)
        n = size(coefs)
        do i = 0, n-1
            f = f + coefs(i) * lho_basis_fn(i, x, x0)
        end do
        fn_expansion_in_lho_basis_cmplx = f

    end function fn_expansion_in_lho_basis_cmplx
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Expansion into 2D LHO basis
    ! -------------------------------------------------------------------------
    ! return value of function given by coefficients into 2D LHO basis
    ! f(r,phi) = \sum_n\sum_n\sum_j coefs(n,j) * psi_nj(r,phi), 
    !  n = 0, 1,..., 
    !  if n = 0, j = 0, 
    !  if n odd, j = -1, 1, 
    !  if n even, j = -2, 0, 2
    complex(rp) function fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        complex(rp), intent(in) :: coefs(0:,-2:)
        real(rp), intent(in) :: r, phi, r0
        integer :: i, n, j, lb
        complex(rp) :: f

        f = (0.0_rp, 0.0_rp)
        n = size(coefs,1)
        f = coefs(0,0) * lho2d_basis_fn(0, 0, r, phi, r0)
        do i = 1, n - 1
            j = 2 - mod(i,2)
            do lb = -j, j, 2
                f = f + coefs(i,lb) * lho2d_basis_fn(i, lb, r, phi, r0)
            end do
        end do
        fn_expansion_in_lho2d_basis = f

    end function fn_expansion_in_lho2d_basis
    ! #########################################################################

end module lho

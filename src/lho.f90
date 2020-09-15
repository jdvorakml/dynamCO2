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

    interface fn_expansion_in_lho2d_basis
        module procedure fn_expansion_in_lho2d_basis_real, &
            & fn_expansion_in_lho2d_basis_cmplx
    end interface fn_expansion_in_lho2d_basis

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

    ! Calculates Laguerre polynomials by recurrent relation,
    ! see Num.Rec.4.5.12.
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
    ! ordering of basis function (n,j) of 2D LHO
    ! (n,j) -> (0,0), (1,-1), (1,1), (2,-2), (2,0), (2,2), ...
    ! i     ->  0,     1,      2,     3,      4,     5, ...
    subroutine show_lho2d_basis_ordering(nmax)
        integer, intent(in) :: nmax
        integer :: n, j, i

        i = 0
        do n = 0, nmax
            do j = -n, n, 2
                print '(A, I0, A, I0, A, I0, A)', 'index = ', i, &
                    & '  ->  state = |n=', n, ',l=', j, '>'
                i = i + 1
            end do
        end do

    end subroutine show_lho2d_basis_ordering

    ! get index i of ordering from indices n,j
    ! #(n,j) =  number of states for n = 0,...,N and for all j
    !  #(n,j) = (N + 1) * (N + 2) / 2
    ! index i (=0, 1, ...) can be calculated using 
    !  i = n / 2 * (n + 1) + (j + n) / 2,
    !  where the first part is number of all states with n'=0,..,n-1,
    !  the second part adds ordinal number of j state for given n
    integer function get_lho2D_basis_i_index(n, j)
        integer, intent(in) :: n, j

        get_lho2D_basis_i_index = (n * (n + 2) + j) / 2

    end function get_lho2D_basis_i_index

    ! from given index i get indices (n,j),
    ! first determine index n using the formula for #(n,j) above,
    ! then j can be determined from formula i = ..., see above
    subroutine get_lho2D_basis_nj_indices(i, n, j)
        integer, intent(in) :: i
        integer, intent(out) :: n, j
        integer :: k

        k = 0
        do while (i >= (k + 1) * (k + 2) / 2)
            k = k + 1
        end do
        n = k
        j = 2 * i - n * (n + 2)
        
    end subroutine get_lho2D_basis_nj_indices

    ! return value of function given by coefficients into 2D LHO basis
    ! f(r,phi) = \sum_n\sum_j coefs(i) * psi_nj(r,phi), 
    !  n = 0, 1,..., j = -n, -n+2,..., n-2, n,
    !  index i is given by procedures above

    ! real coefficients
    complex(rp) function fn_expansion_in_lho2d_basis_real(coefs, r, phi, r0)
        real(rp), intent(in) :: coefs(0:), r, phi, r0
        integer :: i, n, j, nmax
        complex(rp) :: f

        f = (0.0_rp, 0.0_rp)
        nmax = size(coefs)
        i = 0
        do i = 0, nmax-1
            call get_lho2D_basis_nj_indices(i, n, j)
            f = f + coefs(i) * lho2d_basis_fn(n, j, r, phi, r0)
        end do
        fn_expansion_in_lho2d_basis_real = f

    end function fn_expansion_in_lho2d_basis_real


    ! complex coefficients
    complex(rp) function fn_expansion_in_lho2d_basis_cmplx(coefs, r, phi, r0)
        complex(rp), intent(in) :: coefs(0:)
        real(rp), intent(in) :: r, phi, r0
        integer :: i, n, j, nmax
        complex(rp) :: f

        f = (0.0_rp, 0.0_rp)
        nmax = size(coefs)
        i = 0
        do i = 0, nmax-1
            call get_lho2D_basis_nj_indices(i, n, j)
            f = f + coefs(i) * lho2d_basis_fn(n, j, r, phi, r0)
        end do
        fn_expansion_in_lho2d_basis_cmplx = f

    end function fn_expansion_in_lho2d_basis_cmplx
    ! #########################################################################


end module lho

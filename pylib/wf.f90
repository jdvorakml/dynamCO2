module wf

    ! =========================================================================
    ! Function for constructing wf in x-repr
    ! =========================================================================

    implicit none

    integer, parameter :: rp = selected_real_kind(15,300) ! real precision
    complex(8), parameter :: imag_i = (0.0d0, 1.0d0) ! imaginary unit
    real(8), parameter :: pi = 3.1415926535897932d0
    real(8), parameter :: phys_h0 = 27.2113961d0

    contains

    real(8) function factorial(n)
        integer, intent(in) :: n
        real(8) :: s
        integer :: i

        s = 1.0d0
        do i = 2, n
            s = s * i
        end do
        factorial = s

    end function factorial


    ! Calculates normalized Hermite polynomials by recurrent relation,
    ! see Num.Rec.4.5.19. The resulting h_n(x) equals 
    ! 1.0 / sqrt(2**n*n!*sqrt(pi)) * the usual Hermite H_n(x)
    ! and is normalized to kroneker delta integrated with the weigth exp(-x*x)
    real(8) function hermite(n, x)
        integer, intent(in) :: n
        real(8), intent(in) :: x
        real(8) :: h0, h1, hh
        integer :: j

        h0 = 0.0d0
        h1 = 1.0d0 / pi**0.25d0
        hh = 0.0d0
        if (n == 0) then
            hermite = h1    
        else
            do j = 0, n-1
                hh = sqrt(2.0d0/(j+1))*x*h1 - sqrt(1.0d0*j/(j+1.0d0)) * h0
                h0 = h1
                h1 = hh
            enddo
            hermite = hh
        endif

    end function hermite

    ! Calculates Laguerre polynomials by recurrent relation,
    ! see Num.Rec.4.5.12.
    real(8) function laguerre(n, alpha, x)
        integer, intent(in) :: n
        real(8), intent(in) :: alpha, x
        real(8) :: h0, h1, hh
        integer :: j
     
        h0 = 0.0d0
        h1 = 1.0d0
        hh = 0.0d0
        if (n == 0) then
            laguerre = h1    
        else
            do j = 0, n-1
                hh = ((alpha + 1.0d0+j+j-x) * h1 - (j+alpha)*h0) / (j+1.0d0)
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
    real(8) function lho_basis_fn(n, x, x0)
        integer, intent(in) :: n
        real(8), intent(in) :: x, x0
        real(8) :: q

        q = x / x0
        lho_basis_fn = 1.0d0 / sqrt(x0) * hermite(n, q) * exp(-0.5d0 * q**2)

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
    real(8) function lho2d_basis_fn_radial(n, j, r, r0)
        integer, intent(in) :: n, j
        real(8), intent(in) :: r, r0
        real(8) :: q, q2, norm
        integer :: absj, nr
    
        absj = abs(j)
        nr = (n - absj) / 2
        norm = sqrt(2.0d0 * factorial(nr) / factorial(nr + absj)) / r0
        q = r / r0
        q2 = q * q

        lho2d_basis_fn_radial = norm * q**absj * laguerre(nr, 1.0d0 * absj, q2) &
            & * exp(-0.5d0 * q2)

    end function lho2d_basis_fn_radial

    ! angle part
    complex(8) function lho2d_basis_fn_angle(j, phi)
        integer, intent(in) :: j
        real(8), intent(in) :: phi
    
        lho2d_basis_fn_angle = exp(imag_i * j * phi) / sqrt(2.0d0 * pi)

    end function lho2d_basis_fn_angle

    ! 2D wave function
    complex(8) function lho2d_basis_fn(n, j, r, phi, r0)
        integer, intent(in) :: n, j
        real(8), intent(in) :: r, phi, r0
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
    real(8) function fn_expansion_in_lho_basis_real(coefs, x, x0)
        real(8), intent(in) :: coefs(0:), x, x0
        integer :: i, n
        real(8) :: f

        f = 0.0d0
        n = size(coefs)
        do i = 0, n-1
            f = f + coefs(i) * lho_basis_fn(i, x, x0)
        end do
        fn_expansion_in_lho_basis_real = f

    end function fn_expansion_in_lho_basis_real

    ! complex coefficients
    complex(8) function fn_expansion_in_lho_basis_cmplx(coefs, x, x0)
        complex(8), intent(in) :: coefs(0:)
        real(8), intent(in) :: x, x0
        integer :: i, n
        complex(8) :: f

        f = (0.0d0, 0.0d0)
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
    complex(8) function fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        complex(8), intent(in) :: coefs(0:,-2:)
        real(8), intent(in) :: r, phi, r0
        integer :: i, n, j, lb
        complex(8) :: f

        f = (0.0d0, 0.0d0)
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

    
    ! auxiliary function
    ! for n = 0 return 0
    ! for n odd return 1
    ! for n even return 2
    ! that is for given n, the following values of l are valid
    !  l = -lval(n), lval(n), 2
    ! i.e.  n = 0, l =0
    !       n even (>0), l = -2, 0, 2
    !       n odd, l = -1, 1
    integer function lval(n)
        integer, intent(in) :: n

        if (n > 0) then
            lval = 2 - mod(n,2)
        else
            lval = 0
        end if

    end function lval

    
    ! vibrational basis wave function in x represantation
    ! |v> = |ns>|nt>|nb,lb>
    ! in x repr. <x|v> = <xs|ns><xt|nt><r,phi|nb,lb> = 
    !  = psi_ns(x) * psi_nt(xt) * psi_nblb(r, phi), where psi_n are states 
    !  of LHO and psi_nl states of 2D LHO
    complex(8) function vib_basis_fn_x_repr(ns, nt, nb, lb, xs, xt, r, phi, &
            & s0, t0, r0)
        integer, intent(in) :: ns, nt, nb, lb
        real(8), intent(in) :: xs, xt, r, phi
        real(8), optional, intent(in) :: s0, t0, r0
        real(8) :: s00, t00, r00
        complex(8) :: f

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0d0
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0d0
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0d0
        end if

        f = (1.0d0, 0.0d0)
        f = f * lho_basis_fn(ns, xs, s00)
        f = f * lho_basis_fn(nt, xt, t00)
        f = f * lho2d_basis_fn(nb, lb, r, phi, r00)

        vib_basis_fn_x_repr = f

    end function vib_basis_fn_x_repr


    ! return wave function given by expansion coefficients into
    !  vibrational basis functions
    ! Psi(xs,xt,r,phi) = \sum_ns\sum_nt\sum_nb\sum_lb coef(ns,nt,nb,lb) * 
    !  * psi_ns(xs) * psi_nt(xt) * psi_nblb(r,phi)
    complex(8) function vib_fn_expansion_x_repr(coefs, xs, xt, r, phi, &
            & s0, t0, r0)
        complex(8), intent(in) :: coefs(0:,0:,0:,-2:)
        real(8), intent(in) :: xs, xt, r, phi
        real(8), optional, intent(in) :: s0, t0, r0
        complex(8) :: f, c
        real(8) :: s00, t00, r00
        integer :: ns, nb, nt, is, it, ib, lb, j

        ns = size(coefs, 1)
        nt = size(coefs, 2)
        nb = size(coefs, 3)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0d0
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0d0
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0d0
        end if
       
        f = (0.0d0, 0.0d0)
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        !print *, is, it, ib, lb!, coefs(is, it, ib, lb)
                        c = coefs(is, it, ib, lb)
                        f = f + c * vib_basis_fn_x_repr(is, it, ib, lb, xs, &
                            & xt, r, phi, s00, t00, r00)
                    end do
                end do
            end do
        end do

        vib_fn_expansion_x_repr = f

    end function vib_fn_expansion_x_repr

    ! load wave function coefficients from file 
    subroutine load_wf_from_file(filename, ele_in, psi)
        character(*), intent(in) :: filename
        real(8), intent(out) :: ele_in
        complex(8), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(8) :: hlp1, hlp2
        integer :: ns, nt, nb, lb_max, nd, id, is, it, ib, lb, d, j
        character(500) :: c

        open(newunit=id, file=filename)
        read(id, *) c
        read(id, *) c
        read(id, *) c
        read(id, *) ele_in
        read(id, *) c
        read(id, *) ns, nt, nb, lb_max, nd
        do j = 1, 11
            read(id, *) c
        end do

        print '(A, G0.6, A)', 'load_wf_from_file: Loading wave function from &
                &file "', filename, '"'
        print '(A, G0.6, A)', '                    with ele_in = ', &
            ele_in * phys_h0, ' eV'
        
        psi = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            read(id, *) hlp1, hlp2
                            psi(is, it, ib, lb, d) = cmplx(hlp1, hlp2, kind=rp)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine load_wf_from_file


end module wf

module lho_operators

    ! =========================================================================
    ! Coordinate operators - LHO and 2D LHO
    ! =========================================================================

    use envir
    use general
    use lho
    implicit none

    interface operator_q
        module procedure operator_q_real, operator_q_cmplx
    end interface operator_q

    interface operator_Qp
        module procedure operator_Qp_real, operator_Qp_cmplx
    end interface operator_Qp

    interface operator_Qm
        module procedure operator_Qm_real, operator_Qm_cmplx
    end interface operator_Qm

    interface operator_rho2
        module procedure operator_rho2_real, operator_rho2_cmplx
    end interface operator_rho2

    contains

    ! -------------------------------------------------------------------------
    ! LHO operators - q
    ! -------------------------------------------------------------------------
    ! operator of coordinate q acting on vector of coefficients of expansion
    !  into the LHO basis
    ! if x0 is given, then acting by operator x = x0 * q (x in bohrs)

    ! real coefficients
    subroutine operator_q_real(phi, psi, x0)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        real(rp) :: fc, pp, x00
        integer :: i, n

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 / sqrt(2.0_rp)
        n = size(phi)

        psi(0) = fc * phi(1)
        psi(n-1) = sqrt(1.0_rp *(n-1)) * fc * phi(n-2)

        do i = 1, n - 2
            pp = sqrt(1.0_rp*(i+1)) * phi(i+1) + sqrt(1.0_rp*i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine operator_q_real

    ! complex coefficients
    subroutine operator_q_cmplx(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: fc, x00
        integer :: i, n

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 / sqrt(2.0_rp)
        n = size(phi)

        psi(0) = fc * phi(1)
        psi(n-1) = sqrt(1.0_rp*(n-1)) * fc * phi(n-2)
        do i = 1, n - 2
            pp = sqrt(1.0_rp*(i+1)) * phi(i+1) + sqrt(1.0_rp*i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine operator_q_cmplx
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! 2D LHO operators - Q+, Q-, rho^2
    ! -------------------------------------------------------------------------
   
    ! auxiliary signum functions 
    ! return (-1) for j > 0
    ! return (+1) for j <= 0
    real(rp) function sgn_pg(j)
        integer, intent(in) :: j

        if (j > 0) then
            sgn_pg = 1.0_rp
        else
            sgn_pg = -1.0_rp
        end if

    end function sgn_pg

    ! return (-1) for j >= 0
    ! return (+1) for j < 0
    real(rp) function sgn_pge(j)
        integer, intent(in) :: j

        if (j >= 0) then
            sgn_pge = 1.0_rp
        else
            sgn_pge = -1.0_rp
        end if

    end function sgn_pge

    ! operator of coordinate Q+ acting on vector of coefficients of expansion
    !  into the 2D LHO basis
    ! Q+ = rho * exp(i*phi)
    ! if r0 is given, then acting by operator r+ = r0 * rho * exp(i*phi) 
    !  (r+ in bohrs)

    ! real coefficients
    subroutine operator_Qp_real(phi, psi, r0)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        real(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        psi = 0.0_rp
        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i = get_lho2D_basis_i_index(1, -1)
        if (i <= imax) psi(0) = phi(i)
        ! (nmax, -nmax)
        i = get_lho2D_basis_i_index(nmax, -nmax)
        psi(i) = 0.0_rp
        ! (nmax, j), j > -nmax
        do j = -nmax + 2, nmax, 2
            i = get_lho2D_basis_i_index(nmax, j)
            i_phi = get_lho2D_basis_i_index(nmax-1, j-1)
            psi(i) = sgn_pg(j) * sqrt(0.5_rp * (nmax + j)) * phi(i_phi)
        end do

        ! (n, -n)
        do n = 1, nmax - 1
            i = get_lho2D_basis_i_index(n, -n)
            i_phi = get_lho2D_basis_i_index(n+1, -n-1)
            psi(i) = sqrt(n+1) * phi(i_phi)
        end do

        ! (n,j)
        do n = 1, nmax - 1
            do j = -n + 2, n, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = 0.0_rp
                i_phi = get_lho2D_basis_i_index(n+1, j-1)
                pp = pp - sqrt((n - j + 2) / 2) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-1, j-1)
                pp = pp + sqrt((n + j) / 2) * phi(i_phi)
                psi(i) = sgn_pg(j) * pp
            end do
        end do

        if (present(r0)) psi = r0 * psi

    end subroutine operator_Qp_real

    ! complex coefficients
    subroutine operator_Qp_cmplx(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        psi = (0.0_rp, 0.0_rp)
        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i = get_lho2D_basis_i_index(1, -1)
        if (i <= imax) psi(0) = phi(i)
        ! (nmax, -nmax)
        i = get_lho2D_basis_i_index(nmax, -nmax)
        psi(i) = (0.0_rp, 0.0_rp)
        ! (nmax, j), j > -nmax
        do j = -nmax + 2, nmax, 2
            i = get_lho2D_basis_i_index(nmax, j)
            i_phi = get_lho2D_basis_i_index(nmax-1, j-1)
            psi(i) = sgn_pg(j) * sqrt(0.5_rp * (nmax + j)) * phi(i_phi)
        end do

        ! (n, -n)
        do n = 1, nmax - 1
            i = get_lho2D_basis_i_index(n, -n)
            i_phi = get_lho2D_basis_i_index(n+1, -n-1)
            psi(i) = sqrt(n+1) * phi(i_phi)
        end do

        ! (n,j)
        do n = 1, nmax - 1
            do j = -n + 2, n, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = (0.0_rp, 0.0_rp)
                i_phi = get_lho2D_basis_i_index(n+1, j-1)
                pp = pp - sqrt(1.0_rp * (n - j + 2) / 2) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-1, j-1)
                pp = pp + sqrt(1.0_rp * (n + j) / 2) * phi(i_phi)
                psi(i) = sgn_pg(j) * pp
            end do
        end do

        if (present(r0)) psi = r0 * psi

    end subroutine operator_Qp_cmplx

    ! operator of coordinate Q- acting on vector of coefficients of expansion
    !  into the 2D LHO basis
    ! Q- = rho * exp(-i*phi)
    ! if r0 is given, then acting by operator r- = r0 * rho * exp(-i*phi) 
    !  (r- in bohrs)

    ! real coefficients
    subroutine operator_Qm_real(phi, psi, r0)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        real(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        psi = 0.0_rp
        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i = get_lho2D_basis_i_index(1, 1)
        if (i <= imax) psi(0) = phi(i)
        ! (nmax, nmax)
        i = get_lho2D_basis_i_index(nmax, nmax)
        psi(i) = 0.0_rp
        ! (nmax, j), j < nmax
        do j = -nmax, nmax - 2, 2
            i = get_lho2D_basis_i_index(nmax, j)
            i_phi = get_lho2D_basis_i_index(nmax-1, j+1)
            psi(i) = sgn_pge(j) * (-1) * sqrt(0.5_rp * (nmax - j)) * phi(i_phi)
        end do

        ! (n, n)
        do n = 1, nmax - 1
            i = get_lho2D_basis_i_index(n, n)
            i_phi = get_lho2D_basis_i_index(n+1, n+1)
            psi(i) = sqrt(n+1) * phi(i_phi)
        end do

        ! (n,j)
        do n = 1, nmax - 1
            do j = -n, n - 2, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = 0.0_rp
                i_phi = get_lho2D_basis_i_index(n+1, j+1)
                pp = pp + sqrt((n + j + 2) / 2) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-1, j+1)
                pp = pp - sqrt((n - j) / 2) * phi(i_phi)
                psi(i) = sgn_pge(j) * pp
            end do
        end do

        if (present(r0)) psi = r0 * psi

    end subroutine operator_Qm_real

    ! complex coefficients
    subroutine operator_Qm_cmplx(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        psi = (0.0_rp, 0.0_rp)
        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i = get_lho2D_basis_i_index(1, 1)
        if (i <= imax) psi(0) = phi(i)
        ! (nmax, nmax)
        i = get_lho2D_basis_i_index(nmax, nmax)
        psi(i) = (0.0_rp, 0.0_rp)
        ! (nmax, j), j < nmax
        do j = -nmax, nmax - 2, 2
            i = get_lho2D_basis_i_index(nmax, j)
            i_phi = get_lho2D_basis_i_index(nmax-1, j+1)
            psi(i) = sgn_pge(j) * (-1) * sqrt(0.5_rp * (nmax - j)) * phi(i_phi)
        end do

        ! (n, n)
        do n = 1, nmax - 1
            i = get_lho2D_basis_i_index(n, n)
            i_phi = get_lho2D_basis_i_index(n+1, n+1)
            psi(i) = sqrt(n+1) * phi(i_phi)
        end do

        ! (n,j)
        do n = 1, nmax - 1
            do j = -n, n - 2, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = (0.0_rp, 0.0_rp)
                i_phi = get_lho2D_basis_i_index(n+1, j+1)
                pp = pp + sqrt((n + j + 2) / 2) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-1, j+1)
                pp = pp - sqrt((n - j) / 2) * phi(i_phi)
                psi(i) = sgn_pge(j) * pp
            end do
        end do

        if (present(r0)) psi = r0 * psi

    end subroutine operator_Qm_cmplx

    ! operator of coordinate rho^2 acting on vector of coefficients of expansion
    !  into the 2D LHO basis
    ! if r0 is given, then acting by operator r^2 = (r0 * rho)^2 (r in bohrs)

    ! real coefficients
    subroutine operator_rho2_real(phi, psi, r0)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        real(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i_phi = get_lho2D_basis_i_index(2, 0)
        if (i_phi <= imax) then
            psi(0) = phi(0) - phi(i_phi)
        else
            psi(0) = phi(0)
        end if
        ! (1,j), j = -1, 1
        do j = -1, 1, 2
            i = get_lho2D_basis_i_index(1, j)
            i_phi = get_lho2D_basis_i_index(3, j)
            if (i_phi <= imax) then
                psi(i) = 2.0_rp * phi(i) - 0.5_rp * sqrt(9 - j**2) * phi(i_phi)
            else
                psi(i) = 2.0_rp * phi(i)
            end if
        end do
        ! (n,j), n=nmax, nmax-1
        do n = nmax - 1, nmax
            do j = -n, n, 2
                i = get_lho2D_basis_i_index(n, j)
                i_phi = get_lho2D_basis_i_index(n-2, j)
                if (i_phi >= 0) then
                    psi(i) = 1.0_rp * (n + 1) * phi(i) &
                        & - 0.5_rp * sqrt(n**2 - j**2) * phi(i_phi)
                else
                    psi(i) = 1.0_rp * (n + 1) * phi(i)
                end if
            end do
        end do
        ! (n,j)
        do n = 2, nmax - 2
            do j = -n, n, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = 2.0_rp * (n + 1) * phi(i)
                i_phi = get_lho2D_basis_i_index(n+2, j)
                pp = pp - sqrt(1.0_rp * ((n+2)**2 - j**2)) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-2, j)
                pp = pp - sqrt(1.0_rp * (n**2 - j**2)) * phi(i_phi)
                psi(i) = 0.5_rp * pp
            end do
        end do

        if (present(r0)) psi = r0**2 * psi

    end subroutine operator_rho2_real

    ! complex coefficients
    subroutine operator_rho2_cmplx(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i_phi = get_lho2D_basis_i_index(2, 0)
        if (i_phi <= imax) then
            psi(0) = phi(0) - phi(i_phi)
        else
            psi(0) = phi(0)
        end if
        ! (1,j), j = -1, 1
        do j = -1, 1, 2
            i = get_lho2D_basis_i_index(1, j)
            i_phi = get_lho2D_basis_i_index(3, j)
            if (i_phi <= imax) then
                psi(i) = 2.0_rp * phi(i) - 0.5_rp * sqrt(9 - j**2) * phi(i_phi)
            else
                psi(i) = 2.0_rp * phi(i)
            end if
        end do
        ! (n,j), n=nmax, nmax-1
        do n = nmax - 1, nmax
            do j = -n, n, 2
                i = get_lho2D_basis_i_index(n, j)
                i_phi = get_lho2D_basis_i_index(n-2, j)
                if (i_phi >= 0) then
                    psi(i) = 1.0_rp * (n + 1) * phi(i) &
                        & - 0.5_rp * sqrt(n**2 - j**2) * phi(i_phi)
                else
                    psi(i) = 1.0_rp * (n + 1) * phi(i)
                end if
            end do
        end do
        ! (n,j)
        do n = 2, nmax - 2
            do j = -n, n, 2
                i = get_lho2D_basis_i_index(n,j)
                pp = 2.0_rp * (n + 1) * phi(i)
                i_phi = get_lho2D_basis_i_index(n+2, j)
                pp = pp - sqrt(1.0_rp * ((n+2)**2 - j**2)) * phi(i_phi)
                i_phi = get_lho2D_basis_i_index(n-2, j)
                pp = pp - sqrt(1.0_rp * (n**2 - j**2)) * phi(i_phi)
                psi(i) = 0.5_rp * pp
            end do
        end do

        if (present(r0)) psi = r0**2 * psi

    end subroutine operator_rho2_cmplx
    ! #########################################################################

end module lho_operators

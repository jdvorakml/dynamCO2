module lho_operators

    ! =========================================================================
    ! Coordinate operators - LHO and 2D LHO
    ! =========================================================================

    use envir
    use general
    use lho
    implicit none

!    interface operator_Qp
!        module procedure operator_Qp_real, operator_Qp_cmplx
!    end interface operator_Qp
!
!    interface operator_Qm
!        module procedure operator_Qm_real, operator_Qm_cmplx
!    end interface operator_Qm
!
!    interface operator_rho2
!        module procedure operator_rho2_real, operator_rho2_cmplx
!    end interface operator_rho2

    contains

    ! -------------------------------------------------------------------------
    ! LHO operators - q, q^2, q^4
    ! -------------------------------------------------------------------------
    ! operator of coordinate q acting on vector of coefficients of expansion
    !  into the LHO basis
    ! if x0 is given, then acting by operator x = x0 * q (x in bohrs)
    subroutine operator_q(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: fc, x00
        integer :: i, n

        psi = (0.0_rp, 0.0_rp)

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

    end subroutine operator_q

    ! operator of coordinate q^2 acting on vector of coefficients of expansion
    !  into the LHO basis
    ! if x0 is given, then acting by operator x^2 = (x0 * q)^2 (x in bohrs)
    subroutine operator_q2(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: x00, fc
        integer :: i, n

        psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = 0.5_rp * x00 * x00
        n = size(phi)

        pp = phi(0) + sqrt(2.0_rp) * phi(2)
        psi(0) = fc * pp
        pp = 3.0_rp * phi(1) + sqrt(6.0_rp) * phi(3)
        psi(1) = fc * pp

        pp = sqrt(1.0_rp*(n-2)*(n-3)) * phi(n-4) &
            & + (2.0_rp*(n-2)+1) * phi(n-2)
        psi(n-2) = fc * pp
        pp = sqrt(1.0_rp*(n-1)*(n-2)) * phi(n-3) &
            & + (2.0_rp*(n-1)+1) * phi(n-1)
        psi(n-1) = fc * pp

        do i = 2, n - 3
            pp = sqrt(1.0_rp*i*(i-1)) * phi(i-2) + (2.0_rp*i+1) * phi(i) &
                & + sqrt(1.0_rp*(i+1)*(i+2)) * phi(i+2)
            psi(i) = fc * pp
        end do

    end subroutine operator_q2

    ! operator of coordinate q^4 acting on vector of coefficients of expansion
    !  into the LHO basis
    ! if x0 is given, then acting by operator x^4 = (x0 * q)^4 (x in bohrs)
    subroutine operator_q4(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: x00, fc
        integer :: i, n

        psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 * x00
        fc = 0.25_rp * fc * fc
        n = size(phi)

        pp = 3.0_rp * phi(0) + 6.0_rp * sqrt(2.0_rp) * phi(2) &
            & + sqrt(24.0_rp) * phi(4)
        psi(0) = fc * pp
        pp = 15.0_rp * phi(1) + 10.0_rp * sqrt(6.0_rp) * phi(3) &
            & + sqrt(120.0_rp) * phi(5)
        psi(1) = fc * pp
        pp = 6.0_rp * sqrt(2.0_rp) * phi(0) + 39.0_rp * phi(2) &
            & + 14.0_rp * sqrt(12.0_rp) * phi(4) + sqrt(360.0_rp) * phi(6)
        psi(2) = fc * pp
        pp = 10.0_rp * sqrt(6.0_rp) * phi(1) + 75.0_rp * phi(3) &
            & + 18.0_rp * sqrt(20.0_rp) * phi(5) + sqrt(840.0_rp) * phi(7)
        psi(3) = fc * pp

        pp = sqrt(1.0_rp*(n-4)*(n-5)*(n-6)*(n-7)) * phi(n-8) &
            & + (4.0_rp*(n-4)-2) * sqrt(1.0_rp*(n-4)*(n-5)) * phi(n-6) &
            & + (6.0_rp*(n-4)*(n-4) + 6*(n-4) + 3) * phi(n-4) &
            & + (4.0_rp*(n-4)+6) * sqrt(1.0_rp*(n-3)*(n-2)) * phi(n-2)
        psi(n-4) = fc * pp
        pp = sqrt(1.0_rp*(n-3)*(n-4)*(n-5)*(n-6)) * phi(n-7) &
            & + (4.0_rp*(n-3)-2) * sqrt(1.0_rp*(n-3)*(n-4)) * phi(n-5) &
            & + (6.0_rp*(n-3)*(n-3) + 6*(n-3) + 3) * phi(n-3) &
            & + (4.0_rp*(n-3)+6) * sqrt(1.0_rp*(n-2)*(n-1)) * phi(n-1)
        psi(n-3) = fc * pp
        pp = sqrt(1.0_rp*(n-2)*(n-3)*(n-4)*(n-5)) * phi(n-6) &
            & + (4.0_rp*(n-2)-2) * sqrt(1.0_rp*(n-2)*(n-3)) * phi(n-4) &
            & + (6.0_rp*(n-2)*(n-2) + 6*(n-2) + 3) * phi(n-2)
        psi(n-2) = fc * pp
        pp = sqrt(1.0_rp*(n-1)*(n-2)*(n-3)*(n-4)) * phi(n-5) &
            & + (4.0_rp*(n-1)-2) * sqrt(1.0_rp*(n-1)*(n-2)) * phi(n-3) &
            & + (6.0_rp*(n-1)*(n-1) + 6*(n-1) + 3) * phi(n-1)
        psi(n-1) = fc * pp

        do i = 4, n - 5
            pp = sqrt(1.0_rp*i*(i-1)*(i-2)*(i-3)) * phi(i-4) &
                & + (4.0_rp*i-2) * sqrt(1.0_rp*i*(i-1)) * phi(i-2) &
                & + (6.0_rp*i*i + 6*i + 3) * phi(i) &
                & + (4.0_rp*i+6) * sqrt(1.0_rp*(i+1)*(i+2)) * phi(i+2) &
                & + sqrt(1.0_rp*(i+1)*(i+2)*(i+3)*(i+4)) * phi(i+4)
            psi(i) = fc * pp
        end do

    end subroutine operator_q4
    ! #########################################################################

!    ! -------------------------------------------------------------------------
!    ! 2D LHO operators - Q+, Q-, rho^2
!    ! -------------------------------------------------------------------------
!   
!    ! auxiliary signum functions 
!    ! return (-1) for j > 0
!    ! return (+1) for j <= 0
!    real(rp) function sgn_pg(j)
!        integer, intent(in) :: j
!
!        if (j > 0) then
!            sgn_pg = 1.0_rp
!        else
!            sgn_pg = -1.0_rp
!        end if
!
!    end function sgn_pg
!
!    ! return (-1) for j >= 0
!    ! return (+1) for j < 0
!    real(rp) function sgn_pge(j)
!        integer, intent(in) :: j
!
!        if (j >= 0) then
!            sgn_pge = 1.0_rp
!        else
!            sgn_pge = -1.0_rp
!        end if
!
!    end function sgn_pge
!
!    ! operator of coordinate Q+ acting on vector of coefficients of expansion
!    !  into the 2D LHO basis
!    ! Q+ = rho * exp(i*phi)
!    ! if r0 is given, then acting by operator r+ = r0 * rho * exp(i*phi) 
!    !  (r+ in bohrs)
!
!    ! real coefficients
!    subroutine operator_Qp_real(phi, psi, r0)
!        real(rp), intent(in) :: phi(0:)
!        real(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        real(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        psi = 0.0_rp
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i = get_lho2D_basis_i_index(1, -1)
!        if (i <= imax) psi(0) = phi(i)
!        ! (nmax, -nmax)
!        i = get_lho2D_basis_i_index(nmax, -nmax)
!        psi(i) = 0.0_rp
!        ! (nmax, j), j > -nmax
!        do j = -nmax + 2, nmax, 2
!            i = get_lho2D_basis_i_index(nmax, j)
!            i_phi = get_lho2D_basis_i_index(nmax-1, j-1)
!            psi(i) = sgn_pg(j) * sqrt(0.5_rp * (nmax + j)) * phi(i_phi)
!        end do
!
!        ! (n, -n)
!        do n = 1, nmax - 1
!            i = get_lho2D_basis_i_index(n, -n)
!            i_phi = get_lho2D_basis_i_index(n+1, -n-1)
!            psi(i) = sqrt(n+1) * phi(i_phi)
!        end do
!
!        ! (n,j)
!        do n = 1, nmax - 1
!            do j = -n + 2, n, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = 0.0_rp
!                i_phi = get_lho2D_basis_i_index(n+1, j-1)
!                pp = pp - sqrt((n - j + 2) / 2) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-1, j-1)
!                pp = pp + sqrt((n + j) / 2) * phi(i_phi)
!                psi(i) = sgn_pg(j) * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0 * psi
!
!    end subroutine operator_Qp_real
!
!    ! complex coefficients
!    subroutine operator_Qp_cmplx(phi, psi, r0)
!        complex(rp), intent(in) :: phi(0:)
!        complex(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        complex(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        psi = (0.0_rp, 0.0_rp)
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i = get_lho2D_basis_i_index(1, -1)
!        if (i <= imax) psi(0) = phi(i)
!        ! (nmax, -nmax)
!        i = get_lho2D_basis_i_index(nmax, -nmax)
!        psi(i) = (0.0_rp, 0.0_rp)
!        ! (nmax, j), j > -nmax
!        do j = -nmax + 2, nmax, 2
!            i = get_lho2D_basis_i_index(nmax, j)
!            i_phi = get_lho2D_basis_i_index(nmax-1, j-1)
!            psi(i) = sgn_pg(j) * sqrt(0.5_rp * (nmax + j)) * phi(i_phi)
!        end do
!
!        ! (n, -n)
!        do n = 1, nmax - 1
!            i = get_lho2D_basis_i_index(n, -n)
!            i_phi = get_lho2D_basis_i_index(n+1, -n-1)
!            psi(i) = sqrt(n+1) * phi(i_phi)
!        end do
!
!        ! (n,j)
!        do n = 1, nmax - 1
!            do j = -n + 2, n, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = (0.0_rp, 0.0_rp)
!                i_phi = get_lho2D_basis_i_index(n+1, j-1)
!                pp = pp - sqrt(1.0_rp * (n - j + 2) / 2) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-1, j-1)
!                pp = pp + sqrt(1.0_rp * (n + j) / 2) * phi(i_phi)
!                psi(i) = sgn_pg(j) * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0 * psi
!
!    end subroutine operator_Qp_cmplx
!
!    ! operator of coordinate Q- acting on vector of coefficients of expansion
!    !  into the 2D LHO basis
!    ! Q- = rho * exp(-i*phi)
!    ! if r0 is given, then acting by operator r- = r0 * rho * exp(-i*phi) 
!    !  (r- in bohrs)
!
!    ! real coefficients
!    subroutine operator_Qm_real(phi, psi, r0)
!        real(rp), intent(in) :: phi(0:)
!        real(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        real(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        psi = 0.0_rp
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i = get_lho2D_basis_i_index(1, 1)
!        if (i <= imax) psi(0) = phi(i)
!        ! (nmax, nmax)
!        i = get_lho2D_basis_i_index(nmax, nmax)
!        psi(i) = 0.0_rp
!        ! (nmax, j), j < nmax
!        do j = -nmax, nmax - 2, 2
!            i = get_lho2D_basis_i_index(nmax, j)
!            i_phi = get_lho2D_basis_i_index(nmax-1, j+1)
!            psi(i) = sgn_pge(j) * (-1) * sqrt(0.5_rp * (nmax - j)) * phi(i_phi)
!        end do
!
!        ! (n, n)
!        do n = 1, nmax - 1
!            i = get_lho2D_basis_i_index(n, n)
!            i_phi = get_lho2D_basis_i_index(n+1, n+1)
!            psi(i) = sqrt(n+1) * phi(i_phi)
!        end do
!
!        ! (n,j)
!        do n = 1, nmax - 1
!            do j = -n, n - 2, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = 0.0_rp
!                i_phi = get_lho2D_basis_i_index(n+1, j+1)
!                pp = pp + sqrt((n + j + 2) / 2) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-1, j+1)
!                pp = pp - sqrt((n - j) / 2) * phi(i_phi)
!                psi(i) = sgn_pge(j) * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0 * psi
!
!    end subroutine operator_Qm_real
!
!    ! complex coefficients
!    subroutine operator_Qm_cmplx(phi, psi, r0)
!        complex(rp), intent(in) :: phi(0:)
!        complex(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        complex(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        psi = (0.0_rp, 0.0_rp)
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i = get_lho2D_basis_i_index(1, 1)
!        if (i <= imax) psi(0) = phi(i)
!        ! (nmax, nmax)
!        i = get_lho2D_basis_i_index(nmax, nmax)
!        psi(i) = (0.0_rp, 0.0_rp)
!        ! (nmax, j), j < nmax
!        do j = -nmax, nmax - 2, 2
!            i = get_lho2D_basis_i_index(nmax, j)
!            i_phi = get_lho2D_basis_i_index(nmax-1, j+1)
!            psi(i) = sgn_pge(j) * (-1) * sqrt(0.5_rp * (nmax - j)) * phi(i_phi)
!        end do
!
!        ! (n, n)
!        do n = 1, nmax - 1
!            i = get_lho2D_basis_i_index(n, n)
!            i_phi = get_lho2D_basis_i_index(n+1, n+1)
!            psi(i) = sqrt(n+1) * phi(i_phi)
!        end do
!
!        ! (n,j)
!        do n = 1, nmax - 1
!            do j = -n, n - 2, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = (0.0_rp, 0.0_rp)
!                i_phi = get_lho2D_basis_i_index(n+1, j+1)
!                pp = pp + sqrt((n + j + 2) / 2) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-1, j+1)
!                pp = pp - sqrt((n - j) / 2) * phi(i_phi)
!                psi(i) = sgn_pge(j) * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0 * psi
!
!    end subroutine operator_Qm_cmplx
!
!    ! operator of coordinate rho^2 acting on vector of coefficients of expansion
!    !  into the 2D LHO basis
!    ! if r0 is given, then acting by operator r^2 = (r0 * rho)^2 (r in bohrs)
!
!    ! real coefficients
!    subroutine operator_rho2_real(phi, psi, r0)
!        real(rp), intent(in) :: phi(0:)
!        real(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        real(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i_phi = get_lho2D_basis_i_index(2, 0)
!        if (i_phi <= imax) then
!            psi(0) = phi(0) - phi(i_phi)
!        else
!            psi(0) = phi(0)
!        end if
!        ! (1,j), j = -1, 1
!        do j = -1, 1, 2
!            i = get_lho2D_basis_i_index(1, j)
!            i_phi = get_lho2D_basis_i_index(3, j)
!            if (i_phi <= imax) then
!                psi(i) = 2.0_rp * phi(i) - 0.5_rp * sqrt(9 - j**2) * phi(i_phi)
!            else
!                psi(i) = 2.0_rp * phi(i)
!            end if
!        end do
!        ! (n,j), n=nmax, nmax-1
!        do n = nmax - 1, nmax
!            do j = -n, n, 2
!                i = get_lho2D_basis_i_index(n, j)
!                i_phi = get_lho2D_basis_i_index(n-2, j)
!                if (i_phi >= 0) then
!                    psi(i) = 1.0_rp * (n + 1) * phi(i) &
!                        & - 0.5_rp * sqrt(n**2 - j**2) * phi(i_phi)
!                else
!                    psi(i) = 1.0_rp * (n + 1) * phi(i)
!                end if
!            end do
!        end do
!        ! (n,j)
!        do n = 2, nmax - 2
!            do j = -n, n, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = 2.0_rp * (n + 1) * phi(i)
!                i_phi = get_lho2D_basis_i_index(n+2, j)
!                pp = pp - sqrt(1.0_rp * ((n+2)**2 - j**2)) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-2, j)
!                pp = pp - sqrt(1.0_rp * (n**2 - j**2)) * phi(i_phi)
!                psi(i) = 0.5_rp * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0**2 * psi
!
!    end subroutine operator_rho2_real
!
!    ! complex coefficients
!    subroutine operator_rho2_cmplx(phi, psi, r0)
!        complex(rp), intent(in) :: phi(0:)
!        complex(rp), intent(out) :: psi(0:)
!        real(rp), optional, intent(in) :: r0
!        complex(rp) :: pp
!        integer :: i, imax, n, nmax, j, i_phi
!
!        imax = size(phi) - 1
!        call get_lho2D_basis_nj_indices(imax, nmax, j)
!
!        ! (0,0)
!        i_phi = get_lho2D_basis_i_index(2, 0)
!        if (i_phi <= imax) then
!            psi(0) = phi(0) - phi(i_phi)
!        else
!            psi(0) = phi(0)
!        end if
!        ! (1,j), j = -1, 1
!        do j = -1, 1, 2
!            i = get_lho2D_basis_i_index(1, j)
!            i_phi = get_lho2D_basis_i_index(3, j)
!            if (i_phi <= imax) then
!                psi(i) = 2.0_rp * phi(i) - 0.5_rp * sqrt(9 - j**2) * phi(i_phi)
!            else
!                psi(i) = 2.0_rp * phi(i)
!            end if
!        end do
!        ! (n,j), n=nmax, nmax-1
!        do n = nmax - 1, nmax
!            do j = -n, n, 2
!                i = get_lho2D_basis_i_index(n, j)
!                i_phi = get_lho2D_basis_i_index(n-2, j)
!                if (i_phi >= 0) then
!                    psi(i) = 1.0_rp * (n + 1) * phi(i) &
!                        & - 0.5_rp * sqrt(n**2 - j**2) * phi(i_phi)
!                else
!                    psi(i) = 1.0_rp * (n + 1) * phi(i)
!                end if
!            end do
!        end do
!        ! (n,j)
!        do n = 2, nmax - 2
!            do j = -n, n, 2
!                i = get_lho2D_basis_i_index(n,j)
!                pp = 2.0_rp * (n + 1) * phi(i)
!                i_phi = get_lho2D_basis_i_index(n+2, j)
!                pp = pp - sqrt(1.0_rp * ((n+2)**2 - j**2)) * phi(i_phi)
!                i_phi = get_lho2D_basis_i_index(n-2, j)
!                pp = pp - sqrt(1.0_rp * (n**2 - j**2)) * phi(i_phi)
!                psi(i) = 0.5_rp * pp
!            end do
!        end do
!
!        if (present(r0)) psi = r0**2 * psi
!
!    end subroutine operator_rho2_cmplx
!    ! #########################################################################

end module lho_operators

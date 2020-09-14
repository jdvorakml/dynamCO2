module coord_operators

    use envir
    use general
    use lho
    implicit none

    interface operator_q
        module procedure operator_q_real, operator_q_cmplx
    end interface operator_q

    contains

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
        psi(n-1) = sqrt(n-1) * fc * phi(n-2)

        do i = 1, n - 2
            pp = sqrt(i+1) * phi(i+1) + sqrt(i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine operator_q_real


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
        psi(n-1) = sqrt(n-1) * fc * phi(n-2)

        do i = 1, n - 2
            pp = sqrt(i+1) * phi(i+1) + sqrt(i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine operator_q_cmplx


    real(rp) function sgn_pg(j)
        integer, intent(in) :: j

        if (j > 0) then
            sgn_pg = 1.0_rp
        else
            sgn_pg = -1.0_rp
        end if

    end function sgn_pg


    real(rp) function sgn_pge(j)
        integer, intent(in) :: j

        if (j >= 0) then
            sgn_pge = 1.0_rp
        else
            sgn_pge = -1.0_rp
        end if

    end function sgn_pge


    subroutine operator_Qp_real(phi, psi, r0)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: r0
        real(rp) :: pp
        integer :: i, imax, n, nmax, j, i_phi

        imax = size(phi) - 1
        call get_lho2D_basis_nj_indices(imax, nmax, j)

        ! (0,0)
        i = get_lho2D_basis_i_index(1, -1)
        psi(0) = phi(i)
        i = get_lho2D_basis_i_index(nmax, -nmax)
        ! (nmax, -nmax)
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


end module coord_operators

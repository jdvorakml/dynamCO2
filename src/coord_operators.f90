module coord_operators

    use envir
    use general
    implicit none

    contains

    subroutine operator_q(phi, psi)
        real(rp), intent(in) :: phi(0:)
        real(rp), intent(out) :: psi(0:)
        real(rp) :: osqrt2, pp
        integer :: i, n

        osqrt2 = 1.0_rp / sqrt(2.0_rp)
        n = size(phi)

        psi(0) = phi(1) * osqrt2
        psi(n-1) = sqrt(n-1) * osqrt2 * phi(n-2)

        do i = 1, n - 2
            pp = sqrt(i+1) * phi(i+1) + sqrt(i) * phi(i-1)
            psi(i) =  osqrt2 * pp
        end do 

    end subroutine operator_q



end module coord_operators

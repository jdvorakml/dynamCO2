module test_coord_operators

    use envir
    use lho
    use coord_operators
    use zofu
    implicit none

    contains

    subroutine test_operator_q(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: coefs(0:10), x, x0, tol, f, qf, qcoefs(0:10)
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = 1.0_rp !-1.57_rp

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q(coefs, qcoefs)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0) * x0

        call test%assert(f, qf, tol=tol)

        tol = 1.0e-6_rp
        coefs = 0.0_rp
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-2.2_rp * i)
        end do

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q(coefs, qcoefs)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0) * x0

        call test%assert(f, qf, tol=tol)

    end subroutine test_operator_q

end module test_coord_operators

module test_lho_operators

    use envir
    use lho
    use lho_operators
    use zofu
    implicit none

    contains

    subroutine test_operator_q(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:60), f, qf, qcoefs(0:60)
        real(rp) :: x, x0, tol
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = (-1.57_rp, 7.219_rp)

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

        tol = 1.0e-6_rp
        coefs = (0.0_rp, 0.0_rp)
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-0.8_rp * i) &
                & + imag_i * 0.362_rp * (-1)**(i+1) * exp(-0.9_rp * i)
        end do

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)
        
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

    end subroutine test_operator_q


    subroutine test_operator_q2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:60), f, qqf, q2f, qcoefs(0:60), q2coefs(0:60)
        real(rp) :: x, x0, tol
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = (-1.57_rp, 7.219_rp)

        f = x * x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q2(coefs, q2coefs, x0=x0)
        q2f = fn_expansion_in_lho_basis(q2coefs, x, x0)

        call operator_q(coefs, qcoefs, x0=x0)
        call operator_q(qcoefs, q2coefs, x0=x0)
        qqf = fn_expansion_in_lho_basis(q2coefs, x, x0)

        !print *, f
        !print *, q2f
        !print *, qqf

        call test%assert(real(f), real(q2f), tol=tol)
        call test%assert(real(f), real(qqf), tol=tol)
        call test%assert(aimag(f), aimag(q2f), tol=tol)
        call test%assert(aimag(f), aimag(qqf), tol=tol)

        tol = 1.0e-6_rp
        coefs = (0.0_rp, 0.0_rp)
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-0.8_rp * i) &
                & + imag_i * 0.362_rp * (-1)**(i+1) * exp(-0.9_rp * i)
        end do

        f = x * x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q2(coefs, q2coefs, x0=x0)
        q2f = fn_expansion_in_lho_basis(q2coefs, x, x0)
       
        call operator_q(coefs, qcoefs, x0=x0)
        call operator_q(qcoefs, q2coefs, x0=x0)
        qqf = fn_expansion_in_lho_basis(q2coefs, x, x0)

        !print *, f
        !print *, q2f
        !print *, qqf

        call test%assert(real(f), real(q2f), tol=tol)
        call test%assert(real(f), real(qqf), tol=tol)
        call test%assert(aimag(f), aimag(q2f), tol=tol)
        call test%assert(aimag(f), aimag(qqf), tol=tol)

    end subroutine test_operator_q2


    subroutine test_operator_q4(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:10), f, qf, q4f, qcoefs(0:10), q4coefs(0:10)
        real(rp) :: x, x0, tol
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = (-1.57_rp, 7.219_rp)

        f = x**4 * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q4(coefs, q4coefs, x0=x0)
        q4f = fn_expansion_in_lho_basis(q4coefs, x, x0)

        call operator_q2(coefs, qcoefs, x0=x0)
        call operator_q2(qcoefs, q4coefs, x0=x0)
        qf = fn_expansion_in_lho_basis(q4coefs, x, x0)

        !print *, f
        !print *, q4f
        !print *, qf

        call test%assert(real(f), real(q4f), tol=tol)
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(q4f), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

        tol = 1.0e-6_rp
        coefs = (0.0_rp, 0.0_rp)
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-0.8_rp * i) &
                & + imag_i * 0.362_rp * (-1)**(i+1) * exp(-0.9_rp * i)
        end do
        coefs(n-1) = (0.0_rp, 0.0_rp)
        coefs(n-2) = (0.0_rp, 0.0_rp)
        coefs(n-3) = (0.0_rp, 0.0_rp)
        coefs(n-4) = (0.0_rp, 0.0_rp)

        f = x**4 * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q4(coefs, q4coefs, x0=x0)
        q4f = fn_expansion_in_lho_basis(q4coefs, x, x0)

        call operator_q2(coefs, qcoefs, x0=x0)
        call operator_q2(qcoefs, q4coefs, x0=x0)
        qf = fn_expansion_in_lho_basis(q4coefs, x, x0)

        !print *, f
        !print *, q4f
        !print *, qf

        call test%assert(real(f), real(q4f), tol=tol)
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(q4f), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

    end subroutine test_operator_q4


!    subroutine test_operator_Qp_real(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp), allocatable :: coefs(:), qcoefs(:)
!        complex(rp) :: f, g, rrp
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 1.369_rp
!        phi = 4.638_rp
!        r0 = 1.23_rp
!        rrp = r * exp(imag_i * phi)
!        imax = 6
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = 0.0_rp
!        coefs(0) = 1.23_rp
!        coefs(1) = -3.27_rp
!        coefs(2) = 5.89_rp
!        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qp_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qp_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!    end subroutine test_operator_Qp_real
!
!
!    subroutine test_operator_Qp_cmplx(test)
!        class(unit_test_type), intent(inout) :: test
!        complex(rp), allocatable :: coefs(:), qcoefs(:)
!        complex(rp) :: f, g, rrp
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 1.369_rp
!        phi = 4.638_rp
!        r0 = 1.23_rp
!        rrp = r * exp(imag_i * phi)
!        imax = 6
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = (0.0_rp, 0.0_rp)
!        coefs(0) = (1.23_rp, 0.367_rp)
!        coefs(1) = (-3.27_rp, -5.69_rp)
!        coefs(2) = (5.89_rp, -9.68_rp)
!        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qp_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i) &
!                    & + imag_i * 0.213_rp * (-1)**(i+1) * exp(-1.15_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qp_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!    end subroutine test_operator_Qp_cmplx
!
!
!    subroutine test_operator_Qm_real(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp), allocatable :: coefs(:), qcoefs(:)
!        complex(rp) :: f, g, rm
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 1.369_rp
!        phi = 4.638_rp
!        r0 = 1.39_rp
!        rm = r * exp(-imag_i * phi)
!        imax = 6
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = 0.0_rp
!        coefs(0) = 1.0_rp !1.23_rp
!        coefs(1) = -3.27_rp
!        coefs(2) = 5.89_rp
!        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qm_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-1.2_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qm_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!    end subroutine test_operator_Qm_real
!
!
!    subroutine test_operator_Qm_cmplx(test)
!        class(unit_test_type), intent(inout) :: test
!        complex(rp), allocatable :: coefs(:), qcoefs(:)
!        complex(rp) :: f, g, rm
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 1.369_rp
!        phi = 4.638_rp
!        r0 = 1.23_rp
!        rm = r * exp(-imag_i * phi)
!        imax = 6
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = (0.0_rp, 0.0_rp)
!        coefs(0) = (1.23_rp, 0.367_rp)
!        coefs(1) = (-3.27_rp, -5.69_rp)
!        coefs(2) = (5.89_rp, -9.68_rp)
!        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qm_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i) &
!                    & + imag_i * 0.213_rp * (-1)**(i+1) * exp(-1.15_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_Qm_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!    end subroutine test_operator_Qm_cmplx
!
!
!    subroutine test_operator_rho2_real(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp), allocatable :: coefs(:), qcoefs(:), qcoefs2(:)
!        complex(rp) :: f, g, r2, f2, f3
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 2.369_rp
!        phi = 1.638_rp
!        r0 = 0.89_rp
!        r2 = r**2
!        imax = 10
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = 0.0_rp
!        coefs(0) = 1.23_rp
!        coefs(1) = -3.27_rp
!        coefs(2) = 5.89_rp
!        g = r2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_rho2_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax), qcoefs2(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-1.2_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = r2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_rho2_real(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call operator_Qp(coefs, qcoefs, r0=r0)
!        call operator_Qm(qcoefs, qcoefs2, r0=r0)
!        f2 = fn_expansion_in_lho2d_basis(qcoefs2, r, phi, r0)
!
!        call operator_Qm(coefs, qcoefs, r0=r0)
!        call operator_Qp(qcoefs, qcoefs2, r0=r0)
!        f3 = fn_expansion_in_lho2d_basis(qcoefs2, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(real(g), real(f2), tol=tol)
!        call test%assert(real(g), real(f3), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        call test%assert(aimag(g), aimag(f2), tol=tol)
!        call test%assert(aimag(g), aimag(f3), tol=tol)
!        deallocate(coefs, qcoefs, qcoefs2)
!
!    end subroutine test_operator_rho2_real
! 
!
!    subroutine test_operator_rho2_cmplx(test)
!        class(unit_test_type), intent(inout) :: test
!        complex(rp), allocatable :: coefs(:), qcoefs(:), qcoefs2(:)
!        complex(rp) :: f, g, r2, f2, f3
!        real(rp) :: r, phi, r0, tol
!        integer :: imax, i, n, j
!       
!        tol = 1.0e-6_rp
!        r = 2.369_rp
!        phi = 1.638_rp
!        r0 = 0.89_rp
!        r2 = r**2
!        imax = 10
!        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
!        coefs = 0.0_rp
!        coefs(0) = (1.23_rp, 0.367_rp)
!        coefs(1) = (-3.27_rp, -5.69_rp)
!        coefs(2) = (5.89_rp, -9.68_rp)
!        g = r2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_rho2_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        deallocate(coefs, qcoefs)
!
!        imax =  get_lho2d_basis_i_index(10,10)
!        allocate(coefs(0:imax), qcoefs(0:imax), qcoefs2(0:imax))
!        coefs = 0.0_rp
!        i = 0
!        do n = 0, 10
!            do j = -n, n, 2
!                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i) &
!                    & + imag_i * 0.213_rp * (-1)**(i+1) * exp(-1.15_rp * i)
!                i = i + 1
!            end do
!        end do
!
!        g = r2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
!        call operator_rho2_cmplx(coefs, qcoefs, r0=r0)
!        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
!
!        call operator_Qp(coefs, qcoefs, r0=r0)
!        call operator_Qm(qcoefs, qcoefs2, r0=r0)
!        f2 = fn_expansion_in_lho2d_basis(qcoefs2, r, phi, r0)
!
!        call operator_Qm(coefs, qcoefs, r0=r0)
!        call operator_Qp(qcoefs, qcoefs2, r0=r0)
!        f3 = fn_expansion_in_lho2d_basis(qcoefs2, r, phi, r0)
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(real(g), real(f2), tol=tol)
!        call test%assert(real(g), real(f3), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
!        call test%assert(aimag(g), aimag(f2), tol=tol)
!        call test%assert(aimag(g), aimag(f3), tol=tol)
!        deallocate(coefs, qcoefs, qcoefs2)
!
!    end subroutine test_operator_rho2_cmplx
 
end module test_lho_operators

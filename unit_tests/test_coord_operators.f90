module test_coord_operators

    use envir
    use lho
    use coord_operators
    use zofu
    implicit none

    contains

    subroutine test_operator_q_real(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: coefs(0:10), x, x0, tol, f, qf, qcoefs(0:10)
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = -1.57_rp

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q_real(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        call test%assert(f, qf, tol=tol)

        tol = 1.0e-6_rp
        coefs = 0.0_rp
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-2.2_rp * i)
        end do

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q_real(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        call test%assert(f, qf, tol=tol)

    end subroutine test_operator_q_real


    subroutine test_operator_q_cmplx(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:10), f, qf, qcoefs(0:10)
        real(rp) :: x, x0, tol
        integer :: i, n

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(0) = (-1.57_rp, 7.219_rp)

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q_cmplx(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

        tol = 1.0e-6_rp
        coefs = (0.0_rp, 0.0_rp)
        do i = 0, n-1
            coefs(i) = 0.172_rp * (-1)**i * exp(-2.2_rp * i) &
                & + imag_i * 0.362_rp * (-1)**(i+1) * exp(-2.5_rp * i)
        end do

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q_cmplx(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)
        
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)

    end subroutine test_operator_q_cmplx


    subroutine test_operator_Qp_real(test)
        class(unit_test_type), intent(inout) :: test
        real(rp), allocatable :: coefs(:), qcoefs(:)
        complex(rp) :: f, g, qp
        real(rp) :: r, phi, r0, tol
        integer :: imax, i, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.23_rp
        qp = r * exp(imag_i * phi)
        imax = 6
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        coefs(0) = 1.23_rp
        coefs(1) = -3.27_rp
        coefs(2) = 5.89_rp
        g = qp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp_real(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

        imax = 28
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        i = 0
        do n = 0, 6
            do j = -n, n, 2
                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i)
                i = i + 1
            end do
        end do

        g = qp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp_real(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qp_real


    subroutine test_operator_Qp_cmplx(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:), qcoefs(:)
        complex(rp) :: f, g, qp
        real(rp) :: r, phi, r0, tol
        integer :: imax, i, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.23_rp
        qp = r * exp(imag_i * phi)
        imax = 6
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0) = (1.23_rp, 0.367_rp)
        coefs(1) = (-3.27_rp, -5.69_rp)
        coefs(2) = (5.89_rp, -9.68_rp)
        g = qp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp_cmplx(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

        imax = 28
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        i = 0
        do n = 0, 6
            do j = -n, n, 2
                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i) &
                    & + imag_i * 0.213_rp * (-1)**(i+1) * exp(-1.15_rp * i)
                i = i + 1
            end do
        end do

        g = qp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp_cmplx(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qp_cmplx


    subroutine test_operator_Qm_real(test)
        class(unit_test_type), intent(inout) :: test
        real(rp), allocatable :: coefs(:), qcoefs(:)
        complex(rp) :: f, g, qm
        real(rp) :: r, phi, r0, tol
        integer :: imax, i, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.39_rp
        qm = r * exp(-imag_i * phi)
        imax = 6
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        coefs(0) = 1.0_rp !1.23_rp
        coefs(1) = -3.27_rp
        coefs(2) = 5.89_rp
        g = qm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm_real(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

        imax = 28
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        i = 0
        do n = 0, 6
            do j = -n, n, 2
                coefs(i) = 0.172_rp * (-1)**i * exp(-1.2_rp * i)
                i = i + 1
            end do
        end do

        g = qm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm_real(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qm_real


    subroutine test_operator_Qm_cmplx(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:), qcoefs(:)
        complex(rp) :: f, g, qm
        real(rp) :: r, phi, r0, tol
        integer :: imax, i, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.23_rp
        qm = r * exp(-imag_i * phi)
        imax = 6
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0) = (1.23_rp, 0.367_rp)
        coefs(1) = (-3.27_rp, -5.69_rp)
        coefs(2) = (5.89_rp, -9.68_rp)
        g = qm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm_cmplx(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

        imax = 28
        allocate(coefs(0:imax-1), qcoefs(0:imax-1))
        coefs = 0.0_rp
        i = 0
        do n = 0, 6
            do j = -n, n, 2
                coefs(i) = 0.172_rp * (-1)**i * exp(-0.7_rp * i) &
                    & + imag_i * 0.213_rp * (-1)**(i+1) * exp(-1.15_rp * i)
                i = i + 1
            end do
        end do

        g = qm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm_cmplx(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qm_cmplx



end module test_coord_operators

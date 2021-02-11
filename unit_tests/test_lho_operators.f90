module test_lho_operators

    use envir
    use lho
    use lho_operators
    use zofu
    implicit none

    contains

    subroutine setup()
        integer :: n

        n = 1000
        call precalc_sqrt_for_lho_ops(n)

    end subroutine setup


    subroutine test_lval(test)
        class(unit_test_type), intent(inout) :: test

        call test%assert(0, lval(0))
        call test%assert(1, lval(1))
        call test%assert(1, lval(5))
        call test%assert(1, lval(131))
        call test%assert(2, lval(2))
        call test%assert(2, lval(4))
        call test%assert(2, lval(122))

    end subroutine test_lval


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


    subroutine test_operator_Qp(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp) :: f, g, rrp
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r * exp(imag_i * phi)
        imax = 6
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0,0) = (1.0_rp, 1.0_rp)
        
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !print *, g
        !print *, f
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)
    
        imax = 20
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = 1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = -1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do

        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qp


    subroutine test_operator_Qm(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp) :: f, g, rm
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 0.68_rp
        rm = r * exp(-imag_i * phi)
        imax = 6
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0,0) = (1.0_rp, 1.0_rp)
        
        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 6
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 6
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)
    
        imax = 20
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = 1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = -1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do

        g = rm * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)

    end subroutine test_operator_Qm


    subroutine test_operator_Qm2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:), q2coefs(:,:)
        complex(rp) :: f, g, rm2, h
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.71_rp
        rm2 = (r * exp(-imag_i * phi))**2
        imax = 10
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(2,2) = (1.0_rp, 1.0_rp)
        
        g = rm2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)
    
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        allocate(q2coefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = 2
        do n = 0, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.85_rp * n)
        end do
        j = 1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do

        g = rm2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm2(coefs, q2coefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        call operator_Qm(coefs, qcoefs, r0=r0)
        call operator_Qm(qcoefs, q2coefs, r0=r0)
        h = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)


        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        print *, g
        print *, f
        print *, h

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(real(g), real(h), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(aimag(g), aimag(h), tol=tol)
        deallocate(coefs, qcoefs, q2coefs)

    end subroutine test_operator_Qm2


    subroutine test_operator_Qp2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:), q2coefs(:,:)
        complex(rp) :: f, g, rp2, h
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.71_rp
        rp2 = (r * exp(imag_i * phi))**2
        imax = 10
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(2,0) = (1.0_rp, 1.0_rp)
        
        g = rp2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        deallocate(coefs, qcoefs)
    
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        allocate(q2coefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = -2
        do n = 0, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.85_rp * n)
        end do
        j = -1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do

        g = rp2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp2(coefs, q2coefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        call operator_Qp(coefs, qcoefs, r0=r0)
        call operator_Qp(qcoefs, q2coefs, r0=r0)
        h = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)


        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(qcoefs(n,:))
        !end do

        !print *, g
        !print *, f
        !print *, h

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(real(g), real(h), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(aimag(g), aimag(h), tol=tol)
        deallocate(coefs, qcoefs, q2coefs)

    end subroutine test_operator_Qp2


    subroutine test_operator_rho2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:), q2coefs(:,:)
        complex(rp) :: f, g, h
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 0.87_rp
        imax = 20
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        allocate(q2coefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0,0) = (1.0_rp, 1.0_rp)

        g = r**2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho2(coefs, q2coefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        call operator_Qp(coefs, qcoefs, r0=r0)
        call operator_Qm(qcoefs, q2coefs, r0=r0)
        h = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        !do n = 0, 6
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 6
        !    print '(*(F14.4))', real(q2coefs(n,:))
        !end do

        !print *, g
        !print *, f
        !print *, h
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(real(g), real(h), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(aimag(g), aimag(h), tol=tol)
        deallocate(coefs, qcoefs, q2coefs)
  
        imax = 25
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = 1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = -1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do
        j = 2
        do n = 2, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.73_rp * n)
        end do
        j = -2
        do n = 2, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.73_rp * n)
        end do

        g = r**2 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(q2coefs(n,:))
        !end do

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        deallocate(coefs, qcoefs)

    end subroutine test_operator_rho2

    
    subroutine test_operator_rho4(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:), q2coefs(:,:)
        complex(rp) :: f, g, h
        real(rp) :: r, phi, r0, tol
        integer :: imax, n, j
       
        tol = 1.0e-6_rp
        r = 2.369_rp
        phi = 2.638_rp
        r0 = 1.68_rp
        imax = 20
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        allocate(q2coefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)
        coefs(0,0) = (1.0_rp, 1.0_rp)

        g = r**4 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho4(coefs, q2coefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        call operator_Qp(coefs, qcoefs, r0=r0)
        call operator_Qm(qcoefs, q2coefs, r0=r0)
        call operator_Qp(q2coefs, qcoefs, r0=r0)
        call operator_Qm(qcoefs, q2coefs, r0=r0)
        h = fn_expansion_in_lho2d_basis(q2coefs, r, phi, r0)

        !do n = 0, 6
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 6
        !    print '(*(F14.4))', real(q2coefs(n,:))
        !end do

        !print *, g
        !print *, f
        !print *, h
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(real(g), real(h), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(aimag(g), aimag(h), tol=tol)
        deallocate(coefs, qcoefs, q2coefs)
  
        imax = 40
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = 0.0_rp
        j = 1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = -1
        do n = 1, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.7_rp * n)
        end do
        j = 0
        do n = 0, imax, 2
            coefs(n,j) = (0.198_rp, 0.212_rp) * (-1)**n * exp(-0.8_rp * n)
        end do
        j = 2
        do n = 2, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.93_rp * n)
        end do
        j = -2
        do n = 2, imax, 2
            coefs(n,j) = (0.172_rp,-0.367_rp) * (-1)**n * j * exp(-0.93_rp * n)
        end do

        g = r**4 * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho4(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)

        !do n = 0, 10
        !    print '(*(F14.4))', real(coefs(n,:))
        !end do

        !print *,
        !do n = 0, 10
        !    print '(*(F14.4))', real(q2coefs(n,:))
        !end do

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        deallocate(coefs, qcoefs)

    end subroutine test_operator_rho4


    subroutine test_restricted_operator_q(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:20), f, qf, qcoefs(0:20), rcoefs(10:12), &
            & qrcoefs(10:12), qrf
        real(rp) :: x, x0, tol
        integer :: n, nmin, nmax

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(11) = (-1.57_rp, 7.219_rp)

        rcoefs = (0.0_rp, 0.0_rp)
        rcoefs(11) = (-1.57_rp, 7.219_rp)
        qrcoefs = (0.0_rp, 0.0_rp)

        f = x * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        nmin = 10
        nmax = nmin + size(rcoefs) - 1
        call restricted_operator_q(nmin, rcoefs, qrcoefs, x0)
        coefs = (0.0_rp, 0.0_rp) 
        coefs(nmin:nmax) = qrcoefs
        qrf = fn_expansion_in_lho_basis(coefs, x, x0)

      !  do i = nmin, nmax
      !      print *, i, qcoefs(i), qrcoefs(i)
      !  end do

        print *
        print *, qf
        print *, qrf
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)
        call test%assert(aimag(f), aimag(qrf), tol=tol)

    end subroutine test_restricted_operator_q


    subroutine test_restricted_operator_q2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: coefs(0:20), f, qf, qcoefs(0:20), rcoefs(9:13), &
            & qrcoefs(9:13), qrf
        real(rp) :: x, x0, tol
        integer :: n, nmin, nmax

        tol = 1.0e-10_rp
        x0 = 0.213_rp
        x = 0.402_rp
        n = size(coefs)

        coefs = 0.0_rp
        coefs(11) = (-1.57_rp, 7.219_rp)

        rcoefs = (0.0_rp, 0.0_rp)
        rcoefs(11) = (-1.57_rp, 7.219_rp)
        qrcoefs = (0.0_rp, 0.0_rp)

        f = x**2 * fn_expansion_in_lho_basis(coefs, x, x0) 
        call operator_q2(coefs, qcoefs, x0=x0)
        qf = fn_expansion_in_lho_basis(qcoefs, x, x0)

        nmin = 9
        nmax = nmin + size(rcoefs) - 1
        call restricted_operator_q2(nmin, rcoefs, qrcoefs, x0)
        coefs = (0.0_rp, 0.0_rp) 
        coefs(nmin:nmax) = qrcoefs
        qrf = fn_expansion_in_lho_basis(coefs, x, x0)

       ! do i = nmin, nmax
       !     print *, i, qcoefs(i), qrcoefs(i)
       ! end do

        print *
        print *, qf
        print *, qrf
        call test%assert(real(f), real(qf), tol=tol)
        call test%assert(aimag(f), aimag(qf), tol=tol)
        call test%assert(aimag(f), aimag(qrf), tol=tol)

    end subroutine test_restricted_operator_q2


    subroutine test_restricted_operator_Qp(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp), allocatable :: rcoefs(:,:), rqcoefs(:,:)
        complex(rp) :: f, g, rrp, ff
        real(rp) :: r, phi, r0, tol
        integer :: imax, j, nmin, dn, nmax, lb
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r * exp(imag_i * phi)
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 10
        lb = -2
        coefs(j,lb) = 1.0_rp

        dn = 1
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qp(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

      !  print *
      !  print *, g
      !  print *, f
      !  print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 9
        lb = 1
        coefs(j,lb) = 1.0_rp

        dn = 1
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qp(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

      !  print *
      !  print *, g
      !  print *, f
      !  print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

    end subroutine test_restricted_operator_Qp


    subroutine test_restricted_operator_Qm(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp), allocatable :: rcoefs(:,:), rqcoefs(:,:)
        complex(rp) :: f, g, rrp, ff
        real(rp) :: r, phi, r0, tol
        integer :: imax, j, nmin, dn, nmax, lb
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r * exp(-imag_i * phi)
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 10
        lb = 2
        coefs(j,lb) = 1.0_rp

        dn = 1
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qm(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

       ! print *
       ! print *, g
       ! print *, f
       ! print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 9
        lb = 1
        coefs(j,lb) = 1.0_rp

        dn = 1
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qm(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

       ! print *
       ! print *, g
       ! print *, f
       ! print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

    end subroutine test_restricted_operator_Qm


    subroutine test_restricted_operator_Qp2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp), allocatable :: rcoefs(:,:), rqcoefs(:,:)
        complex(rp) :: f, g, rrp, ff
        real(rp) :: r, phi, r0, tol
        integer :: imax, j, nmin, dn, nmax, lb
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r * exp(imag_i * phi)
        rrp = rrp**2
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 10
        lb = -2
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qp2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

        print *
        print *, g
        print *, f
        print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 9
        lb = -1
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qp2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qp2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

        print *
        print *, g
        print *, f
        print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

    end subroutine test_restricted_operator_Qp2


    subroutine test_restricted_operator_Qm2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp), allocatable :: rcoefs(:,:), rqcoefs(:,:)
        complex(rp) :: f, g, rrp, ff
        real(rp) :: r, phi, r0, tol
        integer :: imax, j, nmin, dn, nmax, lb
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r * exp(-imag_i * phi)
        rrp = rrp**2
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 10
        lb = 2
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qm2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

     !   print *
     !   print *, g
     !   print *, f
     !   print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 9
        lb = 1
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_Qm2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_Qm2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

      !  print *
      !  print *, g
      !  print *, f
      !  print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

    end subroutine test_restricted_operator_Qm2


    subroutine test_restricted_operator_rho2(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: coefs(:,:), qcoefs(:,:)
        complex(rp), allocatable :: rcoefs(:,:), rqcoefs(:,:)
        complex(rp) :: f, g, rrp, ff
        real(rp) :: r, phi, r0, tol
        integer :: imax, j, nmin, dn, nmax, lb
       
        tol = 1.0e-6_rp
        r = 1.369_rp
        phi = 4.638_rp
        r0 = 1.36_rp
        rrp = r**2
        imax = 30
        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 10
        lb = 2
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_rho2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

      !  print *
      !  print *, g
      !  print *, f
      !  print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

        allocate(coefs(0:imax,-2:2), qcoefs(0:imax,-2:2))
        coefs = (0.0_rp, 0.0_rp)

        j = 9
        lb = 1
        coefs(j,lb) = 1.0_rp

        dn = 4
        nmin = j - dn
        nmax = j + dn
        allocate(rcoefs(nmin:nmax,-2:2), rqcoefs(nmin:nmax,-2:2))
        rcoefs = (0.0_rp, 0.0_rp)
        rqcoefs = (0.0_rp, 0.0_rp)
        rcoefs(j,lb) = 1.0_rp
      
        g = rrp * fn_expansion_in_lho2d_basis(coefs, r, phi, r0)
        call operator_rho2(coefs, qcoefs, r0=r0)
        f = fn_expansion_in_lho2d_basis(qcoefs, r, phi, r0)
        call restricted_operator_rho2(nmin, rcoefs, rqcoefs, r0=r0)
        coefs = (0.0_rp, 0.0_rp)
        coefs(nmin:nmax,:) = rqcoefs
        ff = fn_expansion_in_lho2d_basis(coefs, r, phi, r0)

     !   print *
     !   print *, g
     !   print *, f
     !   print *, ff
        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        call test%assert(real(g), real(ff), tol=tol)
        call test%assert(aimag(g), aimag(ff), tol=tol)
        deallocate(coefs, qcoefs)
        deallocate(rcoefs, rqcoefs)

    end subroutine test_restricted_operator_rho2


end module test_lho_operators

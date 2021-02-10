module test_iter_methods

    use envir
    use basis
    use model_params
    use wf_tools
    use hamiltonian
    use preconditioning
    use iter_methods
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi2(:,:,:,:,:), vib_in(:,:,:,:)
    complex(rp), allocatable, private :: psi3(:,:,:,:,:)
    complex(rp), allocatable, private :: psi4(:,:,:,:,:)
    complex(rp), allocatable, private :: matrix_a(:,:)
    complex(rp), allocatable, private :: matrix_b(:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2, mold=psi)
        allocate(psi3, mold=psi)
        allocate(psi4, mold=psi)
        allocate(vib_in(0:ns-1,0:nt-1,0:nb-1,-2:2))
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)
        psi4 = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi2, vib_in, psi3, psi4)

        if (allocated(matrix_a)) deallocate(matrix_a)
        if (allocated(matrix_b)) deallocate(matrix_b)

    end subroutine teardown


    ! complex symmetric matrix
    subroutine get_matrix_a(n)
        integer, intent(in) :: n
        integer :: i
        real(rp) :: ra(n,n), ia(n,n)

        if (allocated(matrix_a)) deallocate(matrix_a)
        allocate(matrix_a(n, n))

        ra = 0.0_rp
        ia = 0.0_rp

        do i = 1, n
            ra(i,i) = 0.345_rp * i
        end do

        do i = 1, n - 1
            ra(i,i+1) = 0.461_rp * sqrt(1.0_rp * (i + 1))
        end do

        do i = 1, n - 1
            ra(i+1,i) = 0.461_rp * sqrt(1.0_rp * (i + 1))
        end do

        do i = 1, n
            ia(i,i) = 0.112_rp * i + 0.53_rp
        end do

        do i = 1, n - 1
            ia(i,i+1) = -0.289_rp * sqrt(1.0_rp * (i + 1))
        end do

        do i = 1, n - 1
            ia(i+1,i) = -0.289_rp * sqrt(1.0_rp * (i + 1))
        end do

        matrix_a = ra - imag_i * ia

    end subroutine get_matrix_a

    
    subroutine get_matrix_b(n)
        integer, intent(in) :: n
        integer :: i
        complex(rp) :: ra(n,n), ia(n,n)

        if (allocated(matrix_b)) deallocate(matrix_b)
        allocate(matrix_b(n, n))

        ra = (0.0_rp, 0.0_rp)
        ia = (0.0_rp, 0.0_rp)

        do i = 1, n
            ra(i,i) = 0.345_rp * i
        end do

        do i = 1, n - 1
            ra(i,i+1) = (0.461_rp, -0.291_rp) * sqrt(1.0_rp * (i + 1))
        end do

        do i = 1, n - 1
            ra(i+1,i) = (0.461_rp, 0.291_rp) * sqrt(1.0_rp * (i + 1))
        end do


        do i = 1, n
            ia(i,i) = 0.112_rp * i + 0.53_rp
        end do

        do i = 1, n - 1
            ia(i,i+1) = (-0.289_rp, -0.178_rp) * sqrt(1.0_rp * (i + 1))
        end do

        do i = 1, n - 1
            ia(i+1,i) = (-0.289_rp, 0.178_rp) * sqrt(1.0_rp * (i + 1))
        end do

        matrix_b = ra - imag_i * ia

    end subroutine get_matrix_b


    subroutine cocg_solve_simple_matrix(matrix, psi_b, psi, tol, niter_max)
        complex(rp), intent(in) :: matrix(:,:)
        complex(rp), intent(in) :: psi_b(:)
        complex(rp), intent(inout) :: psi(:)
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        real(rp) :: tolerance, b_norm, r_norm, error
        integer :: nmax_iter, niter
        complex(rp), allocatable :: r(:), p(:), q(:)
        complex(rp) :: alpha, beta, kappa, lambda

        allocate(r, mold=psi)
        allocate(p, mold=psi)
        allocate(q, mold=psi)

        if (present(tol)) then
            tolerance = tol
        else
            tolerance = 1.0e-6_rp
        end if

        if (present(niter_max)) then
            nmax_iter = niter_max
        else
            nmax_iter = 1000 * 10
        end if

        b_norm = real(sqrt(sum(conjg(psi_b) * psi_b)))
        niter = 0

        r = psi_b - matmul(matrix, psi)
        r_norm = real(sqrt(sum(conjg(r) * r)))
        p = r
        kappa = sum(r * r)

        error = r_norm / b_norm
        do while (error > tolerance)
            if (niter > nmax_iter) then
                print '(A)', 'cocg_solve_simple_matrix: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            print '(A,I0,A,G0.8)', 'cocg_solve_simple_matrix: niter = ', niter, &
                    & ', error estimate = ', error

            q = matmul(matrix, p)
            lambda = sum(q * p)
            alpha = kappa / lambda
            psi = psi + alpha * p
            r = r - alpha * q
            r_norm = real(sqrt(sum(conjg(r) * r)))
            beta = kappa
            kappa = sum(r * r)
            beta = kappa / beta
            p = r + beta * p

            error = r_norm / b_norm
            niter = niter + 1
        end do

        deallocate(r, p, q)

    end subroutine cocg_solve_simple_matrix


    subroutine bicg_solve_simple_matrix(matrix, psi_b, psi, tol, niter_max)
        complex(rp), intent(in) :: matrix(:,:)
        complex(rp), intent(in) :: psi_b(:)
        complex(rp), intent(inout) :: psi(:)
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        real(rp) :: tolerance, b_norm, r_norm, error, y_error, c_norm, s_norm
        integer :: nmax_iter, niter
        complex(rp), allocatable :: y(:), c(:), r(:), s(:), p(:), q(:), Ap(:), Aq(:)
        complex(rp) :: alpha, beta, kappa, lambda

        allocate(y, mold=psi)
        allocate(c, mold=psi)
        allocate(r, mold=psi)
        allocate(s, mold=psi)
        allocate(p, mold=psi)
        allocate(q, mold=psi)
        allocate(Ap, mold=psi)
        allocate(Aq, mold=psi)

        y = (0.0_rp, 0.0_rp)
        c = (0.0_rp, 0.0_rp)
        r = (0.0_rp, 0.0_rp)
        s = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        Aq = (0.0_rp, 0.0_rp)

        if (present(tol)) then
            tolerance = tol
        else
            tolerance = 1.0e-6_rp
        end if

        if (present(niter_max)) then
            nmax_iter = niter_max
        else
            nmax_iter = 1000 * 10
        end if

        b_norm = real(sqrt(sum(conjg(psi_b) * psi_b)))
        niter = 0
            
        c = psi_b
        c_norm = real(sqrt(sum(conjg(c) * c)))

        r = psi_b - matmul(matrix, psi)
        r_norm = real(sqrt(sum(conjg(r) * r)))
        s = c - matmul(transpose(conjg(matrix)), y)
        s_norm = real(sqrt(sum(conjg(s) * s)))

        p = r
        q = s
        kappa = sum(conjg(s) * r)

        error = r_norm / b_norm
        y_error = s_norm / c_norm
        do while (error > tolerance)
            if (niter > nmax_iter) then
                print '(A)', 'bicg_solve_simple_matrix: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            print '(A,I0,A,G0.8,A,G0.8)', 'bicg_solve_simple_matrix: niter = ', niter, &
                    & ', error = ', error, ' y error = ', y_error

            Ap = matmul(matrix, p)
            Aq = matmul(transpose(conjg(matrix)), q)

            lambda = sum(conjg(q) * Ap)
            alpha = kappa / lambda
            psi = psi + alpha * p
            r = r - alpha * Ap
            r_norm = real(sqrt(sum(conjg(r) * r)))
            y = y + conjg(alpha) * q
            s = s - conjg(alpha) * Aq
            s_norm = real(sqrt(sum(conjg(s) * s)))
            beta = kappa
            kappa = sum(conjg(s) * r)
            beta = kappa / beta
            p = r + beta * p
            q = s + conjg(beta) * q

            error = r_norm / b_norm
            y_error = s_norm / c_norm
            niter = niter + 1
        end do

        deallocate(y, c, r, s, p, q, Ap, Aq)

    end subroutine bicg_solve_simple_matrix


!    subroutine test_iter_method_simple_matrix(test)
!        class(unit_test_type), intent(inout) :: test
!        complex(rp), allocatable :: x(:), b(:), c(:), x_true(:), r(:)
!        real(rp) :: tol, hlp
!        integer :: n
!        !integer :: i
!
!        tol = 1e-8_rp
!        n = 100
!        call get_matrix_a(n)
!
!        allocate(x_true(n), x(n), b(n), c(n), r(n))
!
!        x_true = (1.0_rp, 1.0_rp)
!        b = matmul(matrix_a, x_true)
!        x = (0.0_rp, 0.0_rp)
!
!        !do i = 1, n
!        !    print '(*(F7.3))', real(matrix_a(i,:))
!        !end do
!        !print *
!        !do i = 1, n
!        !    print '(*(F7.3))', aimag(matrix_a(i,:))
!        !end do
!
!        !print *
!        !print *, sum(matrix_a - transpose(matrix_a))
!
!        call cocg_solve_simple_matrix(matrix_a, b, x, niter_max=n, tol=1e-8_rp)
!
!        !print '(*(F7.3))', matmul(matrix_a, x)
!        !print '(*(F7.3))', b
!
!        print *, 'test matrix A - cocg'
!        hlp =  real(sum(conjg(x - x_true) * (x - x_true)) / n)
!        print *, hlp
!        call test%assert(hlp, 0.0_rp, tol=tol)
!
!        !do i = 1, n
!        !    print *, i, x(i)
!        !end do
!
!        x = (0.0_rp, 0.0_rp)
!        call bicg_solve_simple_matrix(matrix_a, b, x, niter_max=n, tol=1e-8_rp)
!
!        print *, 'test matrix A - bicg'
!        hlp =  real(sum(conjg(x - x_true) * (x - x_true)) / n)
!        print *, hlp
!        call test%assert(hlp, 0.0_rp, tol=tol)
!
!        !do i = 1, n
!        !    print *, i, x(i)
!        !end do
!
!
!
!        call get_matrix_b(n)
!        !mat = transpose(conjg(matrix_b))
!        !print *
!        !print *, sum(matrix_b - transpose(conjg(matrix_b)))
!        
!        !do i = 1, n
!        !    print *, i, matrix_b(i,i), conjg(matrix_b(i,i))
!        !end do
!
!        !do i = 1, n
!        !    print '(*(F7.3))', real(matrix_b(i,:))
!        !end do
!        !print *
!        !do i = 1, n
!        !    print '(*(F7.3))', real(mat(i,:))
!        !end do
!        !print *
!        !print *
!        !print *
!        !do i = 1, n
!        !    print '(*(F7.3))', aimag(matrix_b(i,:))
!        !end do
!        !print *
!        !do i = 1, n
!        !    print '(*(F7.3))', aimag(mat(i,:))
!        !end do
!
!        print *
!        print *
!        
!        x_true = (1.0_rp, 1.0_rp)
!        b = matmul(matrix_b, x_true)
!        x = (0.0_rp, 0.0_rp)
!
!        !call cocg_solve_simple_matrix(matrix_b, b, x, tol=1e-6_rp)
!
!        !print *, 'test matrix B - cocg'
!        !hlp =  real(sum(conjg(x - x_true) * (x - x_true)) / n)
!        !print *, hlp
!        !call test%assert(hlp, 0.0_rp, tol=tol)
!
!        r = b - matmul(matrix_b, x)
!        !print *, real(sqrt(sum(conjg(r) * r))) / real(sqrt(sum(conjg(b) * b)))
!        !do i = 1, n
!        !    print *, i, x(i)
!        !end do
!
!        x = (0.0_rp, 0.0_rp)
!        call bicg_solve_simple_matrix(matrix_b, b, x, tol=1e-6_rp)
!
!        print *, 'test matrix B - bicg'
!        hlp =  real(sum(conjg(x - x_true) * (x - x_true)) / n)
!        print *, hlp
!        call test%assert(hlp, 0.0_rp, tol=tol)
!
!        r = b - matmul(matrix_b, x)
!        !print *, real(sqrt(sum(conjg(r) * r))) / real(sqrt(sum(conjg(b) * b)))
!        !do i = 1, n
!        !    print *, i, x(i)
!        !end do
!
!    end subroutine test_iter_method_simple_matrix

   
!    subroutine test_cocg_solve(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 4.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        !call vde_in_all_states(ele_in, vib_in, psi_in, vde_params)
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!       ! call vde_in(ele_in, 'Sigma', 'pz', vib_in, psi2, vde_params)
!       ! psi_in = psi_in + psi2
!       ! call vde_in(ele_in, 'Pi-', 'pz', vib_in, psi2, vde_params)
!       ! psi_in = psi_in + psi2
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve


!    subroutine test_bicg_solve(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in
!
!        !ele_in = 0.036_rp
!        ele_in = 4.0_rp / phys_h0
!        !ele_in = 0.001_rp
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        call vde_in(ele_in, 'Pi+', 's', vib_in, psi_in, vde_params)
!
!        psi = (0.0_rp, 0.0_rp)
!        call bicg_solve(psi_in, psi, tot_energy, niter_max=3, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        print *, psi_norm(psi2 - psi_in)
!
!        call clean_ham_calc()
!
!    end subroutine test_bicg_solve


!    subroutine test_bicg_solve2(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in
!        character(10) :: d_states(3), e_states(4), d_char, e_char
!        integer :: i, j
!
!
!        !ele_in = 0.036_rp
!        ele_in = 1.0_rp / phys_h0
!        !ele_in = 4.0_rp / phys_h0
!        !ele_in = 0.001_rp
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        d_states(1) = 'Pi+'
!        d_states(2) = 'Sigma'
!        d_states(3) = 'Pi-'
!        e_states = ['p+', 's ', 'p-', 'pz']
!        do i = 1, 3
!            d_char = trim(d_states(i))
!            do j = 1, 4
!                e_char = trim(e_states(j))
!
!                print '(A)', repeat('=', 79)
!                print '(A,A,A,A)', 'In state: d_state = ', trim(d_char), &
!                    & ', e_state = ', trim(e_char)
!                print '(A)', 'Initial electon energy = 1 eV'
!                print '(A)', repeat('=', 79)
!               
!                call vde_in(ele_in, d_char, e_char, vib_in, psi_in, &
!                    & vde_params)
!
!                psi = (0.0_rp, 0.0_rp)
!                call bicg_solve(psi_in, psi, tot_energy, info=.true.)
!
!                call full_op(psi, psi2, tot_energy)
!                print '(A,E20.12)', 'rhs final error = ', &
!                    & psi_norm(psi2 - psi_in)
!
!                print '(A)', repeat('#', 79)
!            end do
!        end do
!
!        call clean_ham_calc()
!
!    end subroutine test_bicg_solve2


!    subroutine test_bicg_cocg_comparison(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in
!
!        !ele_in = 0.036_rp
!        ele_in = 0.1_rp / phys_h0
!        !ele_in = 0.001_rp
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        call vde_in(ele_in, 'Sigma', 'p+', vib_in, psi_in, vde_params)
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, niter_max=3, info=.true.)
!
!        psi2 = (0.0_rp, 0.0_rp)
!        call bicg_solve(psi_in, psi2, tot_energy, niter_max=3, info=.true.)
!
!        print *, 'diff cocg vs bicg = ', psi_norm(psi2 - psi)
!
!        call clean_ham_calc()
!
!    end subroutine test_bicg_cocg_comparison

!    subroutine test_cocg_solve2(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 0.01_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        ! solve Ax=b with b ... all d_states for p+
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        ! solve Ax=b with b for Pi+ p+
!        call vde_in(ele_in, 'Pi+', 'p+', vib_in, psi_in, vde_params)
!        psi2 = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi2, tot_energy, info=.true.)
!
!        ! solve Ax=b with b for Sigma p+
!        call vde_in(ele_in, 'Sigma', 'p+', vib_in, psi_in, vde_params)
!        psi3 = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi3, tot_energy, info=.true.)
!
!        ! solve Ax=b with b for Pi- p+
!        call vde_in(ele_in, 'Pi-', 'p+', vib_in, psi_in, vde_params)
!        psi4 = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi4, tot_energy, info=.true.)
!
!        ! psi = psi2 + psi3 + psi4
!        norm = psi_norm(psi - psi2 - psi3 - psi4)
!        print *, '||b - Ax|| = ', norm
!
!        call extract_sym_part_of_wf('p+', psi, psi2)
!        print *, psi_norm(psi - psi2)
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve2


!    subroutine test_cocg_solve3(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!        character(10) :: d_states(3), e_states(4), d_char, e_char
!        integer :: i, j
!
!        tol = 1.0e-6_rp
!
!        ele_in = 1.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector contains all contributions'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        call vde_in_all_states(ele_in, vib_in, psi_in, vde_params)
!        
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi4, tot_energy)
!        print '(A,E20.12)', 'rhs final error = ', &
!            & psi_norm(psi4 - psi_in)
!
!        print '(A)', repeat('#', 79)
!
!        psi2 = (0.0_rp, 0.0_rp)
!        d_states(1) = 'Pi+'
!        d_states(2) = 'Sigma'
!        d_states(3) = 'Pi-'
!        e_states = ['p+', 's ', 'p-', 'pz']
!        do i = 1, 3
!            d_char = trim(d_states(i))
!            do j = 1, 4
!                e_char = trim(e_states(j))
!
!                print '(A)', repeat('=', 79)
!                print '(A,A,A,A)', 'In state: d_state = ', trim(d_char), &
!                    & ', e_state = ', trim(e_char)
!                print '(A,G0.6,A)', 'Initial electron energy = ', &
!                    ele_in * phys_h0, ' eV'
!                print '(A)', repeat('=', 79)
!               
!                call vde_in(ele_in, d_char, e_char, vib_in, psi_in, &
!                    & vde_params)
!
!                psi3 = (0.0_rp, 0.0_rp)
!                call cocg_solve(psi_in, psi3, tot_energy, info=.true.)
!                psi2 = psi2 + psi3
!
!                call full_op(psi3, psi4, tot_energy)
!                print '(A,E20.12)', 'rhs final error = ', &
!                    & psi_norm(psi4 - psi_in)
!
!                print '(A)', repeat('#', 79)
!            end do
!        end do
!
!        print '(A,G0.8)', 'ele_in = ', ele_in
!        print '(A,G0.8)', 'tot_energy = ', tot_energy
!        print '(A)', 'psi - all b vectors at once'
!        print '(A)', 'psi2 - b vectors separately'
!        norm = psi_norm(psi - psi2)
!        print '(A,E24.16)', 'norm(psi - psi2) = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        call clean_ham_calc()
!
!    end subroutine test_cocg_solve3

!    subroutine test_freeze_asym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 1.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb, 'freeze_asym')
!        call init_vde_params_freeze_asym(vde_params)
!
!        !call vde_in_all_states(ele_in, vib_in, psi_in, vde_params)
!        !call vde_in(ele_in, 'Pi+', 'pz', vib_in, psi_in, vde_params)
!
!        psi_in = (0.0_rp, 0.0_rp)
!      !  call vde_in(ele_in, 'Pi+', 'p+', vib_in, psi2, vde_params)
!      !  psi_in = psi_in + psi2
!      !  call vde_in(ele_in, 'Sigma', 'p+', vib_in, psi2, vde_params)
!      !  psi_in = psi_in + psi2
!      !  call vde_in(ele_in, 'Pi-', 'p+', vib_in, psi2, vde_params)
!      !  psi_in = psi_in + psi2
!
!        call vde_in(ele_in, 'Pi+', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!
!        call vde_in(ele_in, 'Pi+', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!
!        print *, sum(psi_in)
!        print *
!        print *, sum(psi_in(:,0,:,:,:))
!        print *, sum(psi_in(:,1:,:,:,:))
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        print *, sum(psi(:,1:,:,:,:))
!
!        print *
!        print *, sum(psi(:,:,:,:,1))
!        print *, sum(psi(:,:,:,:,2))
!        print *, sum(psi(:,:,:,:,3))
!
!        print *, psi(0,0,0,0,1)
!        print *, psi(25,0,0,0,1)
!        print *, psi(25,0,0,0,2)
!        print *, psi(25,0,0,0,3)
!
!    end subroutine test_freeze_asym

!    subroutine test_freeze_asym2(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!        character(10) :: d_states(3), e_states(4), d_char, e_char
!        integer :: i, j
!
!        tol = 1.0e-6_rp
!
!        ele_in = 1.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb, 'freeze_asym')
!        call init_vde_params_freeze_asym(vde_params)
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector contains all contributions'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        call vde_in_all_states(ele_in, vib_in, psi_in, vde_params)
!        
!        psi = (0.0_rp, 0.0_rp)
!        !call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        !call full_op(psi, psi4, tot_energy)
!        !print '(A,E20.12)', 'rhs final error = ', &
!        !    & psi_norm(psi4 - psi_in)
!
!        print '(A)', repeat('#', 79)
!
!        psi2 = (0.0_rp, 0.0_rp)
!        d_states(1) = 'Pi+'
!        d_states(2) = 'Sigma'
!        d_states(3) = 'Pi-'
!        e_states = ['p+', 's ', 'p-', 'pz']
!        do i = 1, 3
!            d_char = trim(d_states(i))
!            do j = 1, 3
!                e_char = trim(e_states(j))
!
!                print '(A)', repeat('=', 79)
!                print '(A,A,A,A)', 'In state: d_state = ', trim(d_char), &
!                    & ', e_state = ', trim(e_char)
!                print '(A,G0.6,A)', 'Initial electron energy = ', &
!                    ele_in * phys_h0, ' eV'
!                print '(A)', repeat('=', 79)
!               
!                call vde_in(ele_in, d_char, e_char, vib_in, psi_in, &
!                    & vde_params)
!
!                psi3 = (0.0_rp, 0.0_rp)
!                call cocg_solve(psi_in, psi3, tot_energy, info=.true.)
!                psi2 = psi2 + psi3
!
!                call full_op(psi3, psi4, tot_energy)
!                print '(A,E20.12)', 'rhs final error = ', &
!                    & psi_norm(psi4 - psi_in)
!
!                print '(A)', repeat('#', 79)
!            end do
!        end do
!
!        print '(A,G0.8)', 'ele_in = ', ele_in
!        print '(A,G0.8)', 'tot_energy = ', tot_energy
!        print '(A)', 'psi - all b vectors at once'
!        print '(A)', 'psi2 - b vectors separately'
!        norm = psi_norm(psi - psi2)
!        print '(A,E24.16)', 'norm(psi - psi2) = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        call clean_ham_calc()
!
!    end subroutine test_freeze_asym2


!    subroutine test_cocg_solve4(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: vde_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 1.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb)
!        call init_vde_params(vde_params)
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector - p+ symmetry'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 'p+', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print '(A)', 'symmetry: p+'
!        print '(A,E20.12)', '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!        print '(A)', repeat('#', 79)
!
!
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector - s symmetry'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 's', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print '(A)', 'symmetry: s'
!        print '(A,E20.12)', '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!        print '(A)', repeat('#', 79)
!
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector - p- symmetry'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 'p-', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print '(A)', 'symmetry: p-'
!        print '(A,E20.12)', '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!        print '(A)', repeat('#', 79)
!
!
!        print '(A)', repeat('=', 79)
!        print '(A)', 'Initial vector - pz symmetry'
!        print '(A,G0.6,A)', 'Initial electron energy = ', &
!                ele_in * phys_h0, ' eV'
!        print '(A)', repeat('=', 79)
!
!        psi_in = (0.0_rp, 0.0_rp)
!        call vde_in(ele_in, 'Pi+', 'pz', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Sigma', 'pz', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        call vde_in(ele_in, 'Pi-', 'pz', vib_in, psi2, vde_params)
!        psi_in = psi_in + psi2
!        
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print '(A)', 'symmetry: pz'
!        print '(A,E20.12)', '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!        print '(A)', repeat('#', 79)
!
!        call clean_ham_calc()
!
!    end subroutine test_cocg_solve4


!    subroutine test_freeze_asym(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 4.0_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call init_ham_calc(ns, nt, nb, 'freeze_bending')
!
!        call get_initial_state(ele_in, 'p', psi_in)
!
!        print *, sum(psi_in(:,:,1:,:,:))
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(psi_in, psi, tot_energy, info=.true.)
!
!        call full_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        print *, sum(psi(:,:,1:,:,:))
!
!    end subroutine test_freeze_asym

    
!    subroutine test_cocg_solve(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model, prec
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 0.5_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call model%init(ns, nt, nb)
!        !call model%init(ns, nt, nb, 'freeze_bending')
!        call model%get_initial_state(ele_in, 'p', psi_in)
!
!        !call prec%init(ns, nt, nb, 'freeze_bending')
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(model, psi_in, psi, tot_energy, info=.true.)
!        !call cocg_solve(model, psi_in, psi, tot_energy, preconditioner=prec, &
!        !    & info=.true.)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call save_wf_to_file(psi, ele_in, 'psi0.5eV_p.dt')
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve


!    subroutine test_cocg_solve2(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model, prec
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 0.5_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call model%init(ns, nt, nb)
!        !call model%init(ns, nt, nb, 'freeze_bending')
!        call model%get_initial_state(ele_in, 'p', psi_in)
!
!        call prec%init(ns, nt, nb, 'semifreeze_bending')
!
!        psi = (0.0_rp, 0.0_rp)
!        !call cocg_solve(model, psi_in, psi, tot_energy, info=.true.)
!        call cocg_solve(model, psi_in, psi, tot_energy, preconditioner=prec, &
!            & info=.true.)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call save_wf_to_file(psi, ele_in, 'psi0.5eV_p.dt')
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve2


!    subroutine test_cocg_solve_sep_sym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-6_rp
!
!        ele_in = 0.1_rp / phys_h0
!        tot_energy = ele_in + neutral_energy(0,0,0)
!
!        call model%init(ns, nt, nb)
!
!        psi = (0.0_rp, 0.0_rp)
!        
!        call model%get_initial_state(ele_in, 'p', psi_in)
!        psi2 = (0.0_rp, 0.0_rp)
!        call cocg_solve(model, psi_in, psi2, tot_energy, info=.true.)
!        psi = psi + psi2
!
!        call model%get_initial_state(ele_in, 's', psi_in)
!        psi2 = (0.0_rp, 0.0_rp)
!        call cocg_solve(model, psi_in, psi2, tot_energy, info=.true.)
!        psi = psi + psi2
!
!        call model%get_initial_state(ele_in, 'pz', psi_in)
!        psi2 = (0.0_rp, 0.0_rp)
!        call cocg_solve(model, psi_in, psi2, tot_energy, info=.true.)
!        psi = psi + psi2
!
!        call save_wf_to_file(psi, ele_in, 'psi0.5eV_all_separately.dt')
!
!        psi3 = (0.0_rp, 0.0_rp)
!        psi_in = (0.0_rp, 0.0_rp) 
!        call model%get_initial_state(ele_in, 'p', psi2)
!        psi_in = psi_in + psi2
!        call model%get_initial_state(ele_in, 's', psi2)
!        psi_in = psi_in + psi2
!        call model%get_initial_state(ele_in, 'pz', psi2)
!        psi_in = psi_in + psi2
!        call cocg_solve_sep_sym(model, psi_in, psi3, tot_energy, info=.true.)
!
!        call model%apply_op(psi3, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call save_wf_to_file(psi3, ele_in, 'psi0.5eV_all_together.dt')
!
!        norm = psi_norm(psi3 - psi)
!        print *, 'diff = ', norm
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve_sep_sym


!    subroutine test_cocg_solve_sep_sym2(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        type(TModel) :: model_params
!        type(TIterSettings) :: settings
!        type(TBasisMask) :: basis_mask
!        real(rp) :: tot_energy, ele_in, norm, tol, time
!        integer :: stat
!
!        tol = 1.0e-4_rp
!        ele_in = 0.01_rp / phys_h0
!
!        settings%tol = 1.0e-6_rp
!        !settings%niter_max = 20
!        settings%info = .true.
!
!        call get_model_parameters('model1', 'full', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call init_basis_reduction(ns, nt, nb, basis_mask)
!        basis_mask%use_mask = .true.
!        call model%init(ns, nt, nb, model_params, basis_mask)
!
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!
!        time = tick()
!        call cocg_solve_sep_sym(model, psi_in, psi, tot_energy, stat, settings)
!        print *, 'iter time = ', tock(time) / settings%niter_max
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        !call save_wf_to_file(psi, ele_in, 'psi1.0eV_all.dt')
!
!    end subroutine test_cocg_solve_sep_sym2


!    subroutine test_bicg_solve_sep_sym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        type(TModel) :: model_params
!        type(TIterSettings) :: settings
!        real(rp) :: tot_energy, ele_in, norm, tol
!        integer :: stat
!
!        tol = 1.0e-4_rp
!        ele_in = 0.01_rp / phys_h0
!
!        settings%tol = 1.0e-4_rp
!        !settings%niter_max = 10
!        settings%info = .true.
!
!        call get_model_parameters('model1', 'full', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call model%init(ns, nt, nb, model_params)
!
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!
!        ! COCG
!        call cocg_solve_sep_sym(model, psi_in, psi, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        ! BiCG
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!        ! c 
!        call model%apply_op(psi_in, psi3, tot_energy)
!
!        !psi3 = psi_in
!        ! y = 0
!        psi4 = (0.0_rp, 0.0_rp)
!
!        call bicg_solve_sep_sym(model, psi_in, psi, psi3, psi4, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        call model%apply_op(psi4, psi2, tot_energy, herm_conjg=.true.)
!        norm = psi_norm(psi2 - psi3)
!        print *, '||c - A^T*y|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        !call save_wf_to_file(psi, ele_in, 'psi1.0eV_all.dt')
!
!    end subroutine test_bicg_solve_sep_sym


!    subroutine test_bicgstab_solve_sep_sym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        type(TModel) :: model_params
!        type(TIterSettings) :: settings
!        real(rp) :: tot_energy, ele_in, norm, tol
!        integer :: stat
!
!        tol = 1.0e-4_rp
!        ele_in = 0.1_rp / phys_h0
!
!        settings%tol = 1.0e-4_rp
!        !settings%niter_max = 10
!        settings%info = .true.
!
!        call get_model_parameters('model1', 'full', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call model%init(ns, nt, nb, model_params)
!
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!
!        ! COCG
!        call cocg_solve_sep_sym(model, psi_in, psi, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        ! BiCG
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!        ! c 
!        !call model%apply_op(psi_in, psi3, tot_energy)
!        psi3 = psi_in
!        ! y = 0
!        psi4 = (0.0_rp, 0.0_rp)
!
!        call bicg_solve_sep_sym(model, psi_in, psi, psi3, psi4, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        call model%apply_op(psi4, psi2, tot_energy, herm_conjg=.true.)
!        norm = psi_norm(psi2 - psi3)
!        print *, '||c - A^T*y|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        ! BiCGStab
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!        ! w
!        !call model%apply_op(psi_in, psi3, tot_energy)
!        psi3 = psi_in
!
!        call bicgstab_solve_sep_sym(model, psi_in, psi, psi3, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!
!        !call test%assert(0.0_rp, norm, tol=tol)
!        !call save_wf_to_file(psi, ele_in, 'psi1.0eV_all.dt')
!
!    end subroutine test_bicgstab_solve_sep_sym


!    subroutine test_bicgstab2_solve_sep_sym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        type(TModel) :: model_params
!        type(TIterSettings) :: settings
!        real(rp) :: tot_energy, ele_in, norm, tol
!        integer :: stat
!
!        tol = 1.0e-4_rp
!        ele_in = 0.1_rp / phys_h0
!
!        settings%tol = 1.0e-4_rp
!        !settings%niter_max = 10
!        settings%info = .true.
!
!        call get_model_parameters('model1', 'full', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call model%init(ns, nt, nb, model_params)
!
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!
!        ! COCG
!        call cocg_solve_sep_sym(model, psi_in, psi, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        ! BiCG
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!        ! c 
!        !call model%apply_op(psi_in, psi3, tot_energy)
!        psi3 = psi_in
!        ! y = 0
!        psi4 = (0.0_rp, 0.0_rp)
!
!        call bicg_solve_sep_sym(model, psi_in, psi, psi3, psi4, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        call model%apply_op(psi4, psi2, tot_energy, herm_conjg=.true.)
!        norm = psi_norm(psi2 - psi3)
!        print *, '||c - A^T*y|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!        ! BiCGStab with restart
!        psi = (0.0_rp, 0.0_rp)
!        call model%get_initial_state(ele_in, 'all', psi_in)
!        ! w
!        !call model%apply_op(psi_in, psi3, tot_energy)
!        psi3 = psi_in
!
!        call bicgstab_solve_sep_sym(model, psi_in, psi, psi3, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!
!        !call test%assert(0.0_rp, norm, tol=tol)
!        !call save_wf_to_file(psi, ele_in, 'psi1.0eV_all.dt')
!
!    end subroutine test_bicgstab2_solve_sep_sym


!    subroutine test_cocr_solve_sep_sym(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model
!        type(TModel) :: model_params
!        type(TIterSettings) :: settings
!        real(rp) :: tot_energy, ele_in, norm, tol
!        integer :: stat
!
!        tol = 1.0e-4_rp
!        ele_in = 2.0_rp / phys_h0
!
!        settings%tol = 1.0e-4_rp
!        !settings%niter_max = 10
!        settings%info = .true.
!
!        call get_model_parameters('model1', 'frozen_asym', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call model%init(ns, nt, nb, model_params)
!
!        call model%get_initial_state(ele_in, 'all', psi_in)
!
!     !   ! COCG
!     !   psi = (0.0_rp, 0.0_rp)
!     !   call cocg_solve_sep_sym(model, psi_in, psi, &
!     !       & tot_energy, stat, settings)
!
!     !   call model%apply_op(psi, psi2, tot_energy)
!     !   norm = psi_norm(psi2 - psi_in)
!     !   print *, '||b - Ax|| = ', norm
!     !   call test%assert(0.0_rp, norm, tol=tol)
!
!
!        ! COCR
!        psi = (0.0_rp, 0.0_rp)
!        call cocr_solve_sep_sym(model, psi_in, psi, &
!            & tot_energy, stat, settings)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        call test%assert(0.0_rp, norm, tol=tol)
!
!
!        !call save_wf_to_file(psi, ele_in, 'psi1.0eV_all.dt')
!
!    end subroutine test_cocr_solve_sep_sym

!    subroutine test_cocg_solve(test)
!        class(unit_test_type), intent(inout) :: test
!        type(THamiltonian) :: model, prec
!        type(TModel) :: model_params
!        real(rp) :: tot_energy, ele_in, norm, tol
!
!        tol = 1.0e-3_rp
!
!        ele_in = 3.0_rp / phys_h0
!        call get_model_parameters('model1', 'full', model_params)
!        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
!            & model_params%omg_bend, model_params%omg_asym)
!
!        call model%init(ns, nt, nb, model_params)
!        call model%get_initial_state(ele_in, 'p', psi_in)
!
!        !call prec%init(ns, nt, nb, 'freeze_bending')
!
!        psi = (0.0_rp, 0.0_rp)
!        call cocg_solve(model, psi_in, psi, tot_energy, info=.true.)
!        !call cocg_solve(model, psi_in, psi, tot_energy, preconditioner=prec, &
!        !    & info=.true.)
!
!        call model%apply_op(psi, psi2, tot_energy)
!        norm = psi_norm(psi2 - psi_in)
!        print *, '||b - Ax|| = ', norm
!        !call save_wf_to_file(psi, ele_in, 'psi0.5eV_p.dt')
!
!        call test%assert(0.0_rp, norm, tol=tol)
!
!    end subroutine test_cocg_solve


    subroutine test_cocg_solve_sep_sym_prec(test)
        class(unit_test_type), intent(inout) :: test
        type(THamiltonian) :: model
        type(TDirectBendInversePrec) :: prec
        type(TModel) :: model_params
        type(TIterSettings) :: settings
        real(rp) :: tot_energy, ele_in, norm, tol
        integer :: stat

        tol = 1.0e-4_rp
        ele_in = 1.0_rp / phys_h0

        settings%tol = 1.0e-3_rp
        !settings%niter_max = 10000
        settings%info = .true.

        call get_model_parameters('model1', 'full', model_params)
        tot_energy = ele_in + neutral_energy(0,0,0, model_params%omg_sym, &
            & model_params%omg_bend, model_params%omg_asym)

        call model%init(ns, nt, nb, model_params)
        call model%get_initial_state(ele_in, 'all', psi_in)

        call prec%init(ns, nt, nb, model_params)
        call prec%opt_evaluate_matrices(tot_energy)
        call prec%lu_decomp()

        ! COCG
        psi = (0.0_rp, 0.0_rp)
        call cocg_solve_sep_sym_prec(model, psi_in, psi, prec, &
            & tot_energy, stat, settings)

        call model%apply_op(psi, psi2, tot_energy)
        norm = psi_norm(psi2 - psi_in)
        print *, '||b - Ax|| = ', norm
        call test%assert(0.0_rp, norm, tol=tol)

      !  ! BiCGStab with restart
      !  psi = (0.0_rp, 0.0_rp)
      !  call model%get_initial_state(ele_in, 'all', psi_in)
      !  ! w
      !  psi3 = psi_in

      !  call bicgstab2_solve_sep_sym_prec(model, psi_in, psi, psi3, &
      !      & prec, tot_energy, stat, settings)

      !  call model%apply_op(psi, psi2, tot_energy)
      !  norm = psi_norm(psi2 - psi_in)
      !  print *, '||b - Ax|| = ', norm


    end subroutine test_cocg_solve_sep_sym_prec


end module test_iter_methods

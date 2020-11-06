module iter_methods

    ! =========================================================================
    ! Solve (E-H)|psi> = |psi_in> using iterative methods
    ! =========================================================================
    ! implemented methods (no preconditioning): COCG, BiCG 

    use envir
    use lho_operators, only: lval
    use wf_tools
    use hamiltonian
    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Iterative methods based on Krylov subspaces
    ! -------------------------------------------------------------------------
    ! solve (E-H)|psi> = |psi_b>  <=> Ax=b
    ! arguments:
    ! psi_b - right-hand side vector b
    ! psi - on input - initial guess x0, on output - the solution x
    ! tol - tolerance to stop iterations - if ||r||/||b|| < tol, then stop,
    !  optional, default tol = 1.0e-6
    ! niter_max - maximum number of iterations - optional, default 10k
    ! info - if true, print information about iterations, optional,
    !  default False

    ! Conjugate Orthogonal Conjugate Gradient (COCG) method
    subroutine cocg_solve(A, b, x, tot_energy, preconditioner, tol, niter_max, info)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        type(THamiltonian), optional, intent(inout) :: preconditioner
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        logical, optional, intent(in) :: info
        real(rp) :: tolerance, b_norm, r_norm, error, iter_time, time
        integer :: nmax_iter, niter
        logical :: print_info
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: w(:,:,:,:,:)
        complex(rp) :: alpha, beta, kappa, lambda
        character(80) :: c

        iter_time = 0.0_rp
        time = tick()

        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)
        allocate(w, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        w = (0.0_rp, 0.0_rp)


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

        if (present(info)) then
            print_info = info
        else
            print_info = .false.
        end if

        if (print_info) then
            print *
            print '(A)', repeat('=', 79)
            print '(A, G0.6, A)', 'COCG method: E = ', &
                & tot_energy * phys_h0, ' eV'
            print '(3A)', repeat(' ', 13), 'model type = ', A%get_model_type()
            print '(2A, I0)', repeat(' ', 13), 'max iter = ', &
                & nmax_iter

            if (present(preconditioner)) then
                print '(3A)', repeat(' ', 13), 'preconditioning used - ', &
                    preconditioner%get_model_type()
            else
                print '(2A)', repeat(' ', 13), 'no preconditioning'
            end if

            print '(A)', repeat('=', 79)
        end if

        niter = 0
        b_norm = psi_norm(b)

        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r

        if (present(preconditioner)) then
            w = (0.0_rp, 0.0_rp)
            call cocg_prec(preconditioner, r, w, tot_energy, info=print_info)
        else
            w = r
        end if

        p = w
        kappa = psi_sym_product(w, r)
        r_norm = psi_norm(r)
        error = r_norm / b_norm

        if (print_info) then
            print '(A,I0,A,G0.8)', 'niter = ', niter, &
                & ', error estimate = ', error
        end if

        do while (error > tolerance)
            niter = niter + 1

            if (niter > nmax_iter) then
                print '(A)', 'cocg_solve: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            if (print_info) iter_time = tick()

            call A%apply_op(p, q, tot_energy)
            lambda = psi_sym_product(q, p)
            alpha = kappa / lambda
            !print *, niter, 'kappa = ', kappa
            !print *, niter, 'lambda = ', lambda
            !print *, niter, 'alpha = ', alpha
            x = x + alpha * p
            r = r - alpha * q

            if (present(preconditioner)) then
                w = (0.0_rp, 0.0_rp)
                call cocg_prec(preconditioner, r, w, tot_energy, info=print_info)
            else
                w = r
            end if

            beta = kappa
            kappa = psi_sym_product(w, r)
            beta = kappa / beta
            !print *, niter, 'beta = ', beta
            p = w + beta * p

            r_norm = psi_norm(r)
            error = r_norm / b_norm

            if (print_info) then
                print '(A,I0,A,G0.8)', 'niter = ', niter, &
                    & ', error estimate = ', error

                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                print '(A,A,G0.5,A)', repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'
             end if

        end do

        print '(A,G0.6,A)', 'cocg_solve: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        print '(A,I0)', '            number of iterations = ', niter
        print '(A,G0.6,A)', '            total time = ', tock(time), ' s'
        if (print_info) print '(A)', repeat('#', 79)

        deallocate(r, p, q)

    end subroutine cocg_solve


    subroutine cocg_prec(A, b, x, tot_energy, tol, niter_max, info)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        logical, optional, intent(in) :: info
        real(rp) :: tolerance, b_norm, r_norm, error, iter_time, time
        integer :: nmax_iter, niter
        logical :: print_info
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp) :: alpha, beta, kappa, lambda
        character(80) :: c

        iter_time = 0.0_rp
        time = tick()

        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)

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

        if (present(info)) then
            print_info = info
        else
            print_info = .false.
        end if

        if (print_info) then
            print '(A)', repeat('-', 79)
            print '(A, G0.6, A)', 'COCG Preconditioning: E = ', &
                & tot_energy * phys_h0, ' eV'
            print '(3A)', repeat(' ', 22), 'model type = ', &
                & A%get_model_type()
            print '(2A, I0)', repeat(' ', 22), 'max iter = ', &
                & nmax_iter
            print '(A)', repeat('-', 79)
        end if

        niter = 0
        b_norm = psi_norm(b)

        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r
        p = r
        kappa = psi_sym_product(r, r)
        r_norm = psi_norm(r)
        error = r_norm / b_norm

        if (print_info) then
            print '(A,I0,A,G0.8)', '        niter = ', niter, &
                & ', error estimate norm = ', error
        end if

        do while (error > tolerance)
            niter = niter + 1

            if (niter > nmax_iter) then
                print '(A)', 'cocg_prec: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            if (print_info) iter_time = tick()

            call A%apply_op(p, q, tot_energy)
            lambda = psi_sym_product(q, p)
            alpha = kappa / lambda
            x = x + alpha * p
            r = r - alpha * q

            beta = kappa
            kappa = psi_sym_product(r, r)
            beta = kappa / beta
            p = r + beta * p

            r_norm = psi_norm(r)
            error = r_norm / b_norm

            if (print_info) then
                print '(A,I0,A,G0.8)', '        niter = ', niter, &
                    & ', error estimate = ', error

                write(c, '(I0)') niter
                c = '        niter = ' // trim(c) // ','
                print '(A,A,G0.5,A)', repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'
             end if

        end do

        print '(A,G0.6,A)', 'cocg_prec: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        print '(A,I0)', '            number of iterations = ', niter
        print '(A,G0.6,A)', '            total time = ', tock(time), ' s'
        if (print_info) print '(A)', repeat('%', 79)

        deallocate(r, p, q)

    end subroutine cocg_prec


   
!    ! Biconjugated gradient (BiCG) method
!    subroutine bicg_solve(psi_b, psi, tot_energy, tol, niter_max, info)
!        complex(rp), intent(in) :: psi_b(0:,0:,0:,-2:,:)
!        complex(rp), intent(inout) :: psi(0:,0:,0:,-2:,:)
!        real(rp), intent(in) :: tot_energy
!        real(rp), optional, intent(in) :: tol
!        integer, optional, intent(in) :: niter_max
!        logical, optional, intent(in) :: info
!        real(rp) :: tolerance, b_norm, r_norm, error, iter_time, time
!        integer :: nmax_iter, niter
!        logical :: print_info
!        complex(rp), allocatable :: y(:,:,:,:,:)
!        complex(rp), allocatable :: r(:,:,:,:,:)
!        complex(rp), allocatable :: s(:,:,:,:,:)
!        complex(rp), allocatable :: p(:,:,:,:,:)
!        complex(rp), allocatable :: q(:,:,:,:,:)
!        complex(rp), allocatable :: Ap(:,:,:,:,:)
!        complex(rp), allocatable :: Aq(:,:,:,:,:)
!        complex(rp) :: alpha, beta, kappa, lambda
!        character(80) :: c
!    
!        allocate(y, mold=psi)
!        allocate(r, mold=psi)
!        allocate(s, mold=psi)
!        allocate(p, mold=psi)
!        allocate(q, mold=psi)
!        allocate(Ap, mold=psi)
!        allocate(Aq, mold=psi)
!
!        y = (0.0_rp, 0.0_rp)
!        r = (0.0_rp, 0.0_rp)
!        s = (0.0_rp, 0.0_rp)
!        p = (0.0_rp, 0.0_rp)
!        q = (0.0_rp, 0.0_rp)
!        Ap = (0.0_rp, 0.0_rp)
!        Aq = (0.0_rp, 0.0_rp)
!
!        iter_time = 0.0_rp
!        time = 0.0_rp
!
!        if (present(tol)) then
!            tolerance = tol
!        else
!            tolerance = 1.0e-6_rp
!        end if
!
!        if (present(niter_max)) then
!            nmax_iter = niter_max
!        else
!            nmax_iter = 1000 * 10
!        end if
!
!        if (present(info)) then
!            print_info = info
!        else
!            print_info = .false.
!        end if
!
!        if (print_info) time = tick()
!
!        niter = 0
!        b_norm = psi_norm(psi_b)
!
!        ! r = b - Ax
!        call full_op(psi, r, tot_energy)
!        r = psi_b - r
!        r_norm = psi_norm(r)
!        ! s = c - A^T*y, assume c = b, y = 0
!        s = psi_b
!
!        p = r
!        q = s
!        kappa = psi_dot_product(s, r)
!        error = r_norm / b_norm
!
!        if (print_info) then
!            print '(A,I0,A,G0.8)', 'bicg_solve: niter = ', niter, &
!                & ', error estimate = ', error
!        end if
!
!        do while (error > tolerance)
!            niter = niter + 1
!
!            if (niter > nmax_iter) then
!                print '(A)', 'bicg_solve: Maximum number of &
!                    &iterations exceeded!'
!                exit
!            end if
!
!            if (print_info) iter_time = tick()
!            ! Ap
!            call full_op(p, Ap, tot_energy)
!            ! A^T*q
!            call full_op(q, Aq, tot_energy, herm_conjg=.true.)
!
!            lambda = psi_dot_product(q, Ap)
!            alpha = kappa / lambda
!            !print *, niter, 'kappa = ', kappa
!            !print *, niter, 'lambda = ', lambda
!            !print *, niter, 'alpha = ', alpha
!
!            psi = psi + alpha * p
!            r = r - alpha * Ap
!            y = y + conjg(alpha) * q
!            s = s - conjg(alpha) * Aq
!
!            beta = kappa
!            kappa = psi_dot_product(s, r)
!            beta = kappa / beta
!            !print *, niter, 'beta = ', beta
!
!            p = r + beta * p
!            q = s + conjg(beta) * q
!
!            r_norm = psi_norm(r)
!            error = r_norm / b_norm
!
!            if (print_info) then
!                print '(A,I0,A,G0.8)', 'bicg_solve: niter = ', niter, &
!                    & ', error estimate = ', error
!
!                write(c, '(I0)') niter
!                c = 'bicg_solve: niter = ' // trim(c) // ','
!                print '(A,A,G0.5,A)', repeat(' ', len(trim(c))), &
!                    & ' iteration time = ', tock(iter_time), ' s'
!             end if
!
!        end do
!
!        if (print_info) then
!            print '(A,G0.5,A)', 'bicg_solve: total time = ', tock(time), ' s'
!        end if
!
!        deallocate(y, r, s, p, q, Ap, Aq)
!
!    end subroutine bicg_solve
    ! #########################################################################

end module iter_methods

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
    ! niter_max - maximum number of iterations - optional, default 100k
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
            nmax_iter = 1000 * 100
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


    subroutine cocg_solve_sep_sym(A, b, x, tot_energy, tol, niter_max, info)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        logical, optional, intent(in) :: info
        real(rp) :: tolerance, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: nmax_iter, niter
        logical :: print_info
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c, c2
        type(TPsiSym) :: syms

        iter_time = 0.0_rp
        time = tick()

        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        if (present(tol)) then
            tolerance = tol
        else
            tolerance = 1.0e-6_rp
        end if

        if (present(niter_max)) then
            nmax_iter = niter_max
        else
            nmax_iter = 1000 * 100
        end if

        if (present(info)) then
            print_info = info
        else
            print_info = .false.
        end if

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        call syms%print

        if (print_info) then
            print *
            print '(A)', repeat('=', 79)
            print '(AA)', 'COCG method with separated symmetries'
            print '(2A, L)', repeat(' ', 4), 'symmetries: p:  ', syms%p
            print '(2A, L)', repeat(' ', 4), '            s:  ', syms%s
            print '(2A, L)', repeat(' ', 4), '            pz: ', syms%pz
            print '(2A, G0.6, A)', repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV'
            print '(3A)', repeat(' ', 4), 'model type = ', A%get_model_type()
            print '(2A, I0)', repeat(' ', 4), 'max iter = ', &
                & nmax_iter

            print '(A)', repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms)
        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r
        p = r
        kappa = psi_sym_product_sep_sym(r, r, syms)
        r_norm = psi_norm_sep_sym(r, syms)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (print_info) then
            write(c, '(I0)') niter
            c = 'niter = ' // trim(c) // ','
            c2 = '---'

            write(*, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                print '(A, G0.8)', ', error estimate: p sym  = ', error(1)
            else
                print '(2A)', ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                print '(4A)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                print '(4A)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tolerance)
            niter = niter + 1

            if (niter > nmax_iter) then
                print '(A)', 'cocg_solve_sep_sym: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            if (print_info) iter_time = tick()

            call A%apply_op(p, q, tot_energy)
            lambda = psi_sym_product_sep_sym(q, p, syms)
            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
            
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp)
                x = x + alpha(1) * pp
                call extract_sym_part_of_wf('p', q, pp)
                r = r - alpha(1) * pp
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp)
                x = x + alpha(2) * pp
                call extract_sym_part_of_wf('s', q, pp)
                r = r - alpha(2) * pp
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp)
                x = x + alpha(3) * pp
                call extract_sym_part_of_wf('pz', q, pp)
                r = r - alpha(3) * pp
            end if

            beta = kappa
            kappa = psi_sym_product_sep_sym(r, r, syms)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

            pp2 = (0.0_rp, 0.0_rp)
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp)
                pp2 = pp2 + beta(1) * pp
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp)
                pp2 = pp2 + beta(2) * pp
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp)
                pp2 = pp2 + beta(3) * pp
            end if
            p = r + pp2

            r_norm = psi_norm_sep_sym(r, syms)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (print_info) then
                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                c2 = '---'

                write(*, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    print '(A, G0.8)', ', error estimate: p sym  = ', error(1)
                else
                    print '(2A)', ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    print '(4A)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    print '(4A)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                print '(A,A,G0.5,A)', repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'

            end if

        end do

        print '(A,G0.6,A)', 'cocg_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        print '(A,I0)', '                    number of iterations = ', niter
        print '(A,G0.6,A)', '                    total time = ', & 
            & tock(time), ' s'
        if (print_info) print '(A)', repeat('#', 79)

        deallocate(r, p, q, pp)

    end subroutine cocg_solve_sep_sym


    subroutine cocg_solve_sep_sym2(A, b, x, tot_energy, tol, niter_max, info)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        logical, optional, intent(in) :: info
        real(rp) :: tolerance, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: nmax_iter, niter
        logical :: print_info
        complex(rp), allocatable :: r_p(:,:,:,:,:)
        complex(rp), allocatable :: r_s(:,:,:,:,:)
        complex(rp), allocatable :: r_z(:,:,:,:,:)
        complex(rp), allocatable :: p_p(:,:,:,:,:)
        complex(rp), allocatable :: p_s(:,:,:,:,:)
        complex(rp), allocatable :: p_z(:,:,:,:,:)
        complex(rp), allocatable :: q_p(:,:,:,:,:)
        complex(rp), allocatable :: q_s(:,:,:,:,:)
        complex(rp), allocatable :: q_z(:,:,:,:,:)
        complex(rp), allocatable :: x_p(:,:,:,:,:)
        complex(rp), allocatable :: x_s(:,:,:,:,:)
        complex(rp), allocatable :: x_z(:,:,:,:,:)
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c, c2
        type(TPsiSym) :: syms

        iter_time = 0.0_rp
        time = tick()

        allocate(r_p, mold=x)
        allocate(p_p, mold=x)
        allocate(q_p, mold=x)
        allocate(r_s, mold=x)
        allocate(p_s, mold=x)
        allocate(q_s, mold=x)
        allocate(r_z, mold=x)
        allocate(p_z, mold=x)
        allocate(q_z, mold=x)
        allocate(x_p, mold=x)
        allocate(x_s, mold=x)
        allocate(x_z, mold=x)
  
        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        r_p = (0.0_rp, 0.0_rp)
        p_p = (0.0_rp, 0.0_rp)
        q_p = (0.0_rp, 0.0_rp)
        x_p = (0.0_rp, 0.0_rp)
        r_s = (0.0_rp, 0.0_rp)
        p_s = (0.0_rp, 0.0_rp)
        q_s = (0.0_rp, 0.0_rp)
        x_s = (0.0_rp, 0.0_rp)
        r_z = (0.0_rp, 0.0_rp)
        p_z = (0.0_rp, 0.0_rp)
        q_z = (0.0_rp, 0.0_rp)
        x_z = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        if (present(tol)) then
            tolerance = tol
        else
            tolerance = 1.0e-6_rp
        end if

        if (present(niter_max)) then
            nmax_iter = niter_max
        else
            nmax_iter = 1000 * 100
        end if

        if (present(info)) then
            print_info = info
        else
            print_info = .false.
        end if

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        call syms%print

        if (print_info) then
            print *
            print '(A)', repeat('=', 79)
            print '(AA)', 'COCG method with separated symmetries 2'
            print '(2A, L)', repeat(' ', 4), 'symmetries: p:  ', syms%p
            print '(2A, L)', repeat(' ', 4), '            s:  ', syms%s
            print '(2A, L)', repeat(' ', 4), '            pz: ', syms%pz
            print '(2A, G0.6, A)', repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV'
            print '(3A)', repeat(' ', 4), 'model type = ', A%get_model_type()
            print '(2A, I0)', repeat(' ', 4), 'max iter = ', &
                & nmax_iter

            print '(A)', repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms)
        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r

        call extract_sym_part_of_wf('p', b, r_p)
        call extract_sym_part_of_wf('s', b, r_s)
        call extract_sym_part_of_wf('pz', b, r_z)

        p_p = r_p
        p_s = r_s
        p_z = r_z
        p = r

      !  if (syms%p) kappa(1) = psi_sym_product(r_p, r_p)
      !  if (syms%s) kappa(2) = psi_sym_product(r_s, r_s)
      !  if (syms%pz) kappa(3) = psi_sym_product(r_z, r_z)

      !  if (syms%p) r_norm(1) = psi_norm(r_p)
      !  if (syms%s) r_norm(2) = psi_norm(r_s)
      !  if (syms%pz) r_norm(3) = psi_norm(r_z)

        kappa = psi_sym_product_sep_sym(r, r, syms)
        r_norm = psi_norm_sep_sym(r, syms)

        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (print_info) then
            write(c, '(I0)') niter
            c = 'niter = ' // trim(c) // ','
            c2 = '---'

            write(*, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                print '(A, G0.8)', ', error estimate: p sym  = ', error(1)
            else
                print '(2A)', ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                print '(4A)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                print '(4A)', repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tolerance)
            niter = niter + 1

            if (niter > nmax_iter) then
                print '(A)', 'cocg_solve_sep_sym2: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            if (print_info) iter_time = tick()

            !p = p_p + p_s + p_z
            
            call A%apply_op(p, q, tot_energy)

            if (syms%p) call extract_sym_part_of_wf('p', q, q_p)
            if (syms%s) call extract_sym_part_of_wf('s', q, q_s)
            if (syms%pz) call extract_sym_part_of_wf('pz', q, q_z)
            
          !  if (syms%p) lambda(1) = psi_sym_product(q_p, p_p)
          !  if (syms%s) lambda(2) = psi_sym_product(q_s, p_s)
          !  if (syms%pz) lambda(3) = psi_sym_product(q_z, p_z)
            lambda = psi_sym_product_sep_sym(q, p, syms)

            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
           
            
            x_p = x_p + alpha(1) * p_p
            r_p = r_p - alpha(1) * q_p

            x_s = x_s + alpha(2) * p_s
            r_s = r_s - alpha(2) * q_s

            x_z = x_z + alpha(3) * p_z
            r_z = r_z - alpha(3) * q_z

            beta = kappa

          !  if (syms%p) kappa(1) = psi_sym_product(r_p, r_p)
          !  if (syms%s) kappa(2) = psi_sym_product(r_s, r_s)
          !  if (syms%pz) kappa(3) = psi_sym_product(r_z, r_z)

            r = r_p + r_s + r_z
            kappa = psi_sym_product_sep_sym(r, r, syms)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

          !  p_p = r_p + beta(1) * p_p
          !  p_s = r_s + beta(2) * p_s
          !  p_z = r_z + beta(3) * p_z

            call extract_sym_part_of_wf('p', p, p_p)
            call extract_sym_part_of_wf('s', p, p_s)
            call extract_sym_part_of_wf('pz', p, p_z)


            pp2 = (0.0_rp, 0.0_rp)
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp)
                pp2 = pp2 + beta(1) * pp
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp)
                pp2 = pp2 + beta(2) * pp
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp)
                pp2 = pp2 + beta(3) * pp
            end if
            p = r + pp2


           ! if (syms%p) r_norm(1) = psi_norm(r_p)
           ! if (syms%s) r_norm(2) = psi_norm(r_s)
           ! if (syms%pz) r_norm(3) = psi_norm(r_z)
            r_norm = psi_norm_sep_sym(r, syms)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (print_info) then
                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                c2 = '---'

                write(*, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    print '(A, G0.8)', ', error estimate: p sym  = ', error(1)
                else
                    print '(2A)', ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    print '(4A)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    print '(3A, G0.8)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    print '(4A)', repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                print '(A,A,G0.5,A)', repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'

            end if

        end do

        x = x_p + x_s + x_z

        print '(A,G0.6,A)', 'cocg_solve_sep_sym2: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        print '(A,I0)', '                    number of iterations = ', niter
        print '(A,G0.6,A)', '                    total time = ', & 
            & tock(time), ' s'
        if (print_info) print '(A)', repeat('#', 79)

        deallocate(r, p, q, pp)

    end subroutine cocg_solve_sep_sym2

 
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

module iter_methods

    ! =========================================================================
    ! Solve (E-H)|psi> = |psi_in> using iterative methods
    ! =========================================================================
    ! implemented methods: COCG, COCR, BiCG, BiCGStab, BiCGStab with
    !  restart (bicgstab2)

    use envir
    use lho_operators, only: lval
    use wf_tools
    use hamiltonian
    use preconditioning
    implicit none

    ! setting for iterative methods
    type :: TIterSettings
        ! output unit 
        integer :: print_unit_id = stdout_unit 
        ! tolerance - if (||r|| / ||b|| < tol), then stop iterations
        real(rp) :: tol = 1.0e-6_rp
        ! restart tolerance for some iterative methods
        real(rp) :: restart_tol = 1.0e-10_rp
        ! maximum number of iterations, if exceeded, then stop
        integer :: niter_max = 100 * 1000
        ! print info about iterations
        logical :: info = .true.
   end type TIterSettings

    contains

    ! -------------------------------------------------------------------------
    ! Iterative methods based on Krylov subspaces
    ! -------------------------------------------------------------------------
    ! COCG method to solve (E-H)|psi> = Vde|vib_in> <=> Ax = b,
    ! the rhs vector b can contain all symmetries (p = p+ + p-, s, pz)
    !  but they are treated separately in the iteration process
    ! the end of iterations is given by the symmetry whose convergence is
    !  the slowest
    !
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
    ! stat - optional output argument, 
    !   stat = 0 - iteration process converged
    !   stat = 1 -  no convergence occured - maximum number of iterations was
    !    exceeded
    ! settings - settings of iteration method
    subroutine cocg_solve_sep_sym(A, b, x, tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: id, niter, niter_max
        logical :: info
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c, c2
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info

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

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'COCG method with separated symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r
        p = r
        kappa = psi_sym_product_sep_sym(r, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c, '(I0)') niter
            c = 'niter = ' // trim(c) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'cocg_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            call A%apply_op(p, q, tot_energy)
            lambda = psi_sym_product_sep_sym(q, p, syms, A%basis_mask)
            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
            
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp, A%basis_mask)
                !x = x + alpha(1) * pp
                call add_multiple_of_psi1_to_psi2(alpha(1), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('p', q, pp, A%basis_mask)
                !r = r - alpha(1) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(1), pp, r, &
                    & A%basis_mask)
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp, A%basis_mask)
                !x = x + alpha(2) * pp
                call add_multiple_of_psi1_to_psi2(alpha(2), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('s', q, pp, A%basis_mask)
                !r = r - alpha(2) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(2), pp, r, &
                    & A%basis_mask)
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp, A%basis_mask)
                !x = x + alpha(3) * pp
                call add_multiple_of_psi1_to_psi2(alpha(3), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('pz', q, pp, A%basis_mask)
                !r = r - alpha(3) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(3), pp, r, &
                    & A%basis_mask)
            end if

            beta = kappa
            kappa = psi_sym_product_sep_sym(r, r, syms, A%basis_mask)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

            pp2 = (0.0_rp, 0.0_rp)
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(1) * pp
                call add_multiple_of_psi1_to_psi2(beta(1), pp, pp2, &
                    & A%basis_mask)
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(2) * pp
                call add_multiple_of_psi1_to_psi2(beta(2), pp, pp2, &
                    & A%basis_mask)
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(3) * pp
                call add_multiple_of_psi1_to_psi2(beta(3), pp, pp2, &
                    & A%basis_mask)
            end if
            p = r + pp2

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'cocg_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, p, q, pp, pp2)

    end subroutine cocg_solve_sep_sym



    ! BiCG method to solve (E-H)|psi> = Vde|vib_in> <=> Ax = b and
    !  simultaneoustly A^T* y = c
    ! the rhs vector b can contain all symmetries (p = p+ + p-, s, pz)
    !  but they are treated separately in the iteration process
    ! the end of iterations is given by the symmetry whose convergence is
    !  the slowest
    !
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
    ! c - right-hand side vector c
    ! y - on input - initial guess y0, on output - the solution y
    ! stat - optional output argument, 
    !   stat = 0 - iteration process converged
    !   stat = 1 -  no convergence occured - maximum number of iterations was
    !    exceeded
    ! settings - settings of iteration method
    subroutine bicg_solve_sep_sym(A, b, x, c, y, tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: c(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: y(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: id, niter, niter_max, i 
        logical :: info, use_sym(3)
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: s(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: Ap(:,:,:,:,:)
        complex(rp), allocatable :: Aq(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c1, c2
        character(2) :: e_syms(3), e_sym
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info

        allocate(r, mold=x)
        allocate(s, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)
        allocate(Ap, mold=x)
        allocate(Aq, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        s = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        Aq = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        e_syms(1) = 'p'
        e_syms(2) = 's'
        e_syms(3) = 'pz'

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'BiCG method with separated symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! r = b - A*x
        call A%apply_op(x, r, tot_energy)
        r = b - r

        ! s = c - A^T*y
        call A%apply_op(y, s, tot_energy, herm_conjg=.true.)
        s = c - s

        p = r
        q = s
        kappa = psi_dot_product_sep_sym(s, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c1, '(I0)') niter
            c1 = 'niter = ' // trim(c1) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'bicg_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            ! Ap
            call A%apply_op(p, Ap, tot_energy)
            ! A^T*q
            call A%apply_op(q, Aq, tot_energy, herm_conjg=.true.)

            lambda = psi_dot_product_sep_sym(q, Ap, syms, A%basis_mask)
            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
 
            ! x = x + alpha * p
            ! r = r - alpha * Ap
            ! y = y + conjg(alpha) * q
            ! s = s - conjg(alpha) * Aq
            use_sym = [syms%p, syms%s, syms%pz]
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! x = x + alpha * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                        & A%basis_mask)
                    ! r = r - alpha * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-alpha(i), pp, r, &
                        & A%basis_mask)
                    ! y = y + conjg(alpha) * q
                    call extract_sym_part_of_wf(e_sym, q, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(conjg(alpha(i)), &
                        & pp, y, A%basis_mask)
                    ! s = s - conjg(alpha) * Aq
                    call extract_sym_part_of_wf(e_sym, Aq, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-conjg(alpha(i)), &
                        & pp, s, A%basis_mask)

                end if
            end do

            beta = kappa
            kappa = psi_dot_product_sep_sym(s, r, syms, A%basis_mask)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

            ! p = r + beta * p
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + beta * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(beta(i), pp, pp2, &
                        & A%basis_mask)
                end if
            end do
            p = r + pp2

            ! q = s + conjg(beta) * q
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + conjg(beta) * q
                    call extract_sym_part_of_wf(e_sym, q, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(conjg(beta(i)), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            q = s + pp2

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c1, '(I0)') niter
                c1 = 'niter = ' // trim(c1) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c1))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'bicg_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, s, p, q, Ap, Aq, pp, pp2)

    end subroutine bicg_solve_sep_sym


    ! BiCGStab method to solve (E-H)|psi> = Vde|vib_in> <=> Ax = b 
    ! the rhs vector b can contain all symmetries (p = p+ + p-, s, pz)
    !  but they are treated separately in the iteration process
    ! the end of iterations is given by the symmetry whose convergence is
    !  the slowest
    !
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
    ! w - such a vector that <w|r> /= 0
    ! stat - optional output argument, 
    !   stat = 0 - iteration process converged
    !   stat = 1 -  no convergence occured - maximum number of iterations was
    !    exceeded
    ! settings - settings of iteration method
    subroutine bicgstab_solve_sep_sym(A, b, x, w, tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: w(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: id, niter, niter_max, i 
        logical :: info, use_sym(3)
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: s(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: Ap(:,:,:,:,:)
        complex(rp), allocatable :: As(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3), &
            & omega(3), omega1(3), omega2(3)
        character(80) :: c1, c2
        character(2) :: e_syms(3), e_sym
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info

        allocate(r, mold=x)
        allocate(s, mold=x)
        allocate(p, mold=x)
        allocate(Ap, mold=x)
        allocate(As, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        s = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        As = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        omega = (0.0_rp, 0.0_rp)
        omega1 = (0.0_rp, 0.0_rp)
        omega2 = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        e_syms(1) = 'p'
        e_syms(2) = 's'
        e_syms(3) = 'pz'

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        use_sym = [syms%p, syms%s, syms%pz]

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'BiCGStab method with separated symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! r = b - A*x
        call A%apply_op(x, r, tot_energy)
        r = b - r

        p = r
        kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c1, '(I0)') niter
            c1 = 'niter = ' // trim(c1) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'bicgstab_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            ! Ap
            call A%apply_op(p, Ap, tot_energy)

            lambda = psi_dot_product_sep_sym(w, Ap, syms, A%basis_mask)

            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)

            ! s = r - alpha * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - alpha * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-alpha(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            s = r + pp2

            call A%apply_op(s, As, tot_energy)

            ! omega = <As|s> / <As|As>
            omega1 = psi_dot_product_sep_sym(As, s, syms, A%basis_mask)
            omega2 = psi_dot_product_sep_sym(As, As, syms, A%basis_mask)
            if (syms%p) omega(1) = omega1(1) / omega2(1)
            if (syms%s) omega(2) = omega1(2) / omega2(2)
            if (syms%pz) omega(3) = omega1(3) / omega2(3)
           
            ! x = x + alpha * p + omega * s
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! x = x + alpha * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                        & A%basis_mask)
                    ! x = x + omega * s
                    call extract_sym_part_of_wf(e_sym, s, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(omega(i), pp, x, &
                        & A%basis_mask)
                end if
            end do

            ! r = s - omega * As
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - omega * As
                    call extract_sym_part_of_wf(e_sym, As, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-omega(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            r = s + pp2

            beta = kappa
            kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)

            if (syms%p) beta(1) = alpha(1) / omega(1) * kappa(1) / beta(1)
            if (syms%s) beta(2) = alpha(2) / omega(2) * kappa(2) / beta(2)
            if (syms%pz) beta(3) = alpha(3) / omega(3) * kappa(3) / beta(3)

            ! p = r + beta * p - beta * omega * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + beta * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(beta(i), pp, pp2, &
                        & A%basis_mask)

                    ! pp2 = pp2 - beta * omega * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-beta(i) * omega(i), &
                        & pp, pp2, A%basis_mask)

                end if
            end do
            p = r + pp2

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c1, '(I0)') niter
                c1 = 'niter = ' // trim(c1) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c1))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'bicgstab_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, s, p, Ap, As, pp, pp2)

    end subroutine bicgstab_solve_sep_sym


    ! BiCGStab method with restart to solve (E-H)|psi> = Vde|vib_in> <=> Ax = b 
    ! the rhs vector b can contain all symmetries (p = p+ + p-, s, pz)
    !  but they are treated separately in the iteration process
    ! the end of iterations is given by the symmetry whose convergence is
    !  the slowest
    !
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
    ! w - such a vector that <w|r> /= 0
    ! stat - optional output argument, 
    !   stat = 0 - iteration process converged
    !   stat = 1 -  no convergence occured - maximum number of iterations was
    !    exceeded
    ! settings - settings of iteration method
    subroutine bicgstab2_solve_sep_sym(A, b, x, w, tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: w(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time, &
            & s_norm(3), s_error(3), restart_tol
        integer :: id, niter, niter_max, i 
        logical :: info, use_sym(3), restart
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: s(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: Ap(:,:,:,:,:)
        complex(rp), allocatable :: As(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3), &
            & omega(3), omega1(3), omega2(3)
        character(80) :: c1, c2
        character(2) :: e_syms(3), e_sym
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info
        restart_tol = settings%restart_tol

        allocate(r, mold=x)
        allocate(s, mold=x)
        allocate(p, mold=x)
        allocate(Ap, mold=x)
        allocate(As, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        s = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        As = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        omega = (0.0_rp, 0.0_rp)
        omega1 = (0.0_rp, 0.0_rp)
        omega2 = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        s_norm = 0.0_rp
        error = 0.0_rp
        s_error = 0.0_rp

        restart = .false.

        e_syms(1) = 'p'
        e_syms(2) = 's'
        e_syms(3) = 'pz'

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        use_sym = [syms%p, syms%s, syms%pz]

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'BiCGStab method with restart with separated &
                &symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! r = b - A*x
        call A%apply_op(x, r, tot_energy)
        r = b - r

        p = r
        kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c1, '(I0)') niter
            c1 = 'niter = ' // trim(c1) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'bicgstab2_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            ! Ap
            call A%apply_op(p, Ap, tot_energy)

            lambda = psi_dot_product_sep_sym(w, Ap, syms, A%basis_mask)

            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)

            ! s = r - alpha * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - alpha * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-alpha(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            s = r + pp2

            s_norm = psi_norm_sep_sym(s, syms, A%basis_mask)
            if (syms%p) s_error(1) = s_norm(1) / b_norm(1)
            if (syms%s) s_error(2) = s_norm(2) / b_norm(2)
            if (syms%pz) s_error(3) = s_norm(3) / b_norm(3)

            ! end iterations if ||s|| / ||b|| is small enough
            if (max(s_error(1), s_error(2), s_error(2)) < tol) then
                ! x = x + alpha * p
                do i = 1, 3
                    if (use_sym(i)) then
                        e_sym = e_syms(i)
                        ! x = x + alpha * p
                        call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                        call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                            & A%basis_mask)
                    end if
                end do
                exit
            end if

            call A%apply_op(s, As, tot_energy)

            ! omega = <As|s> / <As|As>
            omega1 = psi_dot_product_sep_sym(As, s, syms, A%basis_mask)
            omega2 = psi_dot_product_sep_sym(As, As, syms, A%basis_mask)
            if (syms%p) omega(1) = omega1(1) / omega2(1)
            if (syms%s) omega(2) = omega1(2) / omega2(2)
            if (syms%pz) omega(3) = omega1(3) / omega2(3)
           
            ! x = x + alpha * p + omega * s
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! x = x + alpha * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                        & A%basis_mask)
                    ! x = x + omega * s
                    call extract_sym_part_of_wf(e_sym, s, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(omega(i), pp, x, &
                        & A%basis_mask)
                end if
            end do

            ! r = s - omega * As
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - omega * As
                    call extract_sym_part_of_wf(e_sym, As, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-omega(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            r = s + pp2

            beta = kappa
            kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)

            if (syms%p) beta(1) = alpha(1) / omega(1) * kappa(1) / beta(1)
            if (syms%s) beta(2) = alpha(2) / omega(2) * kappa(2) / beta(2)
            if (syms%pz) beta(3) = alpha(3) / omega(3) * kappa(3) / beta(3)

            ! p = r + beta * p - beta * omega * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + beta * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(beta(i), pp, pp2, &
                        & A%basis_mask)

                    ! pp2 = pp2 - beta * omega * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-beta(i) * omega(i), &
                        & pp, pp2, A%basis_mask)

                end if
            end do
            p = r + pp2

            ! restart iterations if |kappa| < restart_tol
            do i = 1, 3
                if (use_sym(i)) then 
                    if (abs(kappa(i)) < restart_tol) restart = .true.
                end if
            end do

            if (restart) then
                write(id, *) 'bicgstab2_solve_sep_sym: restarting iterations...'
                w = r
                p = r
                kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)
                restart = .false.
            end if

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c1, '(I0)') niter
                c1 = 'niter = ' // trim(c1) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c1))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'bicgstab2_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, s, p, Ap, As, pp, pp2)

    end subroutine bicgstab2_solve_sep_sym


    ! COCR method to solve (E-H)|psi> = Vde|vib_in> <=> Ax = b,
    ! the rhs vector b can contain all symmetries (p = p+ + p-, s, pz)
    !  but they are treated separately in the iteration process
    ! the end of iterations is given by the symmetry whose convergence is
    !  the slowest
    !
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
    ! stat - optional output argument, 
    !   stat = 0 - iteration process converged
    !   stat = 1 -  no convergence occured - maximum number of iterations was
    !    exceeded
    ! settings - settings of iteration method
    subroutine cocr_solve_sep_sym(A, b, x, tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: id, niter, niter_max, i
        logical :: info, use_sym(3)
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: Ar(:,:,:,:,:)
        complex(rp), allocatable :: Ap(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c, c2
        character(2) :: e_syms(3), e_sym
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info

        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(Ar, mold=x)
        allocate(Ap, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        Ar = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        e_syms(1) = 'p'
        e_syms(2) = 's'
        e_syms(3) = 'pz'

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        use_sym = [syms%p, syms%s, syms%pz]

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'COCR method with separated symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r
        p = r

        call A%apply_op(r, Ar, tot_energy)

        kappa = psi_sym_product_sep_sym(r, Ar, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c, '(I0)') niter
            c = 'niter = ' // trim(c) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'cocr_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            call A%apply_op(p, Ap, tot_energy)
            lambda = psi_sym_product_sep_sym(Ap, Ap, syms, A%basis_mask)
            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
           

            ! x = x + alpha * p
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                        & A%basis_mask)
                end if
            end do

            ! r = r - alpha * Ap
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-alpha(i), pp, r, &
                        & A%basis_mask)
                end if
            end do

            beta = kappa
            call A%apply_op(r, Ar, tot_energy)
            kappa = psi_sym_product_sep_sym(r, Ar, syms, A%basis_mask)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

            ! p = r + beta * p
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + beta * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(beta(i), pp, pp2, &
                        & A%basis_mask)
                end if
            end do
            p = r + pp2

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'cocr_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, p, Ar, Ap, pp, pp2)

    end subroutine cocr_solve_sep_sym
    ! #########################################################################


    subroutine cocg_solve_sep_sym_prec(A, b, x, prec, tot_energy, stat, &
            & settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        type(TDirectBendInversePrec), intent(in) :: prec
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time
        integer :: id, niter, niter_max
        logical :: info
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: w(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: q(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3)
        character(80) :: c, c2
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info

        allocate(r, mold=x)
        allocate(p, mold=x)
        allocate(q, mold=x)
        allocate(w, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)

        r = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        q = (0.0_rp, 0.0_rp)
        w = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        error = 0.0_rp

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'COCG method with separated symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! A|x0>
        call A%apply_op(x, r, tot_energy)
        r = b - r

        ! solve Pw = r
        call prec%apply_prec(r, w)
        p = w

        kappa = psi_sym_product_sep_sym(w, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c, '(I0)') niter
            c = 'niter = ' // trim(c) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'cocg_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            call A%apply_op(p, q, tot_energy)
            lambda = psi_sym_product_sep_sym(q, p, syms, A%basis_mask)
            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)
            
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp, A%basis_mask)
                !x = x + alpha(1) * pp
                call add_multiple_of_psi1_to_psi2(alpha(1), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('p', q, pp, A%basis_mask)
                !r = r - alpha(1) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(1), pp, r, &
                    & A%basis_mask)
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp, A%basis_mask)
                !x = x + alpha(2) * pp
                call add_multiple_of_psi1_to_psi2(alpha(2), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('s', q, pp, A%basis_mask)
                !r = r - alpha(2) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(2), pp, r, &
                    & A%basis_mask)
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp, A%basis_mask)
                !x = x + alpha(3) * pp
                call add_multiple_of_psi1_to_psi2(alpha(3), pp, x, &
                    & A%basis_mask)
                call extract_sym_part_of_wf('pz', q, pp, A%basis_mask)
                !r = r - alpha(3) * pp
                call add_multiple_of_psi1_to_psi2(-alpha(3), pp, r, &
                    & A%basis_mask)
            end if

            ! solve Pw = r
            call prec%apply_prec(r, w)

            beta = kappa
            kappa = psi_sym_product_sep_sym(w, r, syms, A%basis_mask)

            if (syms%p) beta(1) = kappa(1) / beta(1)
            if (syms%s) beta(2) = kappa(2) / beta(2)
            if (syms%pz) beta(3) = kappa(3) / beta(3)

            pp2 = (0.0_rp, 0.0_rp)
            if (syms%p) then
                call extract_sym_part_of_wf('p', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(1) * pp
                call add_multiple_of_psi1_to_psi2(beta(1), pp, pp2, &
                    & A%basis_mask)
            end if
            if (syms%s) then
                call extract_sym_part_of_wf('s', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(2) * pp
                call add_multiple_of_psi1_to_psi2(beta(2), pp, pp2, &
                    & A%basis_mask)
            end if
            if (syms%pz) then
                call extract_sym_part_of_wf('pz', p, pp, A%basis_mask)
                !pp2 = pp2 + beta(3) * pp
                call add_multiple_of_psi1_to_psi2(beta(3), pp, pp2, &
                    & A%basis_mask)
            end if
            p = w + pp2

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c, '(I0)') niter
                c = 'niter = ' // trim(c) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'cocg_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, p, q, pp, pp2)

    end subroutine cocg_solve_sep_sym_prec


    subroutine bicgstab2_solve_sep_sym_prec(A, b, x, w, prec, &
            & tot_energy, stat, settings)
        type(THamiltonian), intent(inout) :: A
        complex(rp), intent(in) :: b(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: x(0:,0:,0:,-2:,:)
        complex(rp), intent(inout) :: w(0:,0:,0:,-2:,:)
        type(TDirectBendInversePrec), intent(in) :: prec
        real(rp), intent(in) :: tot_energy
        integer, optional, intent(out) :: stat
        type(TIterSettings), intent(in) :: settings
        real(rp) :: tol, b_norm(3), r_norm(3), error(3), iter_time, time, &
            & s_norm(3), s_error(3), restart_tol
        integer :: id, niter, niter_max, i 
        logical :: info, use_sym(3), restart
        complex(rp), allocatable :: r(:,:,:,:,:)
        complex(rp), allocatable :: s(:,:,:,:,:)
        complex(rp), allocatable :: p(:,:,:,:,:)
        complex(rp), allocatable :: v(:,:,:,:,:)
        complex(rp), allocatable :: z(:,:,:,:,:)
        complex(rp), allocatable :: Ap(:,:,:,:,:)
        complex(rp), allocatable :: As(:,:,:,:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)
        complex(rp), allocatable :: pp2(:,:,:,:,:)
        complex(rp), allocatable :: t(:,:,:,:,:)
        complex(rp), allocatable :: u(:,:,:,:,:)
        complex(rp) :: alpha(3), beta(3), kappa(3), lambda(3), &
            & omega(3), omega1(3), omega2(3)
        character(80) :: c1, c2
        character(2) :: e_syms(3), e_sym
        type(TPsiSym) :: syms

        time = tick()
        iter_time = 0.0_rp

        id = settings%print_unit_id
        tol = settings%tol
        id = settings%print_unit_id
        niter_max = settings%niter_max
        info = settings%info
        restart_tol = settings%restart_tol

        allocate(r, mold=x)
        allocate(s, mold=x)
        allocate(p, mold=x)
        allocate(v, mold=x)
        allocate(z, mold=x)
        allocate(Ap, mold=x)
        allocate(As, mold=x)
        allocate(pp, mold=x)
        allocate(pp2, mold=x)
        allocate(t, mold=x)
        allocate(u, mold=x)

        r = (0.0_rp, 0.0_rp)
        s = (0.0_rp, 0.0_rp)
        p = (0.0_rp, 0.0_rp)
        v = (0.0_rp, 0.0_rp)
        z = (0.0_rp, 0.0_rp)
        Ap = (0.0_rp, 0.0_rp)
        As = (0.0_rp, 0.0_rp)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
        t = (0.0_rp, 0.0_rp)
        u = (0.0_rp, 0.0_rp)

        alpha = (0.0_rp, 0.0_rp)
        beta = (0.0_rp, 0.0_rp)
        kappa = (0.0_rp, 0.0_rp)
        lambda = (0.0_rp, 0.0_rp)
        omega = (0.0_rp, 0.0_rp)
        omega1 = (0.0_rp, 0.0_rp)
        omega2 = (0.0_rp, 0.0_rp)
        b_norm = 0.0_rp
        r_norm = 0.0_rp
        s_norm = 0.0_rp
        error = 0.0_rp
        s_error = 0.0_rp

        restart = .false.

        e_syms(1) = 'p'
        e_syms(2) = 's'
        e_syms(3) = 'pz'

        if (present(stat)) stat = 0

        ! get symmetries of rhs vector b
        call analyze_psi_sym(b, syms) 
        use_sym = [syms%p, syms%s, syms%pz]

        if (info) then
            write(id, *)
            write(id, '(A)') repeat('=', 79)
            write(id, '(AA)') 'BiCGStab method with restart with separated &
                &symmetries'
            write(id, '(2A, L)') repeat(' ', 4), 'symmetries: p:  ', syms%p
            write(id, '(2A, L)') repeat(' ', 4), '            s:  ', syms%s
            write(id, '(2A, L)') repeat(' ', 4), '            pz: ', syms%pz
            write(id, '(2A, G0.6, A)') repeat(' ', 4), 'E = ', &
                & tot_energy * phys_h0, ' eV (tot_energy)'
            write(id, '(3A)') repeat(' ', 4), 'model type = ', &
                & trim(A%get_model_name())
            write(id, '(2A, I0)') repeat(' ', 4), 'max iter = ', &
                & niter_max

            write(id, '(A)') repeat('=', 79)
        end if

        niter = 0

        b_norm = psi_norm_sep_sym(b, syms, A%basis_mask)
        ! r = b - A*x
        call A%apply_op(x, r, tot_energy)
        r = b - r

        p = r
        kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)
        r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)
        
        if (syms%p) error(1) = r_norm(1) / b_norm(1)
        if (syms%s) error(2) = r_norm(2) / b_norm(2)
        if (syms%pz) error(3) = r_norm(3) / b_norm(3)

        if (info) then
            write(c1, '(I0)') niter
            c1 = 'niter = ' // trim(c1) // ','
            c2 = '---'

            write(id, '(A,I0)', advance='no') 'niter = ', niter
            if (syms%p) then
                write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
            else
                write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
            end if
            if (syms%s) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', error(2)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 's sym  = ', trim(c2)
            end if
            if (syms%pz) then
                write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', error(3)
            else
                write(id, '(4A)') repeat(' ', len(trim(c1))), &
                    & repeat(' ', 17), 'pz sym = ', trim(c2)
            end if
        end if


        do while (max(error(1), error(2), error(3)) > tol)
            niter = niter + 1

            if (niter > niter_max) then
                write(id, '(A)') 'bicgstab2_solve_sep_sym: Maximum number of &
                    &iterations has been EXCEEDED!'
                if (present(stat)) stat = 1
                exit
            end if

            if (info) iter_time = tick()

            ! prec 
            call prec%apply_prec(p, v)
            ! Ap
            call A%apply_op(v, Ap, tot_energy)

            lambda = psi_dot_product_sep_sym(w, Ap, syms, A%basis_mask)

            if (syms%p) alpha(1) = kappa(1) / lambda(1)
            if (syms%s) alpha(2) = kappa(2) / lambda(2)
            if (syms%pz) alpha(3) = kappa(3) / lambda(3)

            ! s = r - alpha * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - alpha * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-alpha(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            s = r + pp2

            s_norm = psi_norm_sep_sym(s, syms, A%basis_mask)
            if (syms%p) s_error(1) = s_norm(1) / b_norm(1)
            if (syms%s) s_error(2) = s_norm(2) / b_norm(2)
            if (syms%pz) s_error(3) = s_norm(3) / b_norm(3)

            ! end iterations if ||s|| / ||b|| is small enough
            if (max(s_error(1), s_error(2), s_error(2)) < tol) then
                ! x = x + alpha * v
                do i = 1, 3
                    if (use_sym(i)) then
                        e_sym = e_syms(i)
                        ! x = x + alpha * v
                        call extract_sym_part_of_wf(e_sym, v, pp, A%basis_mask)
                        call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                            & A%basis_mask)
                    end if
                end do
                exit
            end if

            ! prec
            call prec%apply_prec(s, z)
            call A%apply_op(z, As, tot_energy)

            ! apply left prec
            ! t = K1^{-1}As
            ! u = K1^{-1}s
            ! omega = <t|s> / <t|t>
            call prec%apply_L_prec(As, t)
            call prec%apply_L_prec(s, u)
            omega1 = psi_dot_product_sep_sym(t, u, syms, A%basis_mask)
            omega2 = psi_dot_product_sep_sym(t, t, syms, A%basis_mask)
            if (syms%p) omega(1) = omega1(1) / omega2(1)
            if (syms%s) omega(2) = omega1(2) / omega2(2)
            if (syms%pz) omega(3) = omega1(3) / omega2(3)
           
            ! x = x + alpha * v + omega * z
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! x = x + alpha * v
                    call extract_sym_part_of_wf(e_sym, v, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(alpha(i), pp, x, &
                        & A%basis_mask)
                    ! x = x + omega * z
                    call extract_sym_part_of_wf(e_sym, z, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(omega(i), pp, x, &
                        & A%basis_mask)
                end if
            end do

            ! r = s - omega * As
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 - omega * As
                    call extract_sym_part_of_wf(e_sym, As, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-omega(i), &
                        & pp, pp2, A%basis_mask)
                end if
            end do
            r = s + pp2

            beta = kappa
            kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)

            if (syms%p) beta(1) = alpha(1) / omega(1) * kappa(1) / beta(1)
            if (syms%s) beta(2) = alpha(2) / omega(2) * kappa(2) / beta(2)
            if (syms%pz) beta(3) = alpha(3) / omega(3) * kappa(3) / beta(3)

            ! p = r + beta * p - beta * omega * Ap
            pp2 = (0.0_rp, 0.0_rp)
            do i = 1, 3
                if (use_sym(i)) then
                    e_sym = e_syms(i)
                    ! pp2 = pp2 + beta * p
                    call extract_sym_part_of_wf(e_sym, p, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(beta(i), pp, pp2, &
                        & A%basis_mask)

                    ! pp2 = pp2 - beta * omega * Ap
                    call extract_sym_part_of_wf(e_sym, Ap, pp, A%basis_mask)
                    call add_multiple_of_psi1_to_psi2(-beta(i) * omega(i), &
                        & pp, pp2, A%basis_mask)

                end if
            end do
            p = r + pp2

            ! restart iterations if |kappa| < restart_tol
            do i = 1, 3
                if (use_sym(i)) then 
                    if (abs(kappa(i)) < restart_tol) restart = .true.
                end if
            end do

            if (restart) then
                write(id, *) 'bicgstab2_solve_sep_sym: restarting iterations...'
                w = r
                p = r
                kappa = psi_dot_product_sep_sym(w, r, syms, A%basis_mask)
                restart = .false.
            end if

            r_norm = psi_norm_sep_sym(r, syms, A%basis_mask)

            if (syms%p) error(1) = r_norm(1) / b_norm(1)
            if (syms%s) error(2) = r_norm(2) / b_norm(2)
            if (syms%pz) error(3) = r_norm(3) / b_norm(3)

            if (info) then
                write(c1, '(I0)') niter
                c1 = 'niter = ' // trim(c1) // ','
                c2 = '---'

                write(id, '(A,I0)', advance='no') 'niter = ', niter
                if (syms%p) then
                    write(id, '(A, G0.8)') ', error estimate: p sym  = ', error(1)
                else
                    write(id, '(2A)') ', error estimate: p sym  = ', trim(c2)
                end if
                if (syms%s) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', error(2)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 's sym  = ', trim(c2)
                end if
                if (syms%pz) then
                    write(id, '(3A, G0.8)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', error(3)
                else
                    write(id, '(4A)') repeat(' ', len(trim(c1))), &
                        & repeat(' ', 17), 'pz sym = ', trim(c2)
                end if
                write(id, '(A,A,G0.5,A)') repeat(' ', len(trim(c1))), &
                    & ' iteration time = ', tock(iter_time), ' s'

                if (mod(niter, 10) == 0) flush(id)

            end if

        end do

        write(id, '(A,G0.6,A)') 'bicgstab2_solve_sep_sym: tot_energy = ', &
            & tot_energy * phys_h0, ' eV'
        write(id, '(A,I0)') '                    number of iterations = ', niter
        write(id, '(A,G0.6,A)') '                    total time = ', & 
            & tock(time), ' s'
        flush(id)
        if (info) write(id, '(A)') repeat('#', 79)

        deallocate(r, s, p, Ap, As, pp, pp2, z, v, t, u)

    end subroutine bicgstab2_solve_sep_sym_prec

    ! solve (E-H)|psi> = |psi_b>  <=> Ax=b
    ! arguments:
    ! A - matrix A represented by instance of THamiltonian class
    ! b - right-hand side vector b
    ! x - on input - initial guess x0, on output - the solution x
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
            print '(3A)', repeat(' ', 13), 'model type = ', A%get_model_name()
            print '(2A, I0)', repeat(' ', 13), 'max iter = ', &
                & nmax_iter

            if (present(preconditioner)) then
                print '(3A)', repeat(' ', 13), 'preconditioning used - ', &
                    preconditioner%get_model_name()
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

        deallocate(r, p, q, w)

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
                & A%get_model_name()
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

end module iter_methods

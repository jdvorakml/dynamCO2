module preconditioning

    use envir
    use basis
    use model_params
    use hamiltonian
    use restricted_hamiltonian
    implicit none

    private 
    public :: TDirectBendInversePrec

    ! Precondiitoner
    ! Matrix A = E - H is approximated by block diagonal matrix K
    !  K = \sum_{ns, nt} |ns, nt> K(ns,nt) <ns,nt|.
    ! Blocks K(ns,nt) are given by
    !  K(ns,nt) = \sum{nb,lb,p,mb,kb,q} |nb,lb,p> x
    !   x <ns,nt,nb,lb,p|A|ns,nt,mb,kb,q> <mb,kb,q|
    !
    ! Applying the preconditioner on a vector c, i.e. z = K{^-1}c
    ! is equivalent to solving Kz = c.
    ! 1) Evaluate preconditioner matrix K
    ! 2) Solving Kz = c
    !  2a) Calculate LU decomposition of K 
    !  2b) Find z using forward and backward substitutions
    !
    ! Ad 1) To find explicit elements of matrix K, we apply the operator
    !        A to basis vectors. By applying A on i-th basis vector we get
    !        i-th column of matrix A.
    ! Ad 2) Since K is block diagonal, we can perform the LU decomposition 
    !        for each block separately. 
    type :: TDirectBendInversePrec
        ! output unit id
        integer, private :: print_unit_id = stdout_unit
        ! basis 
        ! nd_size - number of discrete states
        ! ns_size - number of symmetric stretch vibrational states
        ! nt_size - number of asymmetric stretch vibrational states
        ! nb_size - number of bending vibrational states with angular
        !  momentum lb in interval -lb_max, -lb_max + 1, ..., lb_max
        integer, private :: ns
        integer, private :: nt
        integer, private :: nb
        integer, private :: lb_max = 2
        integer, private :: nd = 3
        ! size of bend-discrete block (nb,lb,d)
        integer :: n
        type(TModel), private :: model_params
        ! array to store diagonal blocks of preconditioner and later
        !  their LU decompositions
        ! K(ns,nt) = matrices(:,:,ns,nt) = LU(ns,nt)
        complex(rp), allocatable :: matrices(:,:,:,:)
        ! store permutation vectors of LU decomp
        ! ipiv(:,ns,nt) is vector of row swaps (belonging to block K(ns,nt)
        integer, allocatable :: ipiv(:,:,:)

        contains
            procedure, pass :: init => init_direct_bend_inverse_prec
            procedure, pass :: evaluate_matrices
            procedure, pass :: opt_evaluate_matrices
            procedure, pass :: lu_decomp
            procedure, pass :: apply_prec
            procedure, pass :: apply_L_prec
            final :: destructor_TDirectBendInversePrec

    end type TDirectBendInversePrec


    contains

    ! initialize instance of TDirectBendInversePrec
    ! ns = number of symmetric stretch basis states
    ! nt = number of asymmetric stretch basis states
    ! nb = number of bending basis states
    ! model_params - all necessary model parameters for dynamics
    ! print_unit_id - output unit, optional, default is stdout 
    subroutine init_direct_bend_inverse_prec(self, ns, nt, nb, model, &
            & print_unit_id) 
        class(TDirectBendInversePrec), intent(inout) :: self
        integer, intent(in) :: ns, nt, nb
        type(TModel), intent(in) :: model
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) self%print_unit_id = print_unit_id
        id = self%print_unit_id

        write(id, '(A)') 'Initializing Direct Bend Inverse Preconditioner'

        self%ns = ns
        self%nt = nt
        self%nb = nb

        self%model_params = model

    end subroutine init_direct_bend_inverse_prec


    subroutine destructor_TDirectBendInversePrec(self)
        type(TDirectBendInversePrec), intent(inout) :: self

        write(self%print_unit_id, '(A)') 'TDirectBendInversePrec: deallocating&
            & arrays...'

        if (allocated(self%matrices)) deallocate(self%matrices)
        if (allocated(self%ipiv)) deallocate(self%ipiv)

    end subroutine destructor_TDirectBendInversePrec

    ! Find elements of the preconditioner matrix by applying the 
    !  the operator A = E - H for given total energy E on basis vectors
    subroutine evaluate_matrices(self, total_energy)
        class(TDirectBendInversePrec), intent(inout) :: self
        real(rp), intent(in) :: total_energy
        type(THamiltonian) :: ham
        complex(rp), allocatable :: vector(:,:,:,:,:)
        complex(rp), allocatable :: column(:,:,:,:,:)
        real(rp) :: time
        integer :: n, id, ic, ir, is, it, p, q, ib, jb, lb, kb, k, j

        time = tick()
        id = self%print_unit_id

        ! allocate array to store preconditioner blocks
        if (allocated(self%matrices)) deallocate(self%matrices)
        ! size of blocks
        n = self%nd * get_number_of_bend_states(self%nb-1)
        self%n = n
        write(id, '(A)') 'TDirectBendInversePrec: Allocating matrices...'
        allocate(self%matrices(n, n, 0:self%ns-1, 0:self%nt-1))

        self%matrices = (0.0_rp, 0.0_rp)

        allocate(vector(0:self%ns-1, 0:self%nt-1, 0:self%nb-1, -2:2, 1:3))
        allocate(column, mold=vector)
        vector = (0.0_rp, 0.0_rp)
        column = (0.0_rp, 0.0_rp)

        ! initiate the operator A = E - H
        call ham%init(self%ns, self%nt, self%nb, self%model_params, &
            & print_unit_id=self%print_unit_id)

        write(id, '(A)') 'TDirectBendInversePrec: Evaluating matrices...'
        do it = 0, self%nt - 1
            do is = 0, self%ns- 1
                ic = 1 
                write(id, '(A, I0, A, I0)') '  evaluating for is = ', is, &
                & ', it = ', it
                do jb = 0, self%nb- 1
                    k = lval(jb)
                    do kb = -k, k, 2
                        do p = 1, 3
                            ! basis vector
                            vector = (0.0_rp, 0.0_rp)
                            vector(is, it, jb, kb, p) = 1.0_rp

                            call ham%apply_op(vector, column, total_energy)

                            ir = 1
                            do ib = 0, self%nb - 1
                                j = lval(ib)
                                do lb = -j, j, 2
                                    do q = 1, 3
                                        self%matrices(ir, ic, is, it) = &
                                            & column(is, it, ib, lb, q)
                                        ir = ir + 1
                                    end do
                                end do
                            end do
                            ic = ic + 1
                        end do
                    end do
                end do
            end do
        end do
        write(id, '(A, G0.6, A)') 'TDirectBendInversePrec: matrices &
            &evaluated in ', tock(time), ' seconds'

        deallocate(vector, column)

    end subroutine evaluate_matrices


    subroutine opt_evaluate_matrices(self, total_energy)
        class(TDirectBendInversePrec), intent(inout) :: self
        real(rp), intent(in) :: total_energy
        type(TRestrictedHamiltonian) :: rham
        complex(rp), allocatable :: vector(:,:,:,:,:)
        complex(rp), allocatable :: column(:,:,:,:,:)
        real(rp) :: time
        integer :: n, id, ic, ir, is, it, p, q, ib, jb, lb, kb, k, j, &
            & nsmin, nsmax, ntmin, ntmax, nbmin, nbmax, dns, dnb, dnt, &
            & ns2, nt2, nb2, id_scratch

        time = tick()
        id = self%print_unit_id

        ! allocate array to store preconditioner blocks
        if (allocated(self%matrices)) deallocate(self%matrices)
        ! size of blocks
        n = self%nd * get_number_of_bend_states(self%nb-1)
        self%n = n
        write(id, '(A)') 'TDirectBendInversePrec: Allocating matrices...'
        allocate(self%matrices(n, n, 0:self%ns-1, 0:self%nt-1))

        self%matrices = (0.0_rp, 0.0_rp)

        allocate(vector(0:self%ns-1, 0:self%nt-1, 0:self%nb-1, -2:2, 1:3))
        allocate(column, mold=vector)
        vector = (0.0_rp, 0.0_rp)
        column = (0.0_rp, 0.0_rp)

        write(id, '(A)') 'TDirectBendInversePrec: Evaluating matrices in &
            &optimized way...'

        dns = 4
        dnb = 6
        dnt = 2

        open(newunit=id_scratch, status='scratch')
        do it = 0, self%nt - 1
            ntmin = it - dnt
            if (ntmin < 0) ntmin = 0
            ntmax = it + dnt
            if (ntmax > self%nt - 1) ntmax = self%nt - 1
            nt2 = ntmax - ntmin + 1

            do is = 0, self%ns - 1
                nsmin = is - dns
                if (nsmin < 0) nsmin = 0
                nsmax = is + dns
                if (nsmax > self%ns - 1) nsmax = self%ns - 1
                ns2 = nsmax - nsmin + 1

                write(id, '(A, I0, A, I0)') '  evaluating block for is = ', is, &
                    & ', it = ', it
                flush(id)

                ic = 1
                do jb = 0, self%nb - 1
                    nbmin = jb - dnb
                    if (nbmin < 0) nbmin = 0
                    nbmax = jb + dnb
                    if (nbmax > self%nb - 1) nbmax = self%nb - 1
                    nb2 = nbmax - nbmin + 1

                    call rham%init(nsmin, ntmin, nbmin, ns2, nt2, nb2, &
                        & self%model_params, &
                        & print_unit_id=id_scratch)!self%print_unit_id)

                    k = lval(jb)
                    do kb = -k, k, 2
                        do p = 1, 3

                            vector(is, it, jb, kb, p) = 1.0_rp
                            call rham%apply_op(vector(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax,:,:), &
                                & column(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax,:,:), &
                                & total_energy)

                            ir = 1
                            do ib = 0, self%nb - 1
                                j = lval(ib)
                                do lb = -j, j, 2
                                    do q = 1, 3
                                        self%matrices(ir, ic, is, it) = &
                                            & column(is, it, ib, lb, q)
                                        ir = ir + 1
                                    end do
                                end do
                            end do
                            ic = ic + 1

                            vector(is, it, jb, kb, p) = 0.0_rp
                            column(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax,:,:) &
                                & = (0.0_rp, 0.0_rp)

                        end do
                    end do
                    call rham%reset_current_energy()

                end do
            end do
        end do
        close(id_scratch)

        write(id, '(A, G0.6, A)') 'TDirectBendInversePrec: matrices &
            &evaluated in ', tock(time), ' seconds'

        deallocate(vector, column)

    end subroutine opt_evaluate_matrices


    ! calculate LU decomposition with partial pivoting of individual blocks
    !  using LAPACK routine zgetrf
    !  PK = LU, where permutation matrix is represented by vector of
    !  row swaps ipiv
    subroutine lu_decomp(self)
        class(TDirectBendInversePrec), intent(inout) :: self
        real(rp) :: time
        integer :: id, n, is, it, info

        time = tick()
        id = self%print_unit_id

     !   if (allocated(self%lu)) deallocate(self%lu)
     !   allocate(self%lu, mold=self%matrices)
 
        if (allocated(self%ipiv)) deallocate(self%ipiv)
        n = size(self%matrices, 1)
        allocate(self%ipiv(n, 0:self%ns-1, 0:self%nt-1))

        write(id, '(A)') 'TDirectBendInversePrec: Calculating LU decompositions...'
        do it = 0, self%nt - 1
            do is = 0, self%ns - 1
               
                !self%lu(:,:,is,it) = self%matrices(:,:,is,it)
                call zgetrf(n, n, self%matrices(:,:,is,it), n, self%ipiv(:,is,it), &
                    & info)
                if (info /= 0) write(id, *) 'lu_decomp: is = ', is, 'it = ', &
                    & it, 'zgetrf info = ', info

            end do
        end do
        write(id, '(A, G0.6, A)') 'TDirectBendInversePrec: LU decompositions &
            &completed in ', tock(time), ' seconds'

    end subroutine lu_decomp

    ! apply the preconditioner K on a full wave function psi_in by solving
    !  K|psi> = |psi_in> using LAPACK routine zgetrs
    ! 1) extract bend-discrete block of psi_in for ns, nt and
    !     transform it to one-dim array
    ! 2) solve linear system
    ! 3) transform the solution vector to multi-dim psi
    subroutine apply_prec(self, psi_in, psi)
        class(TDirectBendInversePrec), intent(in) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: x(:)
        integer :: id, n, is, it, info

        id = self%print_unit_id

        n = size(self%matrices, 1)
        allocate(x(n))
        psi = (0.0_rp, 0.0_rp)

        !write(id, *) 'TDirectBendInversePrec: Applying preconditioner...'
        do it = 0, self%nt - 1
            do is = 0, self%ns - 1

                call transform_multi_dim_bend_psi_to_one_dim(&
                    & psi_in(is,it,:,:,:), x)
    
                call zgetrs('N', n, 1, self%matrices(:,:,is,it), n, &
                    & self%ipiv(:,is,it), x, n, info)

                if (info /= 0) write(id, *) 'apply_prec: is = ', is, 'it = ', &
                    & it, 'zgetrs info = ', info

                call transform_one_dim_bend_psi_to_multi_dim(x, &
                    & psi(is,it,:,:,:))
            end do
        end do

        deallocate(x)
                
    end subroutine apply_prec

    ! the preconditioner K = K1*K2 = LU
    ! apply the preconditioner K1 on a full wave function psi_in by solving
    !  triangular K1|psi> = |psi_in> using LAPACK routine ztrtrs
    ! note that PK = LU where P is permutation matrix represented by 
    !  vector of row swaps ipiv (LAPACK routine zlaswp)
    ! applying the left preconditioner K1 = L is equivalent to solving
    !    Lz = Pc, where Pc is rhs vector c with swapped rows
    ! 1) extract bend-discrete block of psi_in for ns, nt and
    !     transform it to one-dim array
    ! 2) swap rows of psi_in
    ! 3) solve linear system
    ! 4) transform the solution vector to multi-dim psi
    subroutine apply_L_prec(self, psi_in, psi)
        class(TDirectBendInversePrec), intent(in) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: x(:)
        integer :: id, n, is, it, info

        id = self%print_unit_id

        n = size(self%matrices, 1)
        allocate(x(n))
        psi = (0.0_rp, 0.0_rp)

        !write(id, *) 'TDirectBendInversePrec: Applying L preconditioner...'
        do it = 0, self%nt - 1
            do is = 0, self%ns - 1

                call transform_multi_dim_bend_psi_to_one_dim(&
                    & psi_in(is,it,:,:,:), x)

                call zlaswp(1, x, n, 1, n, self%ipiv(:,is,it), 1)
                call ztrtrs('L', 'N', 'U', n, 1, self%matrices(:,:,is,it), &
                    & n, x, n, info)
    
                if (info /= 0) write(id, *) 'apply_L_prec: is = ', is, 'it = ', &
                    & it, 'ztrtrs info = ', info

                call transform_one_dim_bend_psi_to_multi_dim(x, &
                    & psi(is,it,:,:,:))
            end do
        end do

        deallocate(x)
                
    end subroutine apply_L_prec


end module preconditioning

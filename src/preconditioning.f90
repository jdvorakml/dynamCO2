module preconditioning

    use envir
    use basis
    use model_params
    use hamiltonian
    implicit none

    private 
    public :: TDirectBendInversePrec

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
        ! size of bend block
        integer :: n
        type(TModel), private :: model_params
        type(TBasisMask) :: basis_mask
        complex(rp), allocatable :: matrices(:,:,:,:)
        complex(rp), allocatable :: lu(:,:,:,:)
        integer, allocatable :: ipiv(:,:,:)

        contains
            procedure, pass :: init => init_direct_bend_inverse_prec
            procedure, pass :: evaluate_matrices
            procedure, pass :: lu_decomp
            procedure, pass :: apply_prec

    end type TDirectBendInversePrec


    contains

    ! initialize instance of TDirectBendInversePrec
    ! ns = number of symmetric stretch basis states
    ! nt = number of asymmetric stretch basis states
    ! nb = number of bending basis states
    ! model_params - all necessary model parameters for dynamics
    ! print_unit_id - output unit, optional, default is stdout 
    subroutine init_direct_bend_inverse_prec(self, ns, nt, nb, model, &
            & basis_mask, print_unit_id) 
        class(TDirectBendInversePrec), intent(inout) :: self
        integer, intent(in) :: ns, nt, nb
        type(TModel), intent(in) :: model
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        self%ns = ns
        self%nt = nt
        self%nb = nb

        self%model_params = model

        if (present(basis_mask)) then
            self%basis_mask = basis_mask
        else
            self%basis_mask%use_mask = .false.
        end if

        if (present(print_unit_id)) self%print_unit_id = print_unit_id

        id = self%print_unit_id

        write(id, '(A)') repeat('=', 79)
        write(id, '(A)') 'Initializing Direct Bend Inverse Preconditioner'
        write(id, '(A)') repeat('=', 79)

        write(id, '(A)') 'Setting basis size...'
        write(id, '(A, I0)') 'ns_size = ', self%ns
        write(id, '(A, I0)') 'nt_size = ', self%nt
        write(id, '(A, I0)') 'nb_size = ', self%nb
        write(id, '(A, I0)') 'nd_size = ', self%nd
        write(id, '(A, I0)') 'lb_max = ', self%lb_max

        write(id, '(A)') repeat('#', 79)

    end subroutine init_direct_bend_inverse_prec


    subroutine evaluate_matrices(self, total_energy)
        class(TDirectBendInversePrec), intent(inout) :: self
        real(rp), intent(in) :: total_energy
        type(THamiltonian) :: ham
        complex(rp), allocatable :: vector(:,:,:,:,:)
        complex(rp), allocatable :: column(:,:,:,:,:)
        integer :: n, id, ic, ir, is, it, p, q, ib, jb, lb, kb, k, j

        id = self%print_unit_id

        if (allocated(self%matrices)) deallocate(self%matrices)
        n = self%nd * get_number_of_bend_states(self%nb-1)
        self%n = n
        write(id, '(A)') 'Allocating matrices...'
        allocate(self%matrices(n, n, 0:self%ns-1, 0:self%nt-1))

        self%matrices = (0.0_rp, 0.0_rp)

        allocate(vector(0:self%ns-1, 0:self%nt-1, 0:self%nb-1, -2:2, 1:3))
        allocate(column, mold=vector)

        vector = (0.0_rp, 0.0_rp)
        column = (0.0_rp, 0.0_rp)

        call ham%init(self%ns, self%nt, self%nb, self%model_params, &
            & print_unit_id=self%print_unit_id)

        write(id, '(A)') 'Evaluating matrices...'
        do it = 0, self%nt - 1
            do is = 0, self%ns- 1
                ic = 1 
                write(id, '(A, I0, A, I0)') 'evaluating for is = ', is, &
                    & ', it = ', it
                do p = 1, 3
                    do jb = 0, self%nb- 1
                        k = lval(jb)
                        do kb = -k, k, 2
                            vector = (0.0_rp, 0.0_rp)
                            vector(is, it, jb, kb, p) = 1.0_rp

                            call ham%apply_op(vector, column, total_energy)

                            ir = 1
                            do q = 1, 3
                                do ib = 0, self%nb - 1
                                    j = lval(ib)
                                    do lb = -j, j, 2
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
        write(id, '(A)') '...done evaluating matrices'

        deallocate(vector, column)

    end subroutine evaluate_matrices


    subroutine lu_decomp(self)
        class(TDirectBendInversePrec), intent(inout) :: self
        integer :: id, n, is, it, info

        id = self%print_unit_id

        if (allocated(self%lu)) deallocate(self%lu)
        allocate(self%lu, mold=self%matrices)
 
        if (allocated(self%ipiv)) deallocate(self%ipiv)
        n = size(self%matrices, 1)
        allocate(self%ipiv(n, 0:self%ns-1, 0:self%nt-1))

        write(id, *) 'Calculating LU decompositions...'
        do it = 0, self%nt - 1
            do is = 0, self%ns - 1
               
                self%lu(:,:,is,it) = self%matrices(:,:,is,it)
                call zgetrf(n, n, self%lu(:,:,is,it), n, self%ipiv(:,is,it), &
                    & info)
                if (info /= 0) write(id, *) 'lu_decomp: is = ', is, 'it = ', &
                    & it, 'zgetrf info = ', info

            end do
        end do
        write(id, *) '...done'

    end subroutine lu_decomp


    ! solve Pz = c
    ! c = psi_in
    ! z = psi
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

        write(id, *) 'Applying preconditioner...'
        do it = 0, self%nt - 1
            do is = 0, self%ns - 1

                call transform_multi_dim_bend_psi_to_one_dim(&
                    & psi_in(is,it,:,:,:), x)
    
                call zgetrs('N', n, 1, self%lu(:,:,is,it), n, &
                    & self%ipiv(:,is,it), x, n, info)

                call transform_one_dim_bend_psi_to_multi_dim(x, &
                    & psi(is,it,:,:,:))

                if (info /= 0) write(id, *) 'apply_prec: is = ', is, 'it = ', &
                    & it, 'zgetrs info = ', info

            end do
        end do
        write(id, *) '...done'


        deallocate(x)

                
    end subroutine apply_prec


end module preconditioning

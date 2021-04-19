module config_def

    ! =========================================================================
    ! Configuration file class
    ! =========================================================================

    use envir
    implicit none

    type :: TConfig
        ! minimal initial electron energy
        real(rp) :: ele_in_min = 0.1_rp
        ! maximum initial electron energy
        real(rp) :: ele_in_max = 1.0_rp
        ! number of initial electron energies
        integer :: ele_in_n = 2
        ! number of symmetric stretch basis functions
        integer :: ns = 30
        ! number of asymmetric stretch basis functions
        integer :: nt = 20
        ! number of bending basis functions
        integer :: nb = 60
        ! reduce basis
        logical :: reduce_basis = .false.
        ! path to directory with model parameters
        character(200) :: model_dir_path = '../models'
        ! model name
        character(200) :: model_name = 'model1'
        ! model variant
        character(200) :: model_variant = 'full'
        ! symmetry of incoming electron
        ! options - 'p+', 's', 'p-', 'pz', 'p', 'all'
        character(3) :: sym = 'all'
        ! iterative method
        character(80) :: iter_method = 'cocg'
        ! use DirectBendInverse preconditioning
        logical :: use_dbi_prec= .false.
        ! stopping tolerance of iteration method
        ! stop when ||r||/||b|| < tol
        real(rp) :: tol = 1.0e-6_rp
        ! maximum number of iterations for iteration method
        integer :: niter_max = 100 * 1000
        ! print additional info about iteration process
        logical :: info = .true.
        ! save wave function to file
        logical :: save_wf = .true.
        ! output directory 
        character(300) :: output_dir = 'results'
        ! main directory wrt fortran exe
        character(300) :: calc_dir = '.'

        contains
            procedure, pass :: save_config
            procedure, pass :: load_config

    end type TConfig


    contains

    ! save configuration to file named filename
    subroutine save_config(self, filename)
        class(TConfig), intent(in) :: self
        character(*), optional, intent(in) :: filename
        character(300) :: my_filename
        integer :: id

        if (present(filename)) then
            my_filename = trim(filename)
        else
            my_filename = 'default_config.dt'
        end if

        print '(3A)', 'TConfig: saving configuration to &
            &file "', trim(my_filename), '"'

        open(newunit=id, file=my_filename)
        write(id, '(2A)') '#', repeat('=', 70)
        write(id, '(A)') '# Configuration file - Vibrational&
            & Excitations of CO2'
        write(id, '(2A)') '#', repeat('=', 70)
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Grid of initial electron energies'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# minimal initial energy (in eV):'
        write(id, '(G0.8)') self%ele_in_min
        write(id, '(A)') '# maximum initial energy (in eV):'
        write(id, '(G0.8)') self%ele_in_max
        write(id, '(A)') '# number of initial energies:'
        write(id, '(I0)') self%ele_in_n

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Model'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# path to directory with model parameters:'
        write(id, '(A)') trim(self%model_dir_path)
        write(id, '(A)') '# model name:'
        write(id, '(A)') trim(self%model_name)
        write(id, '(A)') '# model variant:'
        write(id, '(A)') trim(self%model_variant)
        write(id, '(A)') '# Basis'
        write(id, '(A)') '# number of symmetric stretch basis functions (ns):'
        write(id, '(I0)') self%ns
        write(id, '(A)') '# number of asymmetric stretch basis functions (nt):'
        write(id, '(I0)') self%nt
        write(id, '(A)') '# number of bending basis functions (nb):'
        write(id, '(I0)') self%nb
        write(id, '(A)') '# reduce basis by omitting high mixed states (T or F):'
        write(id, '(L)') self%reduce_basis
        write(id, '(A)') '# symmetry of the incoming electron &
            &(p+, s, p-, pz, p, sp, all):'
        write(id, '(A)') self%sym

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Iterations'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# iterative method (cocg, cocr, bicg, bicgstab):'
        write(id, '(A)') trim(self%iter_method)
        write(id, '(A)') '# use DirectBendInverse preconditioning (T or F):'
        write(id, '(l)') self%use_dbi_prec
        write(id, '(A)') '# tolerance:'
        write(id, '(G0.8)') self%tol
        write(id, '(A)') '# maximum number of iterations:'
        write(id, '(I0)') self%niter_max
        write(id, '(A)') '# print info about iterations (T or F):'
        write(id, '(L)') self%info

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Files and directories'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# save wave function (T or F):'
        write(id, '(L)') self%save_wf
        write(id, '(A)') '# directory where run directory is created by &
            &python script:'
        write(id, '(A)') trim(self%output_dir)
        write(id, '(2A)') '#', repeat('#', 70)

        close(id)

    end subroutine save_config

    ! load configuration from file named filename
    subroutine load_config(self, filename)
        class(TConfig), intent(inout) :: self
        character(*), intent(in) :: filename
        character(300) :: c
        integer :: id, i

        print '(3A)', 'TConfig: loading configuration from &
            &file "', trim(filename), '"'

        open(newunit=id, file=filename)
        ! read grid
        do i = 1, 7
            read(id, *) c
        end do
        read(id, *) self%ele_in_min
        read(id, *)
        read(id, *) self%ele_in_max
        read(id, *)
        read(id, *) self%ele_in_n
        ! read model
        do i = 1, 4
            read(id, *) c
        end do
        read(id, '(A)') self%model_dir_path
        read(id, *)
        read(id, '(A)') self%model_name
        read(id, *)
        read(id, '(A)') self%model_variant
        read(id, *)
        read(id, *)
        read(id, *) self%ns
        read(id, *)
        read(id, *) self%nt
        read(id, *)
        read(id, *) self%nb
        read(id, *)
        read(id, *) self%reduce_basis
        read(id, *)
        read(id, '(A)') self%sym
        ! read iterations settings
        do i = 1, 4
            read(id, *) c
        end do
        read(id, *) c
        self%iter_method = trim(c)
        read(id, *) c
        read(id, *) self%use_dbi_prec
        read(id, *) c
        read(id, *) self%tol
        read(id, *) c
        read(id, *) self%niter_max
        read(id, *) c
        read(id, *) self%info
        ! read files & dirs
        do i = 1, 4
            read(id, *) c
        end do
        read(id, *) self%save_wf
        read(id, *) c
        read(id, '(A)') c
        self%output_dir = trim(c)
        read(id, *) c
       
        close(id)

    end subroutine load_config

end module config_def

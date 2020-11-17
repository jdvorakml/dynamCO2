module config_def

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
        ! model type
        character(80) :: model_type = 'full'
        ! symmetry of incoming electron
        ! options - 'p+', 's', 'p-', 'pz', 'p', 'all'
        character(3) :: sym = 'all'
        ! stopping tolerance of iteration method
        ! stop when ||r||/||b|| < tol
        real(rp) :: tol = 1.0e-6_rp
        ! maximum number of iterations for iteration method
        integer :: niter_max = 100 * 1000
        ! print additional info about iteration process
        logical :: info = .true.
        ! save wave function to file
        logical :: save_wf = .true.
        ! name of directory where wave function is saved
        ! it has to exist!
        character(80) :: wf_dirname = '.'
        ! name of the wave function file
        ! if wf_filename = '-1', then create file name that contains
        !  initial electron energy and symmetry
        character(80) :: wf_filename = '-1'
        ! name of directory where T-matrix is saved
        character(80) :: tmat_dirname = '.'
        ! name of the T-matrix file
        ! if tmat_filename = '-1', then create file name that contains
        !  initial electron energy
        character(80) :: tmat_filename = '-1'

        contains
            procedure, pass :: save_config
            procedure, pass :: load_config

    end type TConfig


    contains

    subroutine save_config(self, filename)
        class(TConfig), intent(in) :: self
        character(*), optional, intent(in) :: filename
        character(200) :: my_filename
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
        write(id, '(G0.8)') self%ele_in_n

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Model'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# model type:'
        write(id, '(A)') trim(self%model_type)
        write(id, '(A)') '# Basis'
        write(id, '(A)') '# number of symmetric stretch basis functions:'
        write(id, '(I0)') self%ns
        write(id, '(A)') '# number of asymmetric stretch basis functions:'
        write(id, '(I0)') self%nt
        write(id, '(A)') '# number of bending basis functions:'
        write(id, '(I0)') self%nb
        write(id, '(A)') '# symmetry of the incoming electron &
            &( p+, s, p-, pz, p, all):'
        write(id, '(A)') self%sym

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Iterations'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# tolerance:'
        write(id, '(G0.8)') self%tol
        write(id, '(A)') '# maximum number of iterations:'
        write(id, '(I0)') self%niter_max
        write(id, '(A)') '# print info about iterations:'
        write(id, '(L)') self%info

        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Files and directories'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# save wave function:'
        write(id, '(L)') self%save_wf
        write(id, '(A)') '# wave function directory:'
        write(id, '(A)') trim(self%wf_dirname)
        write(id, '(A)') '# wave function file name (if -1,&
            & generate filename):'
        write(id, '(A)') trim(self%wf_filename)
        write(id, '(A)') '# T-matrix directory:'
        write(id, '(A)') trim(self%tmat_dirname)
        write(id, '(A)') '# T-matrix file name (if -1, generate filename):'
        write(id, '(A)') trim(self%tmat_filename)
        write(id, '(2A)') '#', repeat('#', 70)

        close(id)

    end subroutine save_config


    subroutine load_config(self, filename)
        class(TConfig), intent(inout) :: self
        character(*), intent(in) :: filename
        character(200) :: c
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
        read(id, '(A)') self%model_type
        read(id, *)
        read(id, *)
        read(id, *) self%ns
        read(id, *)
        read(id, *) self%nt
        read(id, *)
        read(id, *) self%nb
        read(id, *)
        read(id, '(A)') self%sym
        ! read iterations settings
        do i = 1, 4
            read(id, *) c
        end do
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
        read(id, '(A)') self%wf_dirname
        read(id, *) c
        read(id, '(A)') self%wf_filename
        read(id, *) c
        read(id, '(A)') self%tmat_dirname
        read(id, *) c
        read(id, '(A)') self%tmat_filename
       
        close(id)

    end subroutine load_config


   ! subroutine get_dynam_settings(self, dynam_settings)
   !    class(TConfig), intent(in) :: self
   !    type(TDynamSettings), intent(out) :: dynam_settings

   !    dynam_settings%model_type = trim(self%model_type)
   !    dynam_settings%ns = self%ns
   !    dynam_settings%nt = self%nt
   !    dynam_settings%nb = self%nb
   !    dynam_settings%sym = trim(self%sym)
   !    dynam_settings%tol = self%tol
   !    dynam_settings%niter_max = self%niter_max
   !    dynam_settings%info = self%info
   !    dynam_settings%save_wf = self%save_wf
   !    dynam_settings%wf_dirname = trim(self%wf_dirname)
   !    dynam_settings%wf_filename = trim(self%wf_filename)
   !    dynam_settings%tmat_dirname = trim(self%tmat_dirname)
   !    dynam_settings%tmat_filename = trim(self%tmat_filename)

   ! end subroutine get_dynam_settings

end module config_def

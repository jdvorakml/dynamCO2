module fermi_tmats_config

    ! =========================================================================
    ! Configuration file class for calculating Fermi-coupled T-matrices
    ! =========================================================================

    use envir
    implicit none

    type :: TFermiTmatsConfig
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
        ! path to directory with model parameters
        character(200) :: model_dir_path = '../models'
        ! model name
        character(200) :: model_name = 'model1'
        ! model variant
        character(200) :: model_variant = 'full'
        ! output directory 
        character(300) :: output_dir = 'tmatrices'
        ! directory with wf files
        character(300) :: wf_dir = 'wfs'
        ! directory with polyad expansion coefs
        character(300) :: coefs_dir = 'coefs'

        contains
            procedure, pass :: save_config => fermi_save_config
            procedure, pass :: load_config => fermi_load_config

    end type TFermiTmatsConfig


    contains

    ! save configuration to file named filename
    subroutine fermi_save_config(self, filename)
        class(TFermiTmatsConfig), intent(in) :: self
        character(*), optional, intent(in) :: filename
        character(300) :: my_filename
        integer :: id

        if (present(filename)) then
            my_filename = trim(filename)
        else
            my_filename = 'default_fermi_config.dt'
        end if

        print '(3A)', 'TFermiTmatsConfig: saving configuration to &
            &file "', trim(my_filename), '"'

        open(newunit=id, file=my_filename)
        write(id, '(2A)') '#', repeat('=', 70)
        write(id, '(A)') '# Configuration file - Vibrational&
            & Excitations of CO2 - Fermi-coupled T-matrices'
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
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# Files and directories'
        write(id, '(2A)') '#', repeat('-', 70)
        write(id, '(A)') '# coefs directory:'
        write(id, '(A)') trim(self%coefs_dir)
        write(id, '(A)') '# wf directory:'
        write(id, '(A)') trim(self%wf_dir)
        write(id, '(A)') '# output directory:'
        write(id, '(A)') trim(self%output_dir)
        write(id, '(2A)') '#', repeat('#', 70)

        close(id)

    end subroutine fermi_save_config

    ! load configuration from file named filename
    subroutine fermi_load_config(self, filename)
        class(TFermiTmatsConfig), intent(inout) :: self
        character(*), intent(in) :: filename
        character(300) :: c
        integer :: id, i

        print '(3A)', 'TFermiTmatsConfig: loading configuration from &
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
        ! read files & dirs
        do i = 1, 4
            read(id, *) c
        end do
        read(id, '(A)') c
        self%coefs_dir = trim(c)
        read(id, *) c
        read(id, '(A)') c
        self%wf_dir = trim(c)
        read(id, *) c
         read(id, '(A)') c
        self%output_dir = trim(c)
        read(id, *) c
       
        close(id)

    end subroutine fermi_load_config

end module fermi_tmats_config

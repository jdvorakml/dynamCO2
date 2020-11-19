module calc

    use envir
    use config_def
    use dynam
    use omp_lib

    implicit none

    contains


    ! load configuration file
    subroutine init_run(config)
        type(TConfig), intent(out) :: config
        character(200) :: config_path, c
        integer :: n, i, stat

        ! parse command line argument
        n = command_argument_count()

        if (n < 1) then
            ! default path
            config_path = '../config.dt'
        else
            i = 1
            call get_command_argument(i, c, status=stat)
            config_path = trim(c)
        end if

        call config%load_config(config_path)

    end subroutine init_run


    subroutine run()
        type(TConfig) :: config
        type(TDynamSettings) :: settings
        real(rp) :: ele_in, emin, emax
        integer :: i, ne

        print *
        print *
        print '(A)', '+--------------------------------------+--------------------------------------+'
        print '(A)', '|         __       ____  ____          | Author: Jan Dvorak                   |'
        print '(A)', '|      __         |    ||    |         | Email: jan.dvorak@utf.mff.cuni.cz    |'
        print '(A)', '|     |__|   _|_  |     |    |         | Charles University,                  |'
        print '(A)', '|     |__     |   |     |    | __      | Faculty of Mathematics and Physics,  |'
        print '(A)', '|                 |____||____| __|     | Institute of Theoretical Physics     |'
        print '(A)', '|                             |__      | Prague, Czechia                      |'
        print '(A)', '+--------------------------------------+--------------------------------------+'
        print *
        print *

        print '(A)', 'Program dynamCO2:'
        call init_run(config)

        ! in eV
        emin = config%ele_in_min / phys_h0
        emax = config%ele_in_max / phys_h0
        ne = config%ele_in_n

        settings%model_type = trim(config%model_type)
        settings%ns = config%ns
        settings%nt = config%nt
        settings%nb = config%nb
        settings%sym = trim(config%sym)
        settings%tol = config%tol
        settings%niter_max = config%niter_max
        settings%info = config%info
        settings%save_wf = config%save_wf
        settings%wf_dirname = join_paths(trim(config%calc_dir), 'wf')
        settings%tmat_dirname = join_paths(trim(config%calc_dir), 'tmatrix')
       ! print *, 'wf dir = ', settings%wf_dirname
       ! print *, 'tmat dir = ', settings%tmat_dirname

        print *
        print '(A)', 'Calculating T-matrix of Vibrational Excitations'
        print '(A,G0.6,A)', '  minimal electron energy = ', emin * phys_h0, &
            & ' eV'
        print '(A,G0.6,A)', '  maximum electron energy = ', emax * phys_h0, & 
            & ' eV'
        print '(A, I0)', '  number of electron energies = ', ne
        print '(3A)', '  data saved to "', trim(config%calc_dir), '" directory'
        print *

        if (ne == 1) then
            call run_one_energy(emin, settings)
        else

            !$omp parallel default(none) private(i, ele_in) &
            !$omp& firstprivate(emin, emax, ne, settings)
            !$omp do schedule(guided)
            do i = 1, ne
                ele_in = emin + (i - 1) * (emax - emin) / (ne - 1)
                call run_one_energy(ele_in, settings)
            end do
            !$omp end do
            !$omp end parallel
        end if

        print '(A)', '+-----------------------------------------------------------------------------+'
        print '(A)', '|                                     END                                     |'
        print '(A)', '+-----------------------------------------------------------------------------+'

    end subroutine run

end module calc

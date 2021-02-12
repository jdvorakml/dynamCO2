module calc

    ! =========================================================================
    ! Calculation
    ! =========================================================================
    ! assemble the program
    ! 1) initiate run by reading configuration file
    ! 2) loop over initial electron energies - parallel
    ! #########################################################################

    use envir
    use config_def
    use dynam
    use omp_lib

    implicit none

    contains

    ! parse command line arguments
    ! 1) argument = --get_config
    !   default configuration is save to file "config.dt" and the program ends
    ! 2) no argument
    !  use default config path, i.e. config.dt (wrt the run directory)
    ! 3) some argument (other than --get_config) 
    !  path to configuration file

    ! in cases 2) & 3), load configuration
    ! output dirs:
    ! try to find python script create_dirs.py in the run dir
    ! if exists, then run it to create dirs, else expect that
    !  dirs exist
    subroutine init_run(config)
        type(TConfig), intent(out) :: config
        character(200) :: config_path, c
        integer :: n, i, stat
        logical :: config_exist, py_exist

        ! parse command line argument
        n = command_argument_count()

        if (n < 1) then
            ! default path
            config_path = 'config.dt'
        else
            i = 1
            call get_command_argument(i, c, status=stat)

            ! just save config and terminate the program
            if (trim(c) == '--get_config') then
                call config%save_config('default_config.dt')
                stop
            ! assume the argument is path to the config file
            else
                config_path = trim(c)
            end if
        end if

        inquire(file=config_path, exist=config_exist)
        if (config_exist) then

            ! find out whether create_dirs.py exists in the run dir
            ! if so, run the script to create dirs
            ! if not, expect that dirs output_dir/tmatrix and output_dir/wf
            !  exist
            inquire(file='create_dirs.py', exist=py_exist)
            if (py_exist) then
                print '(A)', 'Python script "create_dirs.py" has been&
                    & found in the run directory.'

                c = 'python3 create_dirs.py -r -f ' // trim(config_path)
                call execute_command_line(trim(c))
            else
                print '(A)', 'Python script "create_dirs.py" has NOT been&
                    & found in the run directory.'
            end if

            call config%load_config(config_path)

            if (.not. py_exist) then
                config%calc_dir = config%output_dir

                print '(A)', 'Expecting that directories below exist&
                    & (output_dir is given in the configuration file)'
                print '(A)', '  "$RUN_DIR/output_dir/tmatrix"'
                print '(A)', '  "$RUN_DIR/output_dir/wf" &
                    & (if save_wf is T)'
            end if

        else
            print '(A)', 'Configuration file does not exist!'
            print '(A)', 'Provide path to the file as cmd line argument.'
            print '(A)', 'STOP'
            STOP
        end if

    end subroutine init_run


    ! solve dynamics for electron energies given in config
    ! parallel run for electron energies using OpenMP
    subroutine run()
        type(TConfig) :: config
        type(TDynamSettings) :: settings
        real(rp) :: ele_in, emin, emax, elapsed_time
        integer :: i, ne, id, thread_id, nthreads
        character(8) :: date
        character(10) :: time 
        character(5) :: zone 
        character(200) :: logfile, cthread

        elapsed_time = tick()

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

        call date_and_time(date, time, zone)
        print '(2A)', '  Date = ', date
        print '(2A)', '  Time = ', time
        print '(2A)', '  Zone = ', zone
        print *

        call init_run(config)

        ! in eV
        emin = config%ele_in_min / phys_h0
        emax = config%ele_in_max / phys_h0
        ne = config%ele_in_n

        ! set settings of dynamics
        settings%model_name = trim(config%model_name)
        settings%model_variant = trim(config%model_variant)
        settings%ns = config%ns
        settings%nt = config%nt
        settings%nb = config%nb
        settings%reduce_basis = config%reduce_basis
        settings%sym = trim(config%sym)
        settings%iter_method = config%iter_method
        settings%use_dbi_prec = config%use_dbi_prec
        settings%tol = config%tol
        settings%niter_max = config%niter_max
        settings%info = config%info
        settings%save_wf = config%save_wf
        settings%wf_dirname = join_paths(trim(config%calc_dir), 'wf')
        settings%tmat_dirname = join_paths(trim(config%calc_dir), 'tmatrix')

        print *
        print '(A)', 'Calculating T-matrix of Vibrational Excitations'
        print '(A,G0.6,A)', '  minimal electron energy = ', emin * phys_h0, &
            & ' eV'
        print '(A,G0.6,A)', '  maximum electron energy = ', emax * phys_h0, & 
            & ' eV'
        print '(A, I0)', '  number of electron energies = ', ne
        print '(3A)', '  data saved to "', trim(config%calc_dir), '"'
        print *
        
        flush(stdout_unit)

        thread_id = 0
        nthreads = 1

        ! parallelization over initial electron energies
        !$omp parallel default(none) &
        !$omp & private(i, ele_in, cthread, logfile, id) &
        !$omp & firstprivate(emin, emax, ne, settings, nthreads, thread_id) &
        !$omp & shared(config)

        ! get number of threads
        !$ nthreads = omp_get_num_threads()
        ! get thread id
        !$ thread_id = omp_get_thread_num()

        !$omp single
        print '(A, I0)', 'NUMBER OF THREADS = ', nthreads
        print *
        print '(A)', 'Creating logfiles:'
        !$omp end single

        ! create logfiles for each thread
        write(cthread, '(I0)') thread_id
        logfile = 'log_thread' // trim(cthread) // '.txt'
        logfile = join_paths(trim(config%calc_dir), logfile)
        print '(2A)', '  ', trim(logfile)

        open(newunit=id, file=logfile)
        settings%print_unit_id = id

        !$omp barrier
        !$omp single
        print *
        !$omp end single

        !$omp do schedule(dynamic, 1)
        do i = 1, ne

            if (ne == 1) then
                ele_in = emin
            else
                ele_in = emin + (i - 1) * (emax - emin) / (ne - 1)
            end if
          
            print *
            print '(A, I0, A, I0, A, I0, A, G0.4, A)', 'THREAD ', thread_id, &
                & ': RUNNING [', i, '/', ne, '] ele_in = ', ele_in * phys_h0, ' eV'
            print *
            flush(stdout_unit)
            call run_one_energy(ele_in, settings)

        end do
        !$omp end do

        close(id)
        !$omp end parallel
        
        print *
        print '(A, G0.6, A)', 'TOTAL ELAPSED TIME = ', tock(elapsed_time), ' s'
        print *

        print '(A)', '+-----------------------------------------------------------------------------+'
        print '(A)', '|                                     END                                     |'
        print '(A)', '+-----------------------------------------------------------------------------+'

    end subroutine run

end module calc

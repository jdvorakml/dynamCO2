program main_fermi_tmats

    use envir
    use fermi_tmats
    use fermi_tmats_config

    implicit none

    call run()

    contains

    ! parse command line arguments
    ! 1) argument = --get_config
    !   default configuration is save to file "config.dt" and the program ends
    ! 2) no argument
    !  use default config path, i.e. config.dt (wrt the run directory)
    ! 3) some argument (other than --get_config) 
    !  path to configuration file

    ! in cases 2) & 3), load configuration
    subroutine init_run(config)
        type(TFermiTmatsConfig), intent(out) :: config
        character(200) :: config_path, c
        integer :: n, i, stat
        logical :: config_exist

        ! parse command line argument
        n = command_argument_count()

        if (n < 1) then
            ! default path
            config_path = 'fermi_config.dt'
        else
            i = 1
            call get_command_argument(i, c, status=stat)

            ! just save config and terminate the program
            if (trim(c) == '--get_config') then
                call config%save_config('default_fermi_config.dt')
                stop
            ! assume the argument is path to the config file
            else
                config_path = trim(c)
            end if
        end if

        inquire(file=config_path, exist=config_exist)
        if (config_exist) then

            call config%load_config(config_path)

        else
            print '(A)', 'Configuration file does not exist!'
            print '(A)', 'Provide path to the file as cmd line argument.'
            print '(A)', 'STOP'
            STOP
        end if

    end subroutine init_run


    subroutine run()
        type(TFermiTmatsConfig) :: config

        call init_run(config)
        call calc_fermi_tmatrices(config)

    end subroutine run


 

end program main_fermi_tmats

module calc

    use envir
    use config_def
    use dynam

    implicit none

    contains

    subroutine run()
        character(200) :: configfile
        type(TConfig) :: config
        type(TDynamSettings) :: settings
        real(rp) :: ele_in, emin, emax
        integer :: i, ne

    
        print '(A)', '  ____  ____      ' 
        print '(A)', ' |    ||    |     '
        print '(A)', ' |     |    |     '
        print '(A)', ' |     |    | __  '
        print '(A)', ' |____||____| __| '
        print '(A)', '             |__  ' 

        print *

        print '(A)', '+------------------------------+'     
        print '(A)', '|     __       ____  ____      |' 
        print '(A)', '|  __         |    ||    |     |'
        print '(A)', '| |__|   _|_  |     |    |     |'
        print '(A)', '| |__     |   |     |    | __  |'
        print '(A)', '|             |____||____| __| |'
        print '(A)', '|                         |__  |' 
        print '(A)', '+------------------------------+'

        print *



        configfile = '../config.dt'
        call config%load_config(configfile)

        stop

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
        settings%wf_dirname = trim(config%wf_dirname)
        settings%tmat_dirname = trim(config%tmat_dirname)

        if (ne == 1) then
            call run_one_energy(emin, settings)
        else

            do i = 1, ne
                ele_in = emin + (i - 1) * (emax - emin) / (ne - 1)
                call run_one_energy(ele_in, settings)
            end do
        end if

    end subroutine run

end module calc

program main

    ! =========================================================================
    ! How to run program dynamCO2_exe
    ! =========================================================================
    ! 1) to get default configuration file (config.dt), run 
    !       ./dynamCO2_exe --get_config
    ! 2) set options in the config file
    ! 3) set number of threads to be used by OpenMP
    !       export OMP_NUM_THREADS=4
    ! 4) set unlimited stack size
    !       ulimit -s unlimited
    ! 5) run the program
    !    5a) if python script create_dirs.py is in the run dir, then run the
    !         program, path to config file is given as cmd line argument (default
    !         path is config.dt in run dir)
    !           ./dynamCO2_exe configfile.dt
    !        - python script is called and ouput directories are created
    !     
    !    5b) there is no create_dirs.py script
    !        - manually create directories (output_dir is given in config file)
    !           output_dir/tmatrix
    !           output_dir/wf    (if save_wf is T)
    !        - run the program
    !           ./dynamCO2_exe configfile.dt
    ! #########################################################################

    use calc

    implicit none

    call run()

end program main

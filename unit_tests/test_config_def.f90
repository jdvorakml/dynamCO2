module test_config_def

    use envir
    use config_def
    use zofu
    implicit none

    contains

    subroutine test_save_load_TConfig(test)
        class(unit_test_type), intent(inout) :: test
        type(TConfig) :: config, config2
        real(rp) :: tol

        tol = 1e-14_rp

        config%ele_in_min = 0.5_rp
        config%ele_in_max = 3.5_rp
        config%ele_in_n = 1000
        config%model_type = 'freeze_asym'
        config%ns = 50
        config%nt = 30
        config%nb = 100
        config%sym = 'pz'
        config%tol = 1.0e-8_rp
        config%niter_max = 1000
        config%info = .false.
        config%save_wf = .false.
        config%wf_dirname = '/home/wf'
        config%wf_filename = 'psi.dt'
        config%tmat_dirname = '/home/tmat'
        config%tmat_filename = 'tmatrix.dt'

        call config%save_config('tmp_config_generated_by_unit_test.dt')

        call config2%load_config('tmp_config_generated_by_unit_test.dt')

        call test%assert(config%ele_in_min, config2%ele_in_min, tol=tol)
        call test%assert(config%ele_in_max, config2%ele_in_max, tol=tol)
        call test%assert(config%ele_in_n, config2%ele_in_n)
        call test%assert(config%model_type, config2%model_type)
        call test%assert(config%ns, config2%ns)
        call test%assert(config%nt, config2%nt)
        call test%assert(config%nb, config2%nb)
        call test%assert(config%sym, config2%sym)
        call test%assert(config%tol, config2%tol, tol=tol)
        call test%assert(config%niter_max, config2%niter_max)
        call test%assert(config%info, config2%info)
        call test%assert(config%save_wf, config2%save_wf)
        call test%assert(config%wf_dirname, config2%wf_dirname)
        call test%assert(config%wf_filename, config2%wf_filename)
        call test%assert(config%tmat_dirname, config2%tmat_dirname)
        call test%assert(config%tmat_filename, config2%tmat_filename)

    end subroutine test_save_load_TConfig

end module test_config_def

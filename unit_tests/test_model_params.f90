module test_model_params

    use envir
    use model_params
    use zofu
    implicit none

    contains

    subroutine test_init_parse_one_config_line(test)
        class(unit_test_type), intent(inout) :: test
        type(TAllParams) :: params, params_old

        call load_model_parameters_from_config('model1', params)
        call params%print
        call print_hd_params(params%hd_params)

        !call init_parameters_of_model1(params_old)
        !call params_old%print

    end subroutine test_init_parse_one_config_line

    
end module test_model_params

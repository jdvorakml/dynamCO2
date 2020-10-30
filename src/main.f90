program main

    use envir
    use model_params

    implicit none

    type(THdParams) :: hd_params
    type(TVdeParams) :: vde_params

    call init_hd_params(hd_params)
    call print_hd_params(hd_params)

    call init_vde_params(vde_params)
    call print_vde_params(vde_params)


end program main

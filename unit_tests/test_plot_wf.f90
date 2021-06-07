module test_plot_wf

    use envir
    use plot_wf
    use zofu
    implicit none

    contains

    subroutine test_calc(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: s1_min, s1_max, s2_min, s2_max
        integer :: ns1, ns2
        character(300) :: wf_file, output_dir, model, variant

        model = 'model3'
        variant = 'full'

        s1_min = -1.0_rp !-1.0_rp  
        s1_max = 1.0_rp  
        ns1 = 1000
        s2_min = 0.0_rp !-0.05_rp  
        s2_max = 2.4_rp  
        ns2 = 1

        wf_file = '/home/jdvor/projects/CO2/results/model3/full/wf/wf.ei3.5025eV.sym_all.dt'
        !output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/data/psi_d_components/sym_grid'
        output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/tmp3'

        !call calc_vdePsi_on_sym_bend_grid(s1_min, s1_max, ns1, s2_min, s2_max, &
        !    & ns2, wf_file, output_dir)

        call calc_Psi_d_components_on_sym_bend_grid(model, variant, &
            & s1_min, s1_max, ns1, s2_min, s2_max, ns2, wf_file, output_dir)


    end subroutine test_calc

end module test_plot_wf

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
        character(300) :: wf_file, output_dir

        s1_min = -0.0_rp  
        s1_max = 0.1_rp  
        ns1 = 200
        s2_min = 0.0_rp  
        s2_max = 0.8_rp  
        ns2 = 200

        wf_file = '/home/jdvor/projects/CO2/results/model3/full/wf/wf.ei3.5025eV.sym_all.dt'
        output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/raw_wfs'

        call calc_vdePsi_on_sym_bend_grid(s1_min, s1_max, ns1, s2_min, s2_max, &
            & ns2, wf_file, output_dir)


    end subroutine test_calc

end module test_plot_wf

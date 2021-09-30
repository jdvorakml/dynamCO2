module test_plot_wf

    use envir
    use plot_wf
    use zofu
    implicit none

    contains

!    subroutine test_calc(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp) :: s1_min, s1_max, s2_min, s2_max
!        integer :: ns1, ns2, i
!        character(300) :: wf_file, output_dir, model, variant, wf_dir
!        character(6) :: energies(18)
!
!        model = 'model3'
!        variant = 'full'
!
!        s1_min = -1.0_rp !-1.0_rp  
!        s1_max = 1.0_rp  
!        ns1 = 1000
!        s2_min = 0.0_rp !-0.05_rp  
!        s2_max = 2.4_rp  
!        ns2 = 1
!
!        wf_file = '/home/jdvor/projects/CO2/results/model3/full/wf/wf.ei3.5025eV.sym_all.dt'
!        !output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/data/psi_d_components/sym_grid'
!        output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/tmp3'
!
!        !call calc_vdePsi_on_sym_bend_grid(s1_min, s1_max, ns1, s2_min, s2_max, &
!        !    & ns2, wf_file, output_dir)
!
!        !call calc_Psi_d_components_on_sym_bend_grid(model, variant, &
!        !    & s1_min, s1_max, ns1, s2_min, s2_max, ns2, wf_file, output_dir)
!
!        energies = ['2.3010', '3.0000', '3.5025', '4.1010', '4.6970', '5.0000',&
!            & '0.2012', '0.4995', '0.7998', '1.1003', '1.4010', '1.6992', & 
!            & '2.0000', '2.5987', '2.8997', '3.2010', '3.7990', '4.4040']
!
!        wf_dir = '/home/jdvor/projects/CO2/results/' // trim(model)
!        wf_dir = trim(wf_dir) // '/' // trim(variant) // '/wf/'
!        output_dir = '/home/jdvor/projects/CO2/postprocessing/scripts/data/comparison_with_1d_sym_dynam/'
!        output_dir = trim(output_dir) // 'full_psi_'
!
!        do i = 1, 18
!            wf_file = trim(wf_dir) // 'wf.ei' // trim(energies(i)) 
!            wf_file = trim(wf_file) // 'eV.sym_all.dt'
!            print *, wf_file
!            call calc_Psi_d_components_on_sym_bend_grid(model, variant, &
!                & s1_min, s1_max, ns1, s2_min, s2_max, ns2, wf_file, output_dir)
!        end do
!
!
!    end subroutine test_calc

    subroutine test_t(test)
        class(unit_test_type), intent(inout) :: test
        character(300) :: wf_file
        integer :: ns1, ns2
        real(rp) :: s1_min, s1_max, s2_min, s2_max

        s1_min = -0.6_rp
        s1_max = 0.4_rp  
        ns1 = 200
        s2_min = 0.0_rp
        s2_max = 0.3_rp  
        ns2 = 200

        wf_file = '/home/jdvor/projects/CO2/results/model3/full/wf/wf.ei3.7990eV.sym_all.dt'
        call calc_cs_for_one_polyad_from_trimmed_wf(s1_min, s1_max, ns1, &
            & s2_min, s2_max, ns2, wf_file)

    end subroutine test_t



end module test_plot_wf

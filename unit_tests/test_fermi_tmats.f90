module test_fermi_tmats

    use envir
    use fermi_tmats
    use fermi_tmats_config
    use zofu
    implicit none


    contains

    subroutine test_s(test)
        class(unit_test_type), intent(inout) :: test
        type(TPolyad) :: polyads(8)
        integer :: i, ns, nt, nb, lb, p
        type(TFermiTmatsConfig) :: config

        call get_polyads(polyads)
        do i = 1, 8
            call polyads(i)%print
            print *
        end do

        p = 8
        call polyads(p)%print
        i = get_number_of_columns(polyads(p))
        print *, i
        call get_column_state(polyads(p), i, ns, nt, nb, lb)
        print *, ns, nt, nb, lb

        i = 1
        print *, i
        call get_column_state(polyads(p), i, ns, nt, nb, lb)
        print *, ns, nt, nb, lb

        i = 4
        print *, i
        call get_column_state(polyads(p), i, ns, nt, nb, lb)
        print *, ns, nt, nb, lb

        call config%save_config()
        
        call config%load_config('default_fermi_config.dt')

        print *, trim(config%coefs_dir)
        print *, trim(config%wf_dir)
        print *, trim(config%output_dir)

    end subroutine test_s

            

end module test_fermi_tmats

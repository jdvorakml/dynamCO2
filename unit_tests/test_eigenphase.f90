module test_eigenphase

    use envir
    use model_params
    use eigenphase
    use zofu

    implicit none

    contains


    subroutine test_eigph(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp) :: f(2,2), hlp
        real(rp) :: s, rho, t, emin, emax, e, hd(2,2)
        real(rp), allocatable :: eigphA(:), eigphB(:)
        integer :: ne, i, id
        type(TAllParams) :: model

        call init_parameters_of_model2(model)

        s = -0.6_rp / model%x0_sym
        rho = 0.2_rp / model%x0_bend
        t = 0.1_rp / model%x0_asym
        emin = 0.001_rp / phys_h0
        emax = 6.0_rp / phys_h0
        ne = 1000

        allocate(eigphA(ne), eigphB(ne))

        print *, 's = ', s
        print *, 'rho = ', rho
        print *, 't = ', t

        call init_parameters_of_model1(model)
        
    !    hd = res_energy_A(s, rho, t, model%hd_params)

    !    !e = 0.084_rp
    !    e = 0.0865_rp
    !    f = fpot_A(e, s, rho, t, model%vde_params)

    !    print *, hd
    !    print *
    !    print *, real(f)
    !    print *
    !    print *, -2.0_rp * aimag(f)
    !    print *
    !    hlp = eigenphase_A(e, s, rho, t, model%hd_params, &
    !        & model%vde_params, model%bg_params_A)

        do i = 1, ne
            e = emin + (i - 1) * (emax - emin) / (ne - 1)
            eigphA(i) = eigenphase_A(e, s, rho, t, model%hd_params, &
                & model%vde_params, model%bg_params_A)
            eigphB(i) = eigenphase_B(e, s, rho, t, model%hd_params, &
            & model%vde_params, model%bg_params_B)

        end do

        call smooth(eigphA)

        open(newunit=id, file='eigph.dt')
        do i = 1, ne
            e = emin + (i - 1) * (emax - emin) / (ne - 1)
            write(id, *) e * phys_h0, eigphA(i), eigphB(i)
        end do
        close(id)

    end subroutine test_eigph


    subroutine test_vloc_B(test)
        class(unit_test_type), intent(inout) :: test
        type(TAllParams) :: model_params
        type(THdParams) :: hd_params
        real(rp) :: omg_sym, omg_bend, omg_asym, s, rho, t, s2, vv0, s1
        complex(rp) :: vl, vl2, vl3
        integer :: i, n

        call init_parameters_of_model1(model_params)
        hd_params = model_params%hd_params
        omg_sym = model_params%omg_sym
        omg_bend = model_params%omg_bend
        omg_asym = model_params%omg_asym

        s = 0.4_rp / model_params%x0_sym
        rho = 0.0_rp / model_params%x0_bend
        t = 0.2_rp / model_params%x0_asym

        n = 1000
        open(11, file='vloc_B_b.dt')
        open(13, file='vloc_A_b.dt')
        do i = 0, n
            !s1 = -1.0_rp + i * 2.0_rp / n
            !s = s1 / model_params%x0_sym
            s2 = 0.0_rp + i * 2.0_rp / n
            rho = s2 / model_params%x0_bend
            vv0 = v0(s,rho,t, omg_sym, omg_bend, omg_asym) 

            vl = vloc_B(s, rho, t, model_params)
            vl2 = vloc_A(-1.0_rp, s, rho, t, model_params)
            vl3 = vloc_A(1.0_rp, s, rho, t, model_params)

            write(11, *) s2, vv0 * phys_h0, real(vl) * phys_h0, &
                & -2.0 * aimag(vl) * phys_h0
            write(13, *) s2, vv0 * phys_h0, real(vl2) * phys_h0, &
                & real(vl3) * phys_h0
        end do
        close(11)
        close(13)

    end subroutine test_vloc_B

 
end module test_eigenphase

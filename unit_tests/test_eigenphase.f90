module test_eigenphase

    use envir
    use model_params
    use eigenphase
    use zofu

    implicit none

    contains


!    subroutine test_eigph(test)
!        class(unit_test_type), intent(inout) :: test
!        complex(rp) :: f(2,2), hlp
!        real(rp) :: s, rho, t, emin, emax, e, hd(2,2)
!        real(rp), allocatable :: eigphA(:), eigphB(:)
!        integer :: ne, i, id
!        type(THdParams) :: hd_params
!        type(TVdeParams) :: vde_params
!        type(TEigphBgA) :: bg_params_A
!        type(TEigphBgB) :: bg_params_B
!
!        s = 0.2_rp / X0_SYM
!        rho = 0.2_rp / X0_BEND
!        t = 0.2_rp / X0_ASYM
!        emin = 0.001_rp / phys_h0
!        emax = 6.0_rp / phys_h0
!        ne = 1000
!
!        allocate(eigphA(ne), eigphB(ne))
!
!        print *, 's = ', s
!        print *, 'rho = ', rho
!        print *, 't = ', t
!
!        call init_hd_params(hd_params)
!        call init_vde_params(vde_params)
!        call init_bg_params_A(bg_params_A)
!        call init_bg_params_B(bg_params_B)
!
!        
!        hd = res_energy_A(s, rho, t, hd_params)
!
!        !e = 0.084_rp
!        e = 0.0865_rp
!        f = fpot_A(e, s, rho, t, vde_params)
!
!        print *, hd
!        print *
!        print *, real(f)
!        print *
!        print *, -2.0_rp * aimag(f)
!        print *
!        hlp = eigenphase_A(e, s, rho, t, hd_params, vde_params, bg_params_A)
!        !stop
!
!        do i = 1, ne
!            e = emin + (i - 1) * (emax - emin) / (ne - 1)
!            eigphA(i) = eigenphase_A(e, s, rho, t, hd_params, vde_params, &
!                & bg_params_A)
!            eigphB(i) = eigenphase_B(e, s, rho, t, hd_params, vde_params, &
!                & bg_params_B)
!
!        end do
!
!        call smooth(eigphA)
!
!      !  open(newunit=id, file='eigph.dt')
!      !  do i = 1, ne
!      !      e = emin + (i - 1) * (emax - emin) / (ne - 1)
!      !      write(id, *) e * phys_h0, eigphA(i), eigphB(i)
!      !  end do
!      !  close(id)
!
!    end subroutine test_eigph


end module test_eigenphase

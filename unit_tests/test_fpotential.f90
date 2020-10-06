module test_fpotential

    use envir
    use general
    use basis
    use model
    use fpotential
    use fpotential_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:), psi_in(:,:,:,:), &
        & full_psi_in(:,:,:,:,:), full_psi(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, j, pp, d

        !ns = 12
        !nt = 8
        !nb = 8
        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

        !psi_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = 0, 0, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        pp = is+it+ib+lb
                        psi_in(is,it,ib,lb) = (-1)*pp &
                            & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                    end do
                end do
            end do
        end do

        allocate(full_psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(full_psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        full_psi = (0.0_rp, 0.0_rp)
        full_psi_in = (0.0_rp, 0.0_rp)

        !psi_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        do d = 1, 3
            do ib = 0, nb_size - 1
                j = lval(ib)
                do lb = 0, 0, 2
                    do it = 0, nt_size - 1
                        do is = 0, ns_size - 1
                            pp = is+it+ib+lb+d
                            full_psi_in(is,it,ib,lb,d) = (-1)*pp &
                                & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                        end do
                    end do
                end do
            end do
        end do


    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in)
        deallocate(full_psi, full_psi_in)

    end subroutine teardown


!    subroutine test_f_VPi_p_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.13_rp
!        s = 0.93_rp
!        t = 1.32_rp
!        rho = 1.71_rp
!        phi = -2.16_rp
!        alp = 0.48_rp
!        b = 1.37_rp
!
!        call init_vde_params(params)
!
!        g = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPip_p_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPi_p_rhs_op
!
!
!    subroutine test_f_VPi_s_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.13_rp
!        s = 0.93_rp
!        t = 1.32_rp
!        rho = 1.71_rp
!        phi = -2.16_rp
!        alp = 0.68_rp
!        b = 2.37_rp
!
!        call init_vde_params(params)
!
!        g = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPip_s_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPi_s_rhs_op
!
!
!    subroutine test_f_VPi_m_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.13_rp
!        s = 0.93_rp
!        t = 1.32_rp
!        rho = 1.71_rp
!        phi = -2.16_rp
!        alp = 0.68_rp
!        b = 2.37_rp
!
!        call init_vde_params(params)
!
!        g = f_VPip_m_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPip_m_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPi_m_rhs_op
!
!
!    subroutine test_f_pp_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_pp_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_pp_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_pp_element_op
!
!
!    subroutine test_f_VSigma_s_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.13_rp
!        s = 0.93_rp
!        t = 1.32_rp
!        rho = 1.71_rp
!        phi = -2.16_rp
!        alp = 0.48_rp
!        b = 1.37_rp
!
!        call init_vde_params(params)
!
!        g = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VSigma_s_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VSigma_s_rhs_op
!
!
!    subroutine test_f_ss_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_ss_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_ss_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_ss_element_op
!
!
!    subroutine test_f_VPi_p_lhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.17_rp
!        s = 0.63_rp
!        t = 1.43_rp
!        rho = 0.98_rp
!        phi = -4.16_rp
!        alp = 0.68_rp
!        b = 0.87_rp
!
!        call init_vde_params(params)
!
!        g = f_VPip_p_lhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPip_p_lhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPi_p_lhs_op
!
!
!    subroutine test_f_VPip_m_lhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.17_rp
!        s = 0.63_rp
!        t = 1.43_rp
!        rho = 0.98_rp
!        phi = -4.16_rp
!        alp = 0.68_rp
!        b = 0.87_rp
!
!        call init_vde_params(params)
!
!        g = f_VPip_m_lhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPip_m_lhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPip_m_lhs_op
!
!
!    subroutine test_f_ps_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_ps_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_ps_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_ps_element_op
!
! 
!    subroutine test_f_VPim_s_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.17_rp
!        s = 0.63_rp
!        t = 1.43_rp
!        rho = 0.98_rp
!        phi = -4.16_rp
!        alp = 0.68_rp
!        b = 0.87_rp
!
!        call init_vde_params(params)
!
!        g = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPim_s_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPim_s_rhs_op
!
!
!    subroutine test_f_pm_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_pm_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_pm_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_pm_element_op
!
!
!    subroutine test_f_sp_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_sp_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_sp_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_sp_element_op
!
!
!    subroutine test_f_VPim_p_rhs_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy, alp, b
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.17_rp
!        s = 0.63_rp
!        t = 1.43_rp
!        rho = 0.98_rp
!        phi = -4.16_rp
!        alp = 0.68_rp
!        b = 0.87_rp
!
!        call init_vde_params(params)
!
!        g = f_VPim_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
!            & phi, params)
!
!        call f_VPim_p_rhs_op(psi_in, psi, tot_energy, alp, b, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_VPim_p_rhs_op
!
!
!    subroutine test_f_sm_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.098_rp
!        s = -1.31_rp
!        t = 0.76_rp
!        rho = 0.51_rp
!        phi = -6.26_rp
!
!        call init_vde_params(params)
!
!        g = f_sm_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_sm_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_sm_element_op
!
!
!    subroutine test_f_mp_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.018_rp
!        s = 0.71_rp
!        t = -0.66_rp
!        rho = 0.38_rp
!        phi = 3.16_rp
!
!        call init_vde_params(params)
!
!        g = f_mp_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_mp_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_mp_element_op
!
!    
!    subroutine test_f_ms_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.018_rp
!        s = 0.71_rp
!        t = -0.66_rp
!        rho = 0.38_rp
!        phi = 3.16_rp
!
!        call init_vde_params(params)
!
!        g = f_ms_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_ms_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_ms_element_op
!
!
!    subroutine test_f_mm_element_op(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TVdeParams) :: params
!        complex(rp) :: g, f
!        real(rp) :: s, t, rho, phi, tol, tot_energy
!
!        tol = 1.0e-10_rp
!        tot_energy = 0.018_rp
!        s = 0.71_rp
!        t = -0.66_rp
!        rho = 0.38_rp
!        phi = 3.16_rp
!
!        call init_vde_params(params)
!
!        g = f_mm_element_op_x_repr(psi_in, tot_energy, s, t, rho, &
!            & phi, params)
!
!        call f_mm_element_op(psi_in, psi, tot_energy, params)
!        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
!
!        !print *, g
!        !print *, f
!
!        call test%assert(real(g), real(f), tol=tol)
!        call test%assert(aimag(g), aimag(f), tol=tol)
! 
!    end subroutine test_f_mm_element_op


    subroutine test_full_f_op(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g(3), f(3)
        real(rp) :: s, t, rho, phi, tol, tot_energy, time
        integer :: d

        tol = 1.0e-10_rp
        tot_energy = 0.073_rp
        s = 1.02_rp
        t = -0.31_rp
        rho = 0.87_rp
        phi = 4.71_rp

        call init_vde_params(params)

        time = tick()
        call full_f_op_x_repr(full_psi_in, tot_energy, s, t, rho, phi, g, &
            & params)
        print *, 'time = ', tock(time)

        time = tick()
        call full_f_op(full_psi_in, full_psi, tot_energy, params)
        print *, 'time = ', tock(time)

        f(1) = vib_fn_expansion_x_repr(full_psi(:,:,:,:,1), s, t, rho, phi)
        f(2) = vib_fn_expansion_x_repr(full_psi(:,:,:,:,2), s, t, rho, phi)
        f(3) = vib_fn_expansion_x_repr(full_psi(:,:,:,:,3), s, t, rho, phi)

        do d = 1, 3
            print *, g(d)
            print *, f(d)
            print *
    
            call test%assert(real(g(d)), real(f(d)), tol=tol)
            call test%assert(aimag(g(d)), aimag(f(d)), tol=tol)
        end do
 
    end subroutine test_full_f_op



end module test_fpotential

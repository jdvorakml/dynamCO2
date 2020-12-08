module fpotential_x_repr

    ! =========================================================================
    ! Operator F(E) - x-representation
    ! =========================================================================
    ! Nonlocal potential matrix F(E)
    !  psi(x) = <x|Vpe_a * f(E-H0) * Vqe_a^*|phi>
    !         = Vpe_a(x) *\sum_n chi_n(x) * f_pq(E-En) * Vphi(n),
    !   where x= (s, t, rho, phi), n = (ns, nt, nb, lb), chi_n(x) is 
    !   vibrational basis function,
    !   Vphi(n) = <n|Vqe_a^*|phi> = \int dy chi_n(y)^* * Vqe_a^* * phi(y), 
    !   i.e. Vphi is 4-dimensional integral
    !   little bit of cheating - here, we also calculated the integral in the
    !   oscillator representation
    ! #########################################################################


    use envir
    use general
    use basis
    use lho
    use fpotential
    implicit none

    real(rp), private :: omg_sym, omg_bend, omg_asym

    contains

    subroutine init_fpotential_x_repr(omg_s, omg_b, omg_t)
        real(rp), intent(in) :: omg_s, omg_b, omg_t

        omg_sym = omg_s
        omg_bend = omg_b
        omg_asym = omg_t

    end subroutine init_fpotential_x_repr


    ! auxiliary function for x reprezentation
    ! return \sum_n chi_n(x) * f(E-En) * integral(n)
    complex(rp) function f_aux_x_repr_sum(integral, tot_energy, s, t, rho, &
            & phi, alp1, alp2, b1, b2)
        complex(rp), intent(in) :: integral(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi, alp1, alp2, &
            & b1, b2
        complex(rp) :: g, chi, f
        real(rp) :: ele, en
        integer :: ns, nt, nb, ib, j, lb, it, is

        ns = size(integral, 1)
        nt = size(integral, 2)
        nb = size(integral, 3)

        g = (0.0_rp, 0.0_rp)
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        chi = vib_basis_fn_x_repr(is, it, ib, lb, s, t, &
                            & rho, phi)
                        en = neutral_energy(is, it, ib, omg_sym, &
                                & omg_bend, omg_asym)
                        ele = tot_energy - en
                        f = f_epart(ele, alp1, alp2, b1, b2)

                        g = g + chi * f * integral(is,it,ib,lb)
                    end do
                end do
            end do
        end do
        
        f_aux_x_repr_sum = g

    end function f_aux_x_repr_sum

    ! -------------------------------------------------------------------------
    ! Full F(E) operator - x-representation
    ! -------------------------------------------------------------------------
    subroutine full_f_op_x_repr(psi_in, tot_energy, s, t, rho, phi, f, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        complex(rp), intent(out) :: f(3)
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp

        f = (0.0_rp, 0.0_rp)
        ! psi+
        hlp = f_pp_element_op_x_repr(psi_in(:,:,:,:,1), tot_energy, &
            s, t, rho, phi, params)
        f(1) = hlp
        hlp = f_ps_element_op_x_repr(psi_in(:,:,:,:,2), tot_energy, &
            s, t, rho, phi, params)
        f(1) = f(1) + hlp
        hlp = f_pm_element_op_x_repr(psi_in(:,:,:,:,3), tot_energy, &
            s, t, rho, phi, params)
        f(1) = f(1) + hlp

        ! psiS
        hlp = f_sp_element_op_x_repr(psi_in(:,:,:,:,1), tot_energy, &
            s, t, rho, phi, params)
        f(2) = hlp
        hlp = f_ss_element_op_x_repr(psi_in(:,:,:,:,2), tot_energy, &
            s, t, rho, phi, params)
        f(2) = f(2) + hlp
        hlp = f_sm_element_op_x_repr(psi_in(:,:,:,:,3), tot_energy, &
            s, t, rho, phi, params)
        f(2) = f(2) + hlp

        ! psi-
        hlp = f_mp_element_op_x_repr(psi_in(:,:,:,:,1), tot_energy, &
            s, t, rho, phi, params)
        f(3) = hlp
        hlp = f_ms_element_op_x_repr(psi_in(:,:,:,:,2), tot_energy, &
            s, t, rho, phi, params)
        f(3) = f(3) + hlp
        hlp = f_mm_element_op_x_repr(psi_in(:,:,:,:,3), tot_energy, &
            s, t, rho, phi, params)
        f(3) = f(3) + hlp

    end subroutine full_f_op_x_repr
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F++(E) - x-representation
    ! -------------------------------------------------------------------------
    ! F++ = F++_p+ + F++_s + F++_p- + F++_pz

    ! auxiliary right-hand side operator VPi+_p+^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2)
    complex(rp) function f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)
        ! vpp0
        call spoly_on_psi(psi_in, pp, params%vpp0%a%coefs)
        alp = params%vpp0%alp
        b = params%vpp0%b
        suma = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp_lhs, &
            alp, b_lhs, b)

        ! vpp2b1 * rho^2
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! vpp2b2 * rho^2
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! vpp2u * t^2
        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VPip_p_rhs_op_x_repr = suma

    end function f_VPip_p_rhs_op_x_repr

    ! auxiliary right-hand side operator VPi+_s^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (vps*Q+ + wps*t^2*Q+)
    complex(rp) function f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)

        ! vps * Q+
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        alp = params%vps%alp
        b = params%vps%b
        suma = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! wps * t^2 * Q+
        call Qp_on_psi(psi_in, pp)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        alp = params%wps%alp
        b = params%wps%b
        suma = suma + f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VPip_s_rhs_op_x_repr = suma

    end function f_VPip_s_rhs_op_x_repr

    ! auxiliary right-hand side operator VPi+_p-^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (wpp1*Q+^2 + wpp2*Q+^2)
    complex(rp) function f_VPip_m_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)

        ! wpp1 * Q+^2
        call Qp2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1

        suma = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! wpp2 * Q+^2
        call Qp2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2

        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VPip_m_rhs_op_x_repr = suma

    end function f_VPip_m_rhs_op_x_repr

    ! F++(E) operator in x-repr
    ! F++ = F++_p+ + F++_s + F++_p- + F++_pz
    complex(rp) function f_pp_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F_Pi+Pi+_p+ part
        alp = params%vpp0%alp
        b = params%vpp0%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vpp0%eval_a(s) * hlp

        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vpp2b%eval_a1(s) * rho**2 * hlp

        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vpp2b%eval_a2(s) * rho**2 * hlp

        alp = params%vpp2u%alp
        b = params%vpp2u%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vpp2u%eval_a(s) * t**2 * hlp

        ! F_Pi+Pi+_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vps%eval_a(s) * rho * exp(-imag_i*phi) * hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wps%eval_a(s) * rho * exp(-imag_i*phi) * t**2*hlp

        ! F_Pi+Pi+_p- part
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPip_m_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a1(s) *rho**2*exp(-2.0_rp*imag_i*phi)*hlp

        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPip_m_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a2(s) *rho**2*exp(-2.0_rp*imag_i*phi)*hlp

        ! F_Pi+Pi+_pz part
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp, alp, b, b)
        suma = suma + params%vpz%eval_a(s) * t * rho * exp(-imag_i*phi) * hlp
 
        deallocate(pp, pp2)

       f_pp_element_op_x_repr = suma

    end function f_pp_element_op_x_repr
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! FSS(E) - x-representation
    ! -------------------------------------------------------------------------
    ! FSS = FSS_p+ + FSS_s + FSS_p- + FSS_pz

    ! auxiliary right-hand side operator VSigma_s^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (vss0 + vss2b*rho^2 + vss2u*t^2)
    complex(rp) function f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)

        ! vss0
        call spoly_on_psi(psi_in, pp, params%vss0%a%coefs)
        alp = params%vss0%alp
        b = params%vss0%b
        suma = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp_lhs, &
            & alp, b_lhs, b)

        ! vss2b*rho^2
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2b%a%coefs)
        alp = params%vss2b%alp
        b = params%vss2b%b
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! vss2u*t^2
        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2u%a%coefs)
        alp = params%vss2u%alp
        b = params%vss2u%b
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VSigma_s_rhs_op_x_repr = suma

    end function f_VSigma_s_rhs_op_x_repr

    ! FSS(E) operator in x-repr
    ! FSS = FSS_p+ + FSS_s + FSS_p- + FSS_pz
    complex(rp) function f_ss_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F_SigmaSigma_p+ part
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp, alp, b, b)
        suma = suma + params%vsp%eval_a(s) * rho * exp(imag_i*phi) * hlp

        ! F_SigmaSigma_s part
        alp = params%vss0%alp
        b = params%vss0%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss0%eval_a(s) * hlp

        alp = params%vss2b%alp
        b = params%vss2b%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2b%eval_a(s) * rho**2 * hlp

        alp = params%vss2u%alp
        b = params%vss2u%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2u%eval_a(s) * t**2 * hlp

        ! F_SigmaSigma_p- part
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp, alp, b, b)
        suma = suma + params%vsp%eval_a(s) * rho * exp(-imag_i*phi) * hlp

        ! F_SigmaSigma_pz part
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp, alp, b, b)
        suma = suma + params%vsz%eval_a(s) * t * hlp

        deallocate(pp, pp2)

       f_ss_element_op_x_repr = suma

    end function f_ss_element_op_x_repr
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! F+S(E) - x-representation
    ! -------------------------------------------------------------------------
    ! F+S = F+S_p+ + F+S_s + F+S_p- + F+S_pz

    ! auxiliary left-hand side operator VPi+_p+ in x-repr
    ! (vpp0 + vpp2b1*rho^2 a vpp2b2*rho^2 + vpp2u*t^2) x (b*E)^alp*exp(-b*E)
    complex(rp) function f_VPip_p_lhs_op_x_repr(psi_in, tot_energy, &
            & alp_rhs, b_rhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_rhs, b_rhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        suma = (0.0_rp, 0.0_rp)

        ! vpp0
        alp = params%vpp0%alp
        b = params%vpp0%b
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = params%vpp0%eval_a(s) * hlp

        ! vpp2b1*rho^2
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = suma + params%vpp2b%eval_a1(s) * rho**2 * hlp

        ! vpp2b2*rho^2
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = suma + params%vpp2b%eval_a2(s) * rho**2 * hlp

        ! vpp2u*t^2
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = suma + params%vpp2u%eval_a(s) * t**2 * hlp

        f_VPip_p_lhs_op_x_repr = suma

    end function f_VPip_p_lhs_op_x_repr

    ! auxiliary left-hand side operator VPi+_p- in x-repr
    ! (wpp1*Q-^2 + wpp2*Q-^2) x (b*E)^alp*exp(-b*E)
    complex(rp) function f_VPip_m_lhs_op_x_repr(psi_in, tot_energy, &
            & alp_rhs, b_rhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_rhs, b_rhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        suma = (0.0_rp, 0.0_rp)

        ! wpp1*Q-^2
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = params%wpp%eval_a1(s) * rho**2 * exp(-2.0_rp*imag_i*phi) * hlp

        ! wpp2*Q-^2
        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_aux_x_repr_sum(psi_in, tot_energy, s, t, rho, phi, &
            & alp, alp_rhs, b, b_rhs)
        suma = suma + params%wpp%eval_a2(s)*rho**2*exp(-2.0_rp*imag_i*phi)*hlp 

        f_VPip_m_lhs_op_x_repr = suma

    end function f_VPip_m_lhs_op_x_repr

    ! F+S(E) operator in x-repr
    ! F+S = F+S_p+ + F+S_s + F+S_p- + F+S_pz
    complex(rp) function f_ps_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b, alp2, b2

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F+S_p+ part
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = hlp

        ! F+S_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, &
            & rho, phi, params)
        suma = suma + params%vps%eval_a(s)*rho*exp(-imag_i*phi) *  hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, &
            & rho, phi, params)
        suma = suma + params%wps%eval_a(s)*t**2*rho*exp(-imag_i*phi) *  hlp

        ! F+S_p- part
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_m_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, &
            & rho, phi, params)
        suma = suma + hlp

        ! F+S_pz part
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = suma + params%vpz%eval_a(s)*t*rho*exp(-imag_i*phi) * hlp

        deallocate(pp, pp2)

       f_ps_element_op_x_repr = suma

    end function f_ps_element_op_x_repr
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! F+-(E) - x-representation
    ! -------------------------------------------------------------------------
    ! auxiliary right-hand side operator VPi-_s^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (vps*Q- + wps*t^2*Q-)
    complex(rp) function f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)

        ! vps * Q-
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        alp = params%vps%alp
        b = params%vps%b
        suma = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! wps * t^2 * Q-
        call Qm_on_psi(psi_in, pp)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        alp = params%wps%alp
        b = params%wps%b
        suma = suma + f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VPim_s_rhs_op_x_repr = suma

    end function f_VPim_s_rhs_op_x_repr

    ! F+- = F+-_p+ + F+-_s + F+-_p- + F+-_pz
    complex(rp) function f_pm_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F+-_p+ part
        call Qm2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = hlp

        call Qm2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + hlp

        ! F+-_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vps%eval_a(s) * rho*exp(-imag_i*phi) * hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wps%eval_a(s) * t**2 * rho*exp(-imag_i*phi) * hlp

        ! F+-_p- part
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a1(s)*rho**2*exp(-2.0_rp*imag_i*phi)*hlp

        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a2(s)*rho**2*exp(-2.0_rp*imag_i*phi)*hlp

        ! F+-_pz part
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp, alp, &
            & b, b)
        suma = suma + params%vpz%eval_a(s)*t*rho*exp(-imag_i*phi) * hlp

        deallocate(pp, pp2)

       f_pm_element_op_x_repr = suma

    end function f_pm_element_op_x_repr
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! FS+(E) - x-representation
    ! -------------------------------------------------------------------------
    ! FS+ = FS+_p+ + FS+_s + FS+_p- + FS+_pz
    complex(rp) function f_sp_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b, alp2, b2

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! FS+_p+ part
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = params%vsp%eval_a(s)*rho*exp(imag_i*phi) * hlp

        ! Fs+_s part
        alp = params%vss0%alp
        b = params%vss0%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss0%eval_a(s) * hlp

        alp = params%vss2b%alp
        b = params%vss2b%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2b%eval_a(s) *rho**2 * hlp

        alp = params%vss2u%alp
        b = params%vss2u%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2u%eval_a(s) *t**2 * hlp

        ! FS+_p- part
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_m_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vsp%eval_a(s)*rho*exp(-imag_i*phi) * hlp

        ! FS+_pz part
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = suma + params%vsz%eval_a(s) * t * hlp

        deallocate(pp, pp2)

       f_sp_element_op_x_repr = suma

    end function f_sp_element_op_x_repr
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! FS-(E) - x-representation
    ! -------------------------------------------------------------------------
    ! auxiliary right-hand side operator VPi-_p+^* in x-repr
    ! (b*E)^alp*exp(-b*E) x (wpp1*Q-^2 + wpp2*Q-^2)
    complex(rp) function f_VPim_p_rhs_op_x_repr(psi_in, tot_energy, &
            & alp_lhs, b_lhs, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)
      
        suma = (0.0_rp, 0.0_rp)

        ! wpp1*Q-^2
        call Qm2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        suma = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        ! wpp2*Q-^2
        call Qm2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        suma = suma + f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, &
            & alp_lhs, alp, b_lhs, b)

        deallocate(pp, pp2)

        f_VPim_p_rhs_op_x_repr = suma

    end function f_VPim_p_rhs_op_x_repr

    ! FS- = FS-_p+ + FS-_s + FS-_p- + FS-_pz
    complex(rp) function f_sm_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b, alp2, b2

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! FS-_p+ part
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPim_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = params%vsp%eval_a(s)*rho*exp(imag_i*phi) * hlp

        ! FS-_s part
        alp = params%vss0%alp
        b = params%vss0%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss0%eval_a(s) * hlp

        alp = params%vss2b%alp
        b = params%vss2b%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2b%eval_a(s) *rho**2 * hlp

        alp = params%vss2u%alp
        b = params%vss2u%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vss2u%eval_a(s) *t**2 * hlp

        ! FS-_p- part
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vsp%eval_a(s)*rho*exp(-imag_i*phi) * hlp

        ! FS-_pz part
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = suma + params%vsz%eval_a(s) * t * hlp

        deallocate(pp, pp2)

       f_sm_element_op_x_repr = suma

    end function f_sm_element_op_x_repr
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F-+(E) - x-representation
    ! -------------------------------------------------------------------------
    ! F-+ = F-+_p+ + F-+_s + F-+_p- + F-+_pz
    complex(rp) function f_mp_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F-+_p+ part
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = params%wpp%eval_a1(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a2(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        ! F-+_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vps%eval_a(s)*rho*exp(imag_i*phi) * hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VPip_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wps%eval_a(s)*t**2*rho*exp(imag_i*phi) * hlp

        ! F-+_p- part
        call Qp2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + hlp

        call Qp2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + hlp

        ! F-+_pz part
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp, alp, &
            & b, b)
        suma = suma + params%vpz%eval_a(s)*t*rho*exp(imag_i*phi) * hlp

        deallocate(pp, pp2)

       f_mp_element_op_x_repr = suma

    end function f_mp_element_op_x_repr
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! F-S(E) - x-representation
    ! -------------------------------------------------------------------------
    ! F-S = F-S_p+ + F-S_s + F-S_p- + F-S_pz
    complex(rp) function f_ms_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b, alp2, b2

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F-S_p+ part
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = params%wpp%eval_a1(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = suma + params%wpp%eval_a2(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        ! F-S_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vps%eval_a(s)*rho*exp(imag_i*phi) * hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VSigma_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wps%eval_a(s)*t**2*rho*exp(imag_i*phi) * hlp

        ! F-S_p- part
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        hlp = f_VPip_p_lhs_op_x_repr(pp2, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + hlp

        ! F-S_pz part
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        hlp = f_aux_x_repr_sum(pp2, tot_energy, s, t, rho, phi, alp2, alp, &
            & b2, b)
        suma = suma + params%vpz%eval_a(s)*t*rho*exp(imag_i*phi) * hlp

        deallocate(pp, pp2)

       f_ms_element_op_x_repr = suma

    end function f_ms_element_op_x_repr
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F--(E) - x-representation
    ! -------------------------------------------------------------------------
    ! F-- = F--_p+ + F--_s + F--_p- + F--_pz
    complex(rp) function f_mm_element_op_x_repr(psi_in, tot_energy, &
            & s, t, rho, phi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        complex(rp) :: suma, hlp
        real(rp) :: alp, b

        allocate(pp, mold=psi_in)
        allocate(pp2, mold=psi_in)
        pp = (0.0_rp, 0.0_rp)
        pp2 = (0.0_rp, 0.0_rp)

        suma = (0.0_rp, 0.0_rp)

        ! F--_p+ part
        alp = params%wpp%alp1
        b = params%wpp%b1
        hlp = f_VPim_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = params%wpp%eval_a1(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        alp = params%wpp%alp2
        b = params%wpp%b2
        hlp = f_VPim_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wpp%eval_a2(s)*rho**2*exp(2.0_rp*imag_i*phi) * hlp

        ! F--_s part
        alp = params%vps%alp
        b = params%vps%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%vps%eval_a(s)*rho*exp(imag_i*phi) * hlp

        alp = params%wps%alp
        b = params%wps%b
        hlp = f_VPim_s_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            & phi, params)
        suma = suma + params%wps%eval_a(s)*t**2*rho*exp(imag_i*phi) * hlp

        ! F--_p- part
        alp = params%vpp0%alp
        b = params%vpp0%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            phi, params)
        suma = suma + params%vpp0%eval_a(s) * hlp

        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            phi, params)
        suma = suma + params%vpp2b%eval_a1(s)*rho**2 * hlp

        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            phi, params)
        suma = suma + params%vpp2b%eval_a2(s)*rho**2 * hlp

        alp = params%vpp2u%alp
        b = params%vpp2u%b
        hlp = f_VPip_p_rhs_op_x_repr(psi_in, tot_energy, alp, b, s, t, rho, &
            phi, params)
        suma = suma + params%vpp2u%eval_a(s)*t**2 * hlp

        ! F--_pz part
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        hlp = f_aux_x_repr_sum(pp, tot_energy, s, t, rho, phi, alp, alp, &
            & b, b)
        suma = suma + params%vpz%eval_a(s)*t*rho*exp(imag_i*phi) * hlp

        deallocate(pp, pp2)

       f_mm_element_op_x_repr = suma

    end function f_mm_element_op_x_repr
    ! #########################################################################


end module fpotential_x_repr

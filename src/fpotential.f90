module fpotential

    ! =========================================================================
    ! Operator F(E)
    ! =========================================================================
    ! Nonlocal potential matrix F(E)
    ! ____F____|__Pi+__|__Sigma__|__Pi-__
    ! ___Pi+___|  F++      F+S      F+-
    ! __Sigma__|  FS+      FSS      FS-
    ! ___Pi-___|  F-+      F-S      F--a
    !
    ! terms Fpq (p,q = +, S, -) act on vibrational wave function
    ! Fpq(E) is given as a sum of "fundamental" terms
    ! Vpe_a * f(E-H0) * Vqe_a^*, where Vpe_a and Vqe_a are coordinate operators
    ! and f(E-H0) is operator function of H0, f(E-H0) doesn't commute with 
    ! Vpe_a and Vqe_a
    !
    ! notation Vpe x Vqe^* = Vpe_a * f(E-H0) * Vqe_a^*
    ! #########################################################################

    use envir
    use psi_operators
    use model_params
    implicit none

    real(rp), private :: omg_sym, omg_bend, omg_asym

    contains

    subroutine init_fpotential(omg_s, omg_b, omg_t)
        real(rp), intent(in) :: omg_s, omg_b, omg_t

        omg_sym = omg_s
        omg_bend = omg_b
        omg_asym = omg_t

    end subroutine init_fpotential

    ! -------------------------------------------------------------------------
    ! Energy part of F(E) - f(E-H0)
    ! -------------------------------------------------------------------------

    ! return f(e) = delta(e) - i/2 * gamma(e) for given energy
    !  Vde1_epart = (b1*e)^alp1 * exp(-b1*e)
    !  Vde2_epart = (b1*e)^alp1 * exp(-b1*e)
    !  delta(e) = v.p.\int dx vdx1 * vdx2 / (e - x) = 
    !           = b1^alp1 * b2^alp2 * delta_int(e, alp1+alp2, b1+b2)
    !  gamma(e) = 2 * pi * vde1 * vde2 
    !           = 2 * pi * b1^alp1 * b2^alp2 * e^(alp1+alp2) * exp(-(b1+b2)*e)
    complex(rp) function f_epart(energy, alp1, alp2, b1, b2)
        real(rp), intent(in) :: energy, alp1, alp2, b1, b2
        real(rp) :: alpha, beta, a, del, gm

        alpha = alp1 + alp2
        beta = b1 + b2
        a = b1**alp1 * b2**alp2

        del = a * delta_int(energy, alpha, beta)
        if (energy < 0.0_rp) then
            gm = 0.0_rp
        else
            gm = pi * a * energy**alpha * exp(-beta * energy)
        end if
        
        f_epart = del - imag_i * gm

    end function f_epart

    ! operator f(E-H0) acts as diagonal matrix with elements
    !  f(E-E0(ns,nt,nb)), where E0 are vibrational energies of V0
    subroutine f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp1, alp2, b1, b2
        complex(rp) :: f
        real(rp) :: ele, en
        integer :: ns, nt, nb, is, it, ib, lb, j

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        en = neutral_energy(is, it, ib, omg_sym, &
                                & omg_bend, omg_asym)
                        ele = tot_energy - en
                        f = f_epart(ele, alp1, alp2, b1, b2)
                        psi(is,it,ib,lb) = f * psi_in(is,it,ib,lb)
                    end do
                end do
            end do
        end do

    end subroutine f_e_operator

    ! calculate integral vp\int_0^\infty x^\alpha e^{-\beta x}/(E-x) dx
    real(rp) function delta_int(e, al, be)
        real(rp), intent(in) :: e, al, be
        real(rp) :: gal, pp, hlp, pp2, z, piOsin, eps
        integer :: i

        eps = 1.0e-10_rp
        gal = gamma(al)
        piOsin = pi / sin(al * pi)
        z = e * be
        if (z > -5.0_rp) then  ! series for the confluent hyp. geom. fc.
            pp = -al
            hlp = 1.0_rp
            do i = 1, 200
                pp = pp * z / i
                pp2 = pp / (i - al)
                hlp = hlp + pp2
                if (abs(pp2 / hlp) < eps) exit
            end do
            hlp = hlp * gal / be**al      ! adding other terms
            if (z > 0.0_rp) then
                hlp = e**al * piOsin * cos(al * pi) - hlp
            else
                hlp = (-e)**al * piOsin - hlp
            end if
            delta_int = exp(-z) * hlp
        else                              ! continues fraction for del
            hlp = 0.0_rp
            do i = 6, 1, -1
                hlp = (i + al) / (1.0_rp + i / (hlp - z))
            end do
            hlp = 1.0_rp / (hlp - z)
            delta_int = -hlp * al * gal / be**al
        end if

    end function delta_int
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Full operator F(E)
    ! -------------------------------------------------------------------------
    subroutine full_f_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:)
        integer :: ns, nt, nb

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)
        allocate(pp(0:ns-1, 0:nt-1, 0:nb-1, -2:2))

        ! Psi+ = F++*psi+ + F+S*psiS + F+-*psi-
        call f_pp_element_op(psi_in(:,:,:,:,1), pp, tot_energy, params)
        psi(:,:,:,:,1) = pp
        call f_ps_element_op(psi_in(:,:,:,:,2), pp, tot_energy, params)
        psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp
        call f_pm_element_op(psi_in(:,:,:,:,3), pp, tot_energy, params)
        psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp
  
        ! PsiS = FS+*psi+ + FSS*psiS + FS-*psi-
        call f_sp_element_op(psi_in(:,:,:,:,1), pp, tot_energy, params)
        psi(:,:,:,:,2) = pp
        call f_ss_element_op(psi_in(:,:,:,:,2), pp, tot_energy, params)
        psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp
        call f_sm_element_op(psi_in(:,:,:,:,3), pp, tot_energy, params)
        psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp

        ! Psi- = F-+*psi+ + F-S*psiS + F--*psi-
        call f_mp_element_op(psi_in(:,:,:,:,1), pp, tot_energy, params)
        psi(:,:,:,:,3) = pp
        call f_ms_element_op(psi_in(:,:,:,:,2), pp, tot_energy, params)
        psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp
        call f_mm_element_op(psi_in(:,:,:,:,3), pp, tot_energy, params)
        psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp

        deallocate(pp)

    end subroutine full_f_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F++(E) = F_Pi+Pi+(E)
    ! -------------------------------------------------------------------------

    ! auxiliary right-hand side operator VPi+_p+^*
    ! (b*E)^alp*exp(-b*E) x (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VPip_p_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! vpp0
        call spoly_on_psi(psi_in, pp, params%vpp0%a%coefs)
        alp = params%vpp0%alp
        b = params%vpp0%b
        call f_e_operator(pp, pp2, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp2

        ! vpp2b1 * rho^2
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        call f_e_operator(pp2, pp3, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp3

        ! vpp2b2 * rho^2
        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp

        ! vpp2u * t^2
        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp

        deallocate(pp, pp2, pp3)

    end subroutine f_VPip_p_rhs_op
   
    
    ! auxiliary right-hand side operator VPi+_s^*
    ! (b*E)^alp*exp(-b*E) x (vps*Q+ + wps*t^2*Q+)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VPip_s_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        call Qp_on_psi(psi_in, pp)
        ! vps * Q+
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        alp = params%vps%alp
        b = params%vps%b
        call f_e_operator(pp2, pp3, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp3

        ! wps * t^2 * Q+
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        alp = params%wps%alp
        b = params%wps%b
        call f_e_operator(pp, pp2, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp2

        deallocate(pp, pp2, pp3)

    end subroutine f_VPip_s_rhs_op
 
    ! auxiliary right-hand side operator VPi+_p-^*
    ! (b*E)^alp*exp(-b*E) x (wpp1*Q+^2 + wpp2**Q+^2)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VPip_m_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! Q+^2
        !call Qp2_on_psi(psi_in, pp)
        call Qp_on_psi(psi_in, pp3)
        call Qp_on_psi(pp3, pp)
        ! wpp1 * Q+^2
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_e_operator(pp2, pp3, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp3

        ! wpp2 * Q+^2
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp
        
        deallocate(pp, pp2, pp3)

    end subroutine f_VPip_m_rhs_op

    ! F++(E) operator
    ! F++ = F++_p+ + F++_s + F++_p- + F++_pz
    subroutine f_pp_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_Pi+Pi+_p+ part
        ! vpp0 x VPi+_p+^*
        alp = params%vpp0%alp
        b = params%vpp0%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi = pp2

        ! vpp2b*rho^2 x VPi+_p+^*
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi = psi + pp

        ! vpp2b2*rho^2 x VPi+_p+^*
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi = psi + pp

        ! vpp2u*t^2 x VPi+_p+^*
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi = psi + pp


        ! F_Pi+Pi+_s part
        ! vps*Q- x VPi+_s^*
        alp = params%vps%alp
        b = params%vps%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q- x VPi+_s^*
        alp = params%wps%alp
        b = params%wps%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        
        ! F_Pi+Pi+_p- part
        ! wpp1 x VPi+_p-^*
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPip_m_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi = psi + pp

        ! wpp2 x VPi+_p-^*
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPip_m_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi = psi + pp

        
        ! F_Pi+Pi+_pz part
        ! vpz*t*Q- x vpz*t*Qp
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        call f_e_operator(pp, pp2, tot_energy, alp, alp, b, b)
        call Qm_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2)

    end subroutine f_pp_element_op
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! FSS(E) = F_SigmaSigma(E)
    ! -------------------------------------------------------------------------

    ! auxiliary right-hand side operator VSigma_s^*
    ! (b*E)^alp*exp(-b*E) x (vss0 + vss2b*rho^2 + vss2u*t^2)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VSigma_s_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, &
            & params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! vss0
        call spoly_on_psi(psi_in, pp, params%vss0%a%coefs)
        alp = params%vss0%alp
        b = params%vss0%b
        call f_e_operator(pp, pp2, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp2

        ! vss2b * rho^2
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2b%a%coefs)
        alp = params%vss2b%alp
        b = params%vss2b%b
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp

        ! vss2u * t^2
        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2u%a%coefs)
        alp = params%vss2u%alp
        b = params%vss2u%b
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp

        deallocate(pp, pp2)

    end subroutine f_VSigma_s_rhs_op
 
    ! FSS(E) operator
    ! FSS = FSS_p+ + FSS_s + FSS_p- + FSS_pz
    subroutine f_ss_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_SigmaSigma_p+ part
        ! vsp*Q+ x vsp*Q-
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        call f_e_operator(pp2, pp, tot_energy, alp, alp, b, b)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = pp


        ! F_SigmaSigma_s part
        ! vss0 x VSigma_s^*
        alp = params%vss0%alp
        b = params%vss0%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi = psi + pp2

        ! vss2b*rho^2 x VSigma_s^*
        alp = params%vss2b%alp
        b = params%vss2b%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi = psi + pp

        ! vss2u*t^2 x VSigma_s^*
        alp = params%vss2u%alp
        b = params%vss2u%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi = psi + pp


        ! F_SigmaSigma_p- part
        ! vsp*Q- x vsp*Q+
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        call f_e_operator(pp2, pp, tot_energy, alp, alp, b, b)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = psi + pp

        
        ! F_SigmaSigma_pz part
        ! vsz*t x vsz*t
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        call f_e_operator(pp2, pp, tot_energy, alp, alp, b, b)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsz%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2)

    end subroutine f_ss_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F+S(E) = F_Pi+Sigma(E)
    ! -------------------------------------------------------------------------

    ! auxiliary left-hand side operator VPi+_p+
    ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x (b*E)^alp*exp(-b*E)
    ! b = b_rhs, alp = alp_rhs
    subroutine f_VPip_p_lhs_op(psi_in, psi, tot_energy, alp_rhs, b_rhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_rhs, b_rhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! vpp0
        alp = params%vpp0%alp
        b = params%vpp0%b
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi = pp2

        ! vpp2b1 * rho^2
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi = psi + pp

        ! vpp2b2 * rho^2
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi = psi + pp

        ! vpp2u * t^2
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2)

    end subroutine f_VPip_p_lhs_op

    ! auxiliary left-hand side operator VPi+_p-
    ! (wpp1*Q-^2 + wpp2**Q-^2) x (b*E)^alp*exp(-b*E)
    ! b = b_rhs, alp = alp_rhs
    subroutine f_VPip_m_lhs_op(psi_in, psi, tot_energy, alp_rhs, b_rhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_rhs, b_rhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! wpp1 * Q-^2
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi = pp

        ! wpp2 * Q-^2
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_e_operator(psi_in, pp, tot_energy, alp, alp_rhs, b, b_rhs)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi = psi + pp
        
        deallocate(pp, pp2)

    end subroutine f_VPip_m_lhs_op


    ! F+S(E) operator
    ! F+S = F+S_p+ + F+S_s + F+S_p- + F+S_pz
    subroutine f_ps_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b, alp2, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_Pi+Sigma_p+ part
        ! VPi+_p+ x vsp*Q-
        call Qm_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_p_lhs_op(pp2, pp, tot_energy, alp, b, params)
        psi = pp

        ! F_Pi+Sigma_s part
        ! vps*Q- x VSigma_s
        alp = params%vps%alp
        b = params%vps%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q- x VSigma_s
        alp = params%wps%alp
        b = params%wps%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        ! F_Pi+Sigma_p- part
        ! VPi+_p- x vsp*Q+
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_m_lhs_op(pp2, pp, tot_energy, alp, b, params)
        psi = psi + pp

        ! F_Pi+Sigma_pz part
        ! vpz*t*Q- x vsz*ŧ
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        call f_e_operator(pp2, pp, tot_energy, alp2, alp, b2, b)
        call Qm_on_psi(pp, pp2)
        call t_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%vpz%a%coefs)
        psi = psi + pp2

        deallocate(pp, pp2)

    end subroutine f_ps_element_op
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! F+-(E) = F_Pi+Pi-(E)
    ! -------------------------------------------------------------------------

    ! auxiliary right-hand side operator VPi-_s^*
    ! (b*E)^alp*exp(-b*E) x (vps*Q- + wps*t^2*Q-)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VPim_s_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        call Qm_on_psi(psi_in, pp)
        ! vps * Q-
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        alp = params%vps%alp
        b = params%vps%b
        call f_e_operator(pp2, pp3, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp3

        ! wps * t^2 * Q-
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        alp = params%wps%alp
        b = params%wps%b
        call f_e_operator(pp, pp2, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp2

        deallocate(pp, pp2, pp3)

    end subroutine f_VPim_s_rhs_op

    ! F+-(E) operator
    ! F+- = F+-_p+ + F+-_s + F+-_p- + F+-_pz
    subroutine f_pm_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! F_Pi+Pi-_p+ part
        ! VPi+_p+ x wpp1*Q-^2
        call Qm2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPip_p_lhs_op(pp2, pp3, tot_energy, alp, b, params)
        psi = pp3

        ! VPi+_p+ x wpp2*Q-^2
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPip_p_lhs_op(pp2, pp, tot_energy, alp, b, params)
        psi = psi + pp

        ! F_Pi+Pi-_s part
        ! vps*Q- x VSigma_s^*
        alp = params%vps%alp
        b = params%vps%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q- x VSigma_s^*
        alp = params%wps%alp
        b = params%wps%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        ! F_Pi+Pi-_p- part
        ! wpp1*Q-^2 x VPi+_p+^*
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi = psi + pp

        ! wpp2*Q-^2 x VPi+_p+^*
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi = psi + pp

        ! F_Pi+Pi-_p- part
        ! vpz*t*Q- x vpz*t*Q-
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        call f_e_operator(pp, pp2, tot_energy, alp, alp, b, b)
        call Qm_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2, pp3)

    end subroutine f_pm_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! FS+(E) = F_SigmaPi+(E)
    ! -------------------------------------------------------------------------
    ! FS+(E) operator
    ! FS+ = FS+_p+ + FS+_s + FS+_p- + FS+_pz
    subroutine f_sp_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b, alp2, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_SigmaPi+_p+ part
        ! vsp*Q+ x VPi+_p+^*
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = pp

        ! F_SigmaPi+_s part
        ! vss0 x VPi+_s^*
        alp = params%vss0%alp
        b = params%vss0%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi = psi + pp2

        ! vss2b*rho^2 x VPi+_s^*
        alp = params%vss2b%alp
        b = params%vss2b%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi = psi + pp

        ! vss2u*t^2 x VPi+_s^*
        alp = params%vss2u%alp
        b = params%vss2u%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi = psi + pp

        ! F_SigmaPi+_p- part
        ! vsp*Q- x VPi+_p-^*
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_m_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = psi + pp

        ! F_SigmaPi+_pz part
        ! vsz*t x vpz*t*Q+
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        call f_e_operator(pp, pp2, tot_energy, alp2, alp, b2, b)
        call t_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        psi = psi + pp2

        deallocate(pp, pp2)

    end subroutine f_sp_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! FS-(E) = F_SigmaPi-(E)
    ! -------------------------------------------------------------------------
    ! auxiliary right-hand side operator VPi-_p+^*
    ! (b*E)^alp*exp(-b*E) x (wpp1*Q-^2 + wpp2**Q-^2)
    ! b = b_lhs, alp = alp_lhs
    subroutine f_VPim_p_rhs_op(psi_in, psi, tot_energy, alp_lhs, b_lhs, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy, alp_lhs, b_lhs
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! Q-^2
        call Qm2_on_psi(psi_in, pp)
        ! wpp1 * Q-^2
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_e_operator(pp2, pp3, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = pp3

        ! wpp2 * Q-^2
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_e_operator(pp2, pp, tot_energy, alp_lhs, alp, b_lhs, b)
        psi = psi + pp
        
        deallocate(pp, pp2, pp3)

    end subroutine f_VPim_p_rhs_op

    ! FS-(E) operator
    ! FS- = FS-_p+ + FS-_s + FS-_p- + FS-_pz
    subroutine f_sm_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b, alp2, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_SigmaPi-_p+ part
        ! vsp*Q+ x VPi-_p+^*
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPim_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = pp

        ! F_SigmaPi-_s part
        ! vss0 x VPi-_s^*
        alp = params%vss0%alp
        b = params%vss0%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi = psi + pp2

        ! vss2b*rho^2 x VPi-_s^*
        alp = params%vss2b%alp
        b = params%vss2b%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi = psi + pp

        ! vss2u*t^2 x VPi-_s^*
        alp = params%vss2u%alp
        b = params%vss2u%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi = psi + pp

        ! F_SigmaPi-_p- part
        ! vsp*Q- x VPi-_p- = vsp*Q- x VPi+_p+
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi = psi + pp

        ! F_SigmaPi-_pz part
        ! vsz*t x vpz*t*Qm
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        call f_e_operator(pp, pp2, tot_energy, alp2, alp, b2, b)
        call t_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        psi = psi + pp2

        deallocate(pp, pp2)

    end subroutine f_sm_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F-+(E) = F_Pi-Pi+(E)
    ! -------------------------------------------------------------------------
    ! F-+(E) operator
    ! F-+ = F-+_p+ + F-+_s + F-+_p- + F-+_pz
    subroutine f_mp_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! F_Pi-Pi+_p+ part
        ! wpp1*Q+^2 x VPi+_p+^*
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi = pp

        ! wpp2*Q+^2 x VPi+_p+^*
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi = psi + pp

        ! F_Pi-Pi+_s part
        ! vps*Q+ x VPi+_s^*
        alp = params%vps%alp
        b = params%vps%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q+ x VPi+_s^*
        alp = params%wps%alp
        b = params%wps%b
        call f_VPip_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        ! F_Pi-Pi+_p- part
        ! VPi-_p- x wpp1*Q+^2
        call Qp2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPip_p_lhs_op(pp2, pp3, tot_energy, alp, b, params)
        psi = psi + pp3

        ! VPi-_p- x wpp2*Q+^2
        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPip_p_lhs_op(pp2, pp, tot_energy, alp, b, params)
        psi = psi + pp

        ! F_Pi-Pi+_pz part
        ! vpz*t*Q+ x vpz*t*Q+
        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        call f_e_operator(pp, pp2, tot_energy, alp, alp, b, b)
        call Qp_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2, pp3)

    end subroutine f_mp_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F-S(E) = F_Pi-Sigma(E)
    ! -------------------------------------------------------------------------
    ! F-S(E) operator
    ! F-S = F-S_p+ + F-S_s + F-S_p- + F-S_pz
    subroutine f_ms_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), pp3(:,:,:,:)
        real(rp) :: alp, b, alp2, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        ! F_Pi-Sigma_p+ part
        ! wpp1*Q+^2 x vsp*Q-
        call Qm_on_psi(psi_in, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call f_e_operator(pp, pp3, tot_energy, alp2, alp, b2, b)
        call Qp2_on_psi(pp3, pp2)
        call spoly_on_psi(pp2, pp3, params%wpp%a1%coefs)
        psi = pp3

        ! wpp2*Q+^2 x vsp*Q-
        alp = params%vsp%alp
        b = params%vsp%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call f_e_operator(pp, pp3, tot_energy, alp2, alp, b2, b)
        call Qp2_on_psi(pp3, pp2)
        call spoly_on_psi(pp2, pp3, params%wpp%a2%coefs)
        psi = psi + pp3

        ! F_Pi-Sigma_s part
        ! vps*Q+ x VSigma_s^*
        alp = params%vps%alp
        b = params%vps%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q+ x VSigma_s^*
        alp = params%wps%alp
        b = params%wps%b
        call f_VSigma_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        ! F_Pi-Sigma_p- part
        ! VPi-_p- x vsp*Q+ = VPi+_p+ x vsp*Q+
        call Qp_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        alp = params%vsp%alp
        b = params%vsp%b
        call f_VPip_p_lhs_op(pp2, pp, tot_energy, alp, b, params)
        psi = psi + pp

        ! F_Pi-Sigma_p- part
        ! vpz*t*Q+ x vsz*t
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        alp = params%vsz%alp
        b = params%vsz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        call f_e_operator(pp2, pp, tot_energy, alp2, alp, b2, b)
        call Qp_on_psi(pp, pp2)
        call t_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%vpz%a%coefs)
        psi = psi + pp2

        deallocate(pp, pp2, pp3)

    end subroutine f_ms_element_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! F--(E) = F_Pi-Pi-(E)
    ! -------------------------------------------------------------------------
    ! F--(E) operator
    ! F-- = F--_p+ + F--_s + F--_p- + F--_pz
    subroutine f_mm_element_op(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp, b

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_Pi-Pi-_p+ part
        ! wpp1*Q+^2 x VPi-_p+^*
        alp = params%wpp%alp1
        b = params%wpp%b1
        call f_VPim_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi = pp

        ! wpp2*Q+^2 x VPi-_p+^*
        alp = params%wpp%alp2
        b = params%wpp%b2
        call f_VPim_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi = psi + pp

        ! F_Pi-Pi-_s part
        ! vps*Q+ x VPi-_s^*
        alp = params%vps%alp
        b = params%vps%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi = psi + pp

        ! wps*t^2*Q+ x VPi-_s^*
        alp = params%wps%alp
        b = params%wps%b
        call f_VPim_s_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi = psi + pp2

        ! F_Pi-Pi-_p- part
        ! vpp0 x VPi-_p-^* = vpp0 x VPi+_p+^*
        alp = params%vpp0%alp
        b = params%vpp0%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi = psi + pp2

        ! vpp2b1*rho^2 x VPi-_p-^* = vpp2b1*rho^2 x VPi+_p+^*
        alp = params%vpp2b%alp1
        b = params%vpp2b%b1
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi = psi + pp

        ! vpp2b2*rho^2 x VPi-_p-^* = vpp2b2*rho^2 x VPi+_p+^*
        alp = params%vpp2b%alp2
        b = params%vpp2b%b2
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi = psi + pp

        ! vpp2u*rho^2 x VPi-_p-^* = vpp2u*rho^2 x VPi+_p+^*
        alp = params%vpp2u%alp
        b = params%vpp2u%b
        call f_VPip_p_rhs_op(psi_in, pp, tot_energy, alp, b, params)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi = psi + pp

        ! F_Pi-Pi-_pz part
        ! vpz*t*Q+ x vpz*t*Q-
        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        alp = params%vpz%alp
        b = params%vpz%b
        call f_e_operator(pp, pp2, tot_energy, alp, alp, b, b)
        call Qp_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = psi + pp

        deallocate(pp, pp2)

    end subroutine f_mm_element_op
    ! #########################################################################

end module fpotential

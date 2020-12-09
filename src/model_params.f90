module model_params

    ! =========================================================================
    ! Model parameters 
    ! =========================================================================

    use envir
    use typedef
    use model_typedef

    implicit none
    ! all parameters are in atomic units
    ! masses
    real(rp), parameter :: MASS_C = 21874.66_rp
    real(rp), parameter :: MASS_0 = 29156.95_rp
    real(rp), parameter :: TOTAL_MASS = 2.0_rp * MASS_0 + MASS_C
    real(rp), parameter :: REDUCED_MASS_1 = 0.5_rp * MASS_0
    real(rp), parameter :: REDUCED_MASS_2 = 2.0_rp * MASS_C * MASS_0/TOTAL_MASS
    ! convertion factors to dimensionless normal coordinates
    ! normal coordinates (in bohrs): S1, S2, S3
    ! dimensionless coordinates: s, rho, t
    ! symmetric stretch s = S1 / X0_SYM
    ! bending rho = S2 / X0_BEND
    ! asymmetric stretch t = S3 / X0_ASYM
    ! X0_SYM = 1.0_rp / sqrt(REDUCED_MASS_1 * OMG_SYM)
    ! X0_BEND = 1.0_rp / sqrt(REDUCED_MASS_2 * OMG_BEND)
    ! X0_ASYM = 1.0_rp / sqrt(REDUCED_MASS_2 * OMG_ASYM)
    ! OMG_SYM, OMG_BEND, and OMG_ASYM are vibrational frequencies
  
    contains

    ! energy of vibrational states of neutral potential
    ! E0(ns, nt, nb) = omg_s * (ns + 1/2) + omg_t * (nt + 1/2) +
    !                   + omg_b * (nb + 1)
    real(rp) function neutral_energy(ns, nt, nb, omg_sym, omg_bend, omg_asym)
        integer, intent(in) :: ns, nt, nb
        real(rp), intent(in) :: omg_sym, omg_bend, omg_asym
        real(rp) :: energy

        energy = omg_sym * (ns + 0.5_rp)
        energy = energy + omg_asym * (nt + 0.5_rp)
        energy = energy + omg_bend * (nb + 1.0_rp)
        neutral_energy = energy

    end function neutral_energy


    subroutine get_model_parameters(model_name, model_variant, model)
        character(*), intent(in) :: model_name, model_variant
        type(TModel), intent(out) :: model
        type(TAllParams) :: all_params

        if (trim(model_name) == 'model1') then
            call init_parameters_of_model1(all_params)
            call all_params%get_params(trim(model_variant), model) 
        else
            STOP 'get_model_parameters: Uknown model name!!! STOP'
        end if

    end subroutine get_model_parameters


    ! initiate all parameters of model1
    ! model1 - first constructed model
    subroutine init_parameters_of_model1(model)
        type(TAllParams), intent(out) :: model
        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB

        model%model_name = 'model1'
        model%omg_bend = 0.004051_rp
        model%omg_sym = 2.0_rp * model%omg_bend
        model%omg_asym = 0.01131

        model%x0_sym = 1.0_rp / sqrt(REDUCED_MASS_1 * model%omg_sym)
        model%x0_bend = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_bend)        
        model%x0_asym = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_asym)

        ! Hd parameters
        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
        Ep4bA = [1.22239e-05_rp, 0.0_rp]
        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]

        model%hd_params%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, &
            & 0.0004031031_rp], 'Ep0')
        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
        model%hd_params%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
        model%hd_params%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, &
            & 2.287e-07_rp], 'Ep2u')
        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
        model%hd_params%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
        model%hd_params%Es0 = TPoly([0.3999999997_rp], 'Es0')
        model%hd_params%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
        model%hd_params%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, &
            & 4.91985e-05_rp], 'Es2u')
        model%hd_params%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es4b')
        model%hd_params%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, &
            & 3.20745e-05_rp], 'Es4u')
        model%hd_params%Es4bu = TPoly([0.0054552226_rp, -0.0003221258_rp, & 
            & -0.0001885369_rp, 1.65019e-05_rp, 3.2927e-06_rp], 'Es4bu')
        model%hd_params%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es6b')
        model%hd_params%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, &
            & 9.94117e-05_rp, 1.29946e-05_rp], 'lbd')
        ! g = 0.5 * (Ep2bA - Ep2bB)
        model%hd_params%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
        ! kappa = 0.5 * (Ep4bA - Ep4bB)
        model%hd_params%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')


        ! Vde parameters
        alpp = 0.75_rp
        alps = 0.25_rp

        ! vpp2bA
        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
            & -1.49128e-05_rp]
        bA = 5.4980455807_rp
        ! vpp2bB
        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
        bB = 33.4183177807_rp

        ! parameters
        model%vde_params%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
        model%vde_params%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, &
            & 0.5_rp * aB, alpp, bB, 'vpp2b')
        model%vde_params%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, &
            & -8.639e-07_rp], alpp, 3.38146532_rp, 'vpp2u')
        model%vde_params%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, &
            & 0.0031372557_rp], alps, 6.9267071344_rp, 'vss0')
        model%vde_params%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, &
            & -0.0003253054_rp, 0.000104089_rp, 1.40944e-05_rp], alps, &
            & 12.6179009243_rp, 'vss2b')
        model%vde_params%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, &
            & -2.49521e-05_rp], alps, 199.99999998_rp, 'vss2u')
        model%vde_params%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, &
            & -0.0001789985_rp], alps, 0.6006995528_rp, 'vps')
        model%vde_params%wps = TVdeTerm([-0.0001172378_rp, -4.7692e-05_rp, &
            & 7.7191e-06_rp], alps, 1.8082484513_rp, 'wps')
        ! wpp = 0.5 * (vpp2bA - vpp2bB)
        model%vde_params%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, &
            & alpp, bB, 'wpp')
        model%vde_params%vpz = TVdeTerm([-0.0081804927_rp, 0.0020629696_rp, &
            & 0.0001371406_rp], alpp, 20.7909476508_rp, 'vpz')
        model%vde_params%vsp = TVdeTerm([0.0859551149_rp, -0.0083547582_rp, &
            & -0.0003805445_rp, -0.0004746322_rp, 2.70596e-05_rp], alpp, &
            & 2.0416372861_rp, 'vsp')
        model%vde_params%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, & 
            & 0.0016691809_rp], alpp, 36.6514869713_rp, 'vsz')

        ! Parameters of bg eigenphases for A sym
        model%bg_params_A%a_bg = TPoly([-6.744578331_rp, -0.3910564257_rp, & 
            & 0.0525962893_rp], 'a_bg_A')
        model%bg_params_A%a_bg1b = TPoly([-0.0668158298_rp, 0.0049215327_rp, &
            & 0.0094110555_rp], 'a_bg1b_A')
        model%bg_params_A%a_bg2u = TPoly([0.0599367163_rp, -0.0057120872_rp, &
            & 0.0006029176_rp], 'a_bg2u_A')
        model%bg_params_A%b_bg = TPoly([0.0032259925_rp, -0.0114569129_rp, &
            & -0.0009872994_rp], 'b_bg_A')
        model%bg_params_A%b_bg1b = TPoly([0.0184312562_rp, 0.0005723633_rp, &
            -0.0001021741_rp], 'b_bg1b_A')
        model%bg_params_A%b_bg2u = TPoly([0.0009510617_rp, -0.0012889004_rp, &
            & 0.0001261459_rp], 'b_bg2u_A')
        model%bg_params_A%b_bg3bu = TPoly([0.0006043072_rp, -0.0001660164_rp, &
            & -6.4569e-06_rp, 9.4085e-06_rp], 'b_bg3bu_A')

        ! Parameters of bg eigenphases for B sym
        model%bg_params_B%a_bg = TPoly([-1.1584506089_rp, -0.0209939895_rp, &
            & 0.0003645316_rp], 'a_bg_B')
        model%bg_params_B%b_bg = TPoly([0.1044279949_rp, 0.0010080575_rp, &
            & -0.0001109849_rp], 'b_bg_B')
        model%bg_params_B%b_bg2b = TPoly([-0.0009084093_rp, -1.29243e-05_rp, &
            & 1.9154e-06_rp], 'b_bg2b_B')
        model%bg_params_B%b_bg2u = TPoly([0.001526973_rp, 0.0001639839_rp], &
            & 'b_bg2u_B')
    
    end subroutine init_parameters_of_model1

!    ! -------------------------------------------------------------------------
!    ! Parameters of background eigenphases for A and B symmetries
!    ! -------------------------------------------------------------------------
!    subroutine init_bg_params_A(pars)
!        type(TEigphBgA), intent(out) :: pars
!
!        pars%a_bg = TPoly([-6.744578331_rp, -0.3910564257_rp, & 
!            & 0.0525962893_rp], 'a_bg_A')
!        pars%a_bg1b = TPoly([-0.0668158298_rp, 0.0049215327_rp, &
!            & 0.0094110555_rp], 'a_bg1b_A')
!        pars%a_bg2u = TPoly([0.0599367163_rp, -0.0057120872_rp, &
!            & 0.0006029176_rp], 'a_bg2u_A')
!        pars%b_bg = TPoly([0.0032259925_rp, -0.0114569129_rp, &
!            & -0.0009872994_rp], 'b_bg_A')
!        pars%b_bg1b = TPoly([0.0184312562_rp, 0.0005723633_rp, &
!            -0.0001021741_rp], 'b_bg1b_A')
!        pars%b_bg2u = TPoly([0.0009510617_rp, -0.0012889004_rp, &
!            & 0.0001261459_rp], 'b_bg2u_A')
!        pars%b_bg3bu = TPoly([0.0006043072_rp, -0.0001660164_rp, &
!            & -6.4569e-06_rp, 9.4085e-06_rp], 'b_bg3bu_A')
!
!    end subroutine init_bg_params_A
!
!
!    subroutine init_bg_params_B(pars)
!        type(TEigphBgB), intent(out) :: pars
!
!        pars%a_bg = TPoly([-1.1584506089_rp, -0.0209939895_rp, &
!            & 0.0003645316_rp], 'a_bg_B')
!        pars%b_bg = TPoly([0.1044279949_rp, 0.0010080575_rp, &
!            & -0.0001109849_rp], 'b_bg_B')
!        pars%b_bg2b = TPoly([-0.0009084093_rp, -1.29243e-05_rp, &
!            & 1.9154e-06_rp], 'b_bg2b_B')
!        pars%b_bg2u = TPoly([0.001526973_rp, 0.0001639839_rp], 'b_bg2u_B')
!
!    end subroutine init_bg_params_B
!    ! #########################################################################
!
!    ! -------------------------------------------------------------------------
!    ! Parameters of Hd and Vde for full model
!    ! -------------------------------------------------------------------------
!    !
!    ! return parameters of resonant energy Hd term of Hamiltonian - full model
!    subroutine init_hd_params(pars)
!        type(THdParams), intent(out) :: pars
!        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
!
!        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
!        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
!        Ep4bA = [1.22239e-05_rp, 0.0_rp]
!        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]
!
!        ! parameters
!        pars%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, 0.0004031031_rp], &
!            & 'Ep0')
!        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
!        pars%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
!        pars%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, 2.287e-07_rp], 'Ep2u')
!        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
!        pars%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
!        pars%Es0 = TPoly([0.3999999997_rp], 'Es0')
!        pars%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
!            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
!        pars%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, 4.91985e-05_rp], &
!            & 'Es2u')
!        pars%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es4b')
!        pars%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, 3.20745e-05_rp], &
!            & 'Es4u')
!        pars%Es4bu = TPoly([0.0054552226_rp, -0.0003221258_rp, & 
!            & -0.0001885369_rp, 1.65019e-05_rp, 3.2927e-06_rp], 'Es4bu')
!        pars%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es6b')
!        pars%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, 9.94117e-05_rp, &
!            & 1.29946e-05_rp], 'lbd')
!        ! g = 0.5 * (Ep2bA - Ep2bB)
!        pars%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
!        ! kappa = 0.5 * (Ep4bA - Ep4bB)
!        pars%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')
!
!    end subroutine init_hd_params
!
!    ! return parameters of coupling Vde to continuum - full model
!    subroutine init_vde_params(pars)
!        type(TVdeParams), intent(out) :: pars
!        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB
!
!        alpp = 0.75_rp
!        alps = 0.25_rp
!
!        ! vpp2bA
!        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
!            -1.49128e-05_rp]
!        bA = 5.4980455807_rp
!        ! vpp2bB
!        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
!        bB = 33.4183177807_rp
!
!        ! parameters
!        pars%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
!            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
!        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
!        pars%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, 0.5_rp * aB, alpp, bB, &
!            & 'vpp2b')
!        pars%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, -8.639e-07_rp], &
!            & alpp, 3.38146532_rp, 'vpp2u')
!        pars%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, 0.0031372557_rp], &
!            & alps, 6.9267071344_rp, 'vss0')
!        pars%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, -0.0003253054_rp, &
!            & 0.000104089_rp, 1.40944e-05_rp], alps, 12.6179009243_rp, 'vss2b')
!        pars%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, -2.49521e-05_rp], &
!            & alps, 199.99999998_rp, 'vss2u')
!        pars%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, -0.0001789985_rp], &
!            & alps, 0.6006995528_rp, 'vps')
!        pars%wps = TVdeTerm([-0.0001172378_rp, -4.7692e-05_rp, 7.7191e-06_rp], &
!            & alps, 1.8082484513_rp, 'wps')
!        ! wpp = 0.5 * (vpp2bA - vpp2bB)
!        pars%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, alpp, bB, &
!            'wpp')
!        pars%vpz = TVdeTerm([-0.0081804927_rp, 0.0020629696_rp, 0.0001371406_rp], &
!            & alpp, 20.7909476508_rp, 'vpz')
!        pars%vsp = TVdeTerm([0.0859551149_rp, -0.0083547582_rp, -0.0003805445_rp, &
!            & -0.0004746322_rp, 2.70596e-05_rp], alpp, 2.0416372861_rp, 'vsp')
!        pars%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, 0.0016691809_rp], &
!            & alpp, 36.6514869713_rp, 'vsz')
!
!    end subroutine init_vde_params
!    ! #########################################################################
!
!    
!    ! -------------------------------------------------------------------------
!    ! Parameters of Hd and Vde for model with frozen asymmetric stretch
!    ! -------------------------------------------------------------------------
!    ! parameters of asymmetric stretch are set to zero
!    !
!    ! return parameters of resonant energy Hd term of Hamiltonian
!    subroutine init_hd_params_freeze_asym(pars)
!        type(THdParams), intent(out) :: pars
!        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
!
!        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
!        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
!        Ep4bA = [1.22239e-05_rp, 0.0_rp]
!        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]
!
!        ! parameters
!        pars%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, 0.0004031031_rp], &
!            & 'Ep0')
!        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
!        pars%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
!        pars%Ep2u = TPoly([0.0_rp], 'Ep2u')
!        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
!        pars%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
!        pars%Es0 = TPoly([0.3999999997_rp], 'Es0')
!        pars%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
!            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
!        pars%Es2u = TPoly([0.0_rp], 'Es2u')
!        pars%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es4b')
!        pars%Es4u = TPoly([0.0_rp], 'Es4u')
!        pars%Es4bu = TPoly([0.0_rp], 'Es4bu')
!        pars%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es6b')
!        pars%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, 9.94117e-05_rp, &
!            & 1.29946e-05_rp], 'lbd')
!        ! g = 0.5 * (Ep2bA - Ep2bB)
!        pars%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
!        ! kappa = 0.5 * (Ep4bA - Ep4bB)
!        pars%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')
!
!    end subroutine init_hd_params_freeze_asym
!
!    ! return parameters of coupling Vde to continuum
!    subroutine init_vde_params_freeze_asym(pars)
!        type(TVdeParams), intent(out) :: pars
!        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB
!
!        alpp = 0.75_rp
!        alps = 0.25_rp
!
!        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
!            -1.49128e-05_rp]
!        bA = 5.4980455807_rp
!        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
!        bB = 33.4183177807_rp
!
!        ! parameters
!        pars%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
!            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
!        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
!        pars%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, 0.5_rp * aB, alpp, bB, &
!            & 'vpp2b')
!        pars%vpp2u = TVdeTerm([0.0_rp], alpp, 3.38146532_rp, 'vpp2u')
!        pars%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, 0.0031372557_rp], &
!            & alps, 6.9267071344_rp, 'vss0')
!        pars%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, -0.0003253054_rp, &
!            & 0.000104089_rp, 1.40944e-05_rp], alps, 12.6179009243_rp, 'vss2b')
!        pars%vss2u = TVdeTerm([0.0_rp], alps, 199.99999998_rp, 'vss2u')
!        pars%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, -0.0001789985_rp], &
!            & alps, 0.6006995528_rp, 'vps')
!        pars%wps = TVdeTerm([0.0_rp], alps, 1.8082484513_rp, 'wps')
!        ! wpp = 0.5 * (vpp2bA - vpp2bB)
!        pars%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, alpp, bB, &
!            'wpp')
!        pars%vpz = TVdeTerm([0.0_rp], alpp, 20.7909476508_rp, 'vpz')
!        pars%vsp = TVdeTerm([0.0859551149_rp, -0.0083547582_rp, -0.0003805445_rp, &
!            & -0.0004746322_rp, 2.70596e-05_rp], alpp, 2.0416372861_rp, 'vsp')
!        pars%vsz = TVdeTerm([0.0_rp], alpp, 36.6514869713_rp, 'vsz')
!
!    end subroutine init_vde_params_freeze_asym
!    ! #########################################################################
!
!    ! -------------------------------------------------------------------------
!    ! Parameters of Hd and Vde with frozen bending
!    ! -------------------------------------------------------------------------
!    !
!    ! return parameters of resonant energy Hd term of Hamiltonian
!    subroutine init_hd_params_freeze_bending(pars)
!        type(THdParams), intent(out) :: pars
!        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
!
!        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
!        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
!        Ep4bA = [1.22239e-05_rp, 0.0_rp]
!        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]
!
!        ! parameters
!        pars%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, 0.0004031031_rp], &
!            & 'Ep0')
!        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
!        pars%Ep2b = TPoly([0.0_rp], 'Ep2b')
!        pars%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, 2.287e-07_rp], 'Ep2u')
!        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
!        pars%Ep4b = TPoly([0.0_rp], 'Ep4b')
!        pars%Es0 = TPoly([0.3999999997_rp], 'Es0')
!        pars%Es2b = TPoly([0.0_rp], 'Es2b')
!        pars%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, 4.91985e-05_rp], &
!            & 'Es2u')
!        pars%Es4b = TPoly([0.0_rp], 'Es4b')
!        pars%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, 3.20745e-05_rp], &
!            & 'Es4u')
!        pars%Es4bu = TPoly([0.0_rp], 'Es4bu')
!        pars%Es6b = TPoly([0.0_rp], 'Es6b')
!        pars%lbd = TPoly([0.0_rp], 'lbd')
!        ! g = 0.5 * (Ep2bA - Ep2bB)
!        pars%g = TPoly([0.0_rp], 'g')
!        ! kappa = 0.5 * (Ep4bA - Ep4bB)
!        pars%kappa = TPoly([0.0_rp], 'kappa')
!
!    end subroutine init_hd_params_freeze_bending
!
!    ! return parameters of coupling Vde to continuum
!    subroutine init_vde_params_freeze_bending(pars)
!        type(TVdeParams), intent(out) :: pars
!        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB
!
!        alpp = 0.75_rp
!        alps = 0.25_rp
!
!        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
!            -1.49128e-05_rp]
!        bA = 5.4980455807_rp
!        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
!        bB = 33.4183177807_rp
!
!        ! parameters
!        pars%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
!            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
!        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
!        pars%vpp2b = TVdeTerm2([0.0_rp], alpp, bA, [0.0_rp], alpp, bB, &
!            & 'vpp2b')
!        pars%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, -8.639e-07_rp], &
!            & alpp, 3.38146532_rp, 'vpp2u')
!        pars%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, 0.0031372557_rp], &
!            & alps, 6.9267071344_rp, 'vss0')
!        pars%vss2b = TVdeTerm([0.0_rp], alps, 12.6179009243_rp, 'vss2b')
!        pars%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, -2.49521e-05_rp], &
!            & alps, 199.99999998_rp, 'vss2u')
!        pars%vps = TVdeTerm([0.0_rp], alps, 0.6006995528_rp, 'vps')
!        pars%wps = TVdeTerm([0.0_rp], alps, 1.8082484513_rp, 'wps')
!        ! wpp = 0.5 * (vpp2bA - vpp2bB)
!        pars%wpp = TVdeTerm2([0.0_rp], alpp, bA, [0.0_rp], alpp, bB, &
!            'wpp')
!        pars%vpz = TVdeTerm([0.0_rp], alpp, 20.7909476508_rp, 'vpz')
!        pars%vsp = TVdeTerm([0.0_rp], alpp, 2.0416372861_rp, 'vsp')
!        pars%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, 0.0016691809_rp], &
!            & alpp, 36.6514869713_rp, 'vsz')
!
!    end subroutine init_vde_params_freeze_bending
!    ! #########################################################################
!
!
!    ! -------------------------------------------------------------------------
!    ! Parameters of Hd and Vde with semi-forzen bending
!    ! -------------------------------------------------------------------------
!    !
!    ! return parameters of resonant energy Hd term of Hamiltonian - full model
!    subroutine init_hd_params_semifreeze_bending(pars)
!        type(THdParams), intent(out) :: pars
!        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
!
!        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
!        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
!        Ep4bA = [1.22239e-05_rp, 0.0_rp]
!        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]
!
!        ! parameters
!        pars%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, 0.0004031031_rp], &
!            & 'Ep0')
!        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
!        pars%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
!        pars%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, 2.287e-07_rp], 'Ep2u')
!        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
!        pars%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
!        pars%Es0 = TPoly([0.3999999997_rp], 'Es0')
!        pars%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
!            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
!        pars%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, 4.91985e-05_rp], &
!            & 'Es2u')
!        pars%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es4b')
!        pars%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, 3.20745e-05_rp], &
!            & 'Es4u')
!        pars%Es4bu = TPoly([0.0054552226_rp, -0.0003221258_rp, & 
!            & -0.0001885369_rp, 1.65019e-05_rp, 3.2927e-06_rp], 'Es4bu')
!        pars%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, 1.261e-07_rp], 'Es6b')
!        pars%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, 9.94117e-05_rp, &
!            & 1.29946e-05_rp], 'lbd')
!        !pars%lbd = TPoly([0.0_rp], 'lbd')
!        ! g = 0.5 * (Ep2bA - Ep2bB)
!        !pars%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
!        pars%g = TPoly([0.0_rp], 'g')
!        ! kappa = 0.5 * (Ep4bA - Ep4bB)
!        !pars%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')
!        pars%kappa = TPoly([0.0_rp], 'kappa')
!
!    end subroutine init_hd_params_semifreeze_bending
!
!    ! return parameters of coupling Vde to continuum
!    subroutine init_vde_params_semifreeze_bending(pars)
!        type(TVdeParams), intent(out) :: pars
!        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB
!
!        alpp = 0.75_rp
!        alps = 0.25_rp
!
!        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
!            -1.49128e-05_rp]
!        bA = 5.4980455807_rp
!        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
!        bB = 33.4183177807_rp
!
!        ! parameters
!        pars%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
!            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
!        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
!        pars%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, 0.5_rp * aB, alpp, bB, &
!            & 'vpp2b')
!        !pars%vpp2b = TVdeTerm2([0.0_rp], alpp, bA, [0.0_rp], alpp, bB, &
!        !    & 'vpp2b')
!        pars%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, -8.639e-07_rp], &
!            & alpp, 3.38146532_rp, 'vpp2u')
!        pars%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, 0.0031372557_rp], &
!            & alps, 6.9267071344_rp, 'vss0')
!        pars%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, -0.0003253054_rp, &
!            & 0.000104089_rp, 1.40944e-05_rp], alps, 12.6179009243_rp, 'vss2b')
!        !pars%vss2b = TVdeTerm([0.0_rp], alps, 12.6179009243_rp, 'vss2b')
!        pars%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, -2.49521e-05_rp], &
!            & alps, 199.99999998_rp, 'vss2u')
!        pars%vps = TVdeTerm([0.0_rp], alps, 0.6006995528_rp, 'vps')
!        pars%wps = TVdeTerm([0.0_rp], alps, 1.8082484513_rp, 'wps')
!        ! wpp = 0.5 * (vpp2bA - vpp2bB)
!        pars%wpp = TVdeTerm2([0.0_rp], alpp, bA, [0.0_rp], alpp, bB, &
!            'wpp')
!        pars%vpz = TVdeTerm([0.0_rp], alpp, 20.7909476508_rp, 'vpz')
!        pars%vsp = TVdeTerm([0.0_rp], alpp, 2.0416372861_rp, 'vsp')
!        pars%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, 0.0016691809_rp], &
!            & alpp, 36.6514869713_rp, 'vsz')
!
!    end subroutine init_vde_params_semifreeze_bending
!    ! #########################################################################


end module model_params

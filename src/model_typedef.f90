module model_typedef

    ! =========================================================================
    ! Definitions of derived types for model parameters
    ! =========================================================================
    ! Define types for parameters of resonant energy Hd (THdParams), 
    !  coupling to continua Vde (TVdeParams), background eigenphases for 
    !  A symmetry (TEigphBgA), and background eigenphases for
    !  B symmetry (TEigphBgB).
    !
    ! All these sets of parameters form one model type TModel, which provides  
    !  a method to get various variants of the model, e.g. full model, model 
    !  with frozen asymmetric stretch, model with frozen bending, model with 
    !  frozen symmetric stretch and possibly other variants.

    use envir
    use typedef
    implicit none

    ! parameters of Hd resonant energy matrix of Hamiltonian
    type :: THdParams
        type(TPoly) :: Ep0
        type(TPoly) :: Ep2b
        type(TPoly) :: Ep2u
        type(TPoly) :: Ep4b
        type(TPoly) :: Es0
        type(TPoly) :: Es2b
        type(TPoly) :: Es2u
        type(TPoly) :: Es4b
        type(TPoly) :: Es4u
        type(TPoly) :: Es4bu
        type(TPoly) :: Es6b
        type(TPoly) :: lbd
        type(TPoly) :: g
        type(TPoly) :: kappa
    end type

    ! parameters of coupling matrix Vde to continua 
    type :: TVdeParams
        type(TVdeTerm) :: vpp0
        type(TVdeTerm2) :: vpp2b
        type(TVdeTerm) :: vpp2u
        type(TVdeTerm) :: vss0
        type(TVdeTerm) :: vss2b
        type(TVdeTerm) :: vss2u
        type(TVdeTerm) :: vps
        type(TVdeTerm) :: wps
        type(TVdeTerm2) :: wpp
        type(TVdeTerm) :: vpz
        type(TVdeTerm) :: vsp
        type(TVdeTerm) :: vsz
    end type

    ! parameters of background eigenphases for symmetry A
    type TEigphBgA
        type(TPoly) :: a_bg
        type(TPoly) :: a_bg1b
        type(TPoly) :: a_bg2u
        type(TPoly) :: b_bg
        type(TPoly) :: b_bg1b
        type(TPoly) :: b_bg2u
        type(TPoly) :: b_bg3bu
    end type TEigphBgA

    ! parameters of background eigenphases for symmetry B
    type TEigphBgB
        type(TPoly) :: a_bg
        type(TPoly) :: b_bg
        type(TPoly) :: b_bg2b
        type(TPoly) :: b_bg2u
    end type TEigphBgB

    ! type that gather all parameters of one model
    type :: TAllParams
        ! name of the model
        character(:), allocatable :: model_name
        ! vibrational frequencies of neutral potential
        real(rp) :: omg_sym
        real(rp) :: omg_bend
        real(rp) :: omg_asym
        ! conversion factors to dimensionaless normal coordinates
        real(rp) :: x0_sym
        real(rp) :: x0_bend
        real(rp) :: x0_asym
        ! parameters of resonant energy
        type(THdParams) :: hd_params
        ! parameters of continuum coupling
        type(TVdeParams) :: vde_params
        ! parameters of background eigenphases for A symmetry
        type(TEigphBgA) :: bg_params_A
        ! parameters of background eigenphases for B symmetry
        type(TEigphBgB) :: bg_params_B

        contains
            procedure, pass :: print => print_TAllParams
            ! get various variants of the model
            procedure, pass :: get_params
            
    end type TAllParams

    ! model parameters needed for dynamics
    type :: TModel
        ! name of the model
        character(:), allocatable :: model_name
        character(:), allocatable :: model_variant
        ! vibrational frequencies of neutral potential
        real(rp) :: omg_sym
        real(rp) :: omg_bend
        real(rp) :: omg_asym
        ! parameters of resonant energy
        type(THdParams) :: hd_params
        ! parameters of continuum coupling
        type(TVdeParams) :: vde_params

    end type TModel

    contains

    ! print parameters in TAllParams
    subroutine print_TAllParams(self, print_unit_id)
        class(TAllParams), intent(in) :: self
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A)') repeat('=', 79)
        write(id, '(2A)') 'Parameters of ', self%model_name
        write(id, '(A)') repeat('=', 79)
        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Vibrational frequencies of V0'
        write(id, '(A)') repeat('-', 79)
        write(id, '(A, F8.4)') 'omg_sym = ', self%omg_sym
        write(id, '(A, F8.4)') 'omg_bend = ', self%omg_bend
        write(id, '(A, F8.4)') 'omg_asym = ', self%omg_asym
       
        call print_hd_params(self%hd_params, print_unit_id=id)
        call print_vde_params(self%vde_params, print_unit_id=id)

        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Parameters of background - A symmetry'
        write(id, '(A)') repeat('-', 79)
        call self%bg_params_A%a_bg%print(id)
        call self%bg_params_A%a_bg1b%print(id)
        call self%bg_params_A%a_bg2u%print(id)
        call self%bg_params_A%b_bg%print(id)
        call self%bg_params_A%b_bg1b%print(id)
        call self%bg_params_A%b_bg2u%print(id)
        call self%bg_params_A%b_bg3bu%print(id)
        write(id, '(A)') repeat('#', 79)

        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Parameters of background - B symmetry'
        write(id, '(A)') repeat('-', 79)
        call self%bg_params_B%a_bg%print(id)
        call self%bg_params_B%b_bg%print(id)
        call self%bg_params_B%b_bg2b%print(id)
        call self%bg_params_B%b_bg2u%print(id)
        write(id, '(A)') repeat('#', 79)


    end subroutine print_TAllParams


    ! get various variants of the model
    ! variant so far:
    !  'full'  - full model
    !  'frozen_asym' - model with frozen asymmetric stretch
    !  'frozen_bending' - model with frozen bending
    subroutine get_params(self, variant, model)
        class(TAllParams), intent(in) :: self
        character(*), intent(in) :: variant
        type(TModel), intent(out) :: model

        model%model_name = self%model_name
        model%model_variant = variant
        model%omg_sym = self%omg_sym
        model%omg_bend = self%omg_bend
        model%omg_asym = self%omg_asym

        if (trim(variant) == 'full') then
            model%hd_params = self%hd_params
            model%vde_params = self%vde_params

        else if (trim(variant) == 'frozen_asym') then
            call freeze_asym_in_hd_params(self%hd_params, model%hd_params)
            call freeze_asym_in_vde_params(self%vde_params, model%vde_params)

        else if (trim(variant) == 'frozen_bending') then
            call freeze_bending_in_hd_params(self%hd_params, model%hd_params)
            call freeze_bending_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_sym') then
            call freeze_sym_in_hd_params(self%hd_params, model%hd_params)
            call freeze_sym_in_vde_params(self%vde_params, model%vde_params)

        else if (trim(variant) == 'frozen_sym_and_asym') then
            call freeze_sym_and_asym_in_hd_params(self%hd_params, &
                & model%hd_params)
            call freeze_sym_and_asym_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_bending_and_asym') then
            call freeze_bending_and_asym_in_hd_params(self%hd_params, &
                & model%hd_params)
            call freeze_bending_and_asym_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_asym_and_Sigma_state') then
            call freeze_asym_and_Sigma_state_in_hd_params(self%hd_params, &
                & model%hd_params)
            call freeze_asym_and_Sigma_state_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_bending_asym_and_Sigma_state') then
            call freeze_bending_asym_and_Sigma_state_in_hd_params(self%hd_params, &
                & model%hd_params)
            call freeze_bending_asym_and_Sigma_state_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_sym_asym_and_Sigma_state') then
            call freeze_sym_asym_and_Sigma_state_in_hd_params(self%hd_params, &
                & model%hd_params)
            call freeze_sym_asym_and_Sigma_state_in_vde_params(self%vde_params, &
                & model%vde_params)

        else if (trim(variant) == 'frozen_dir_coupl_and_asym') then
            call freeze_direct_coupling_and_asym(self%hd_params, model%hd_params)
            call freeze_asym_in_vde_params(self%vde_params, model%vde_params)

        else
            STOP 'TModel: Uknown model variant!!! STOP'
        end if

    end subroutine get_params

    ! extract parameters of resonant energy with frozen asymmetric
    !  stretch from full parameters
    subroutine freeze_asym_in_hd_params(hd_params, frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = hd_params%Ep2b
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = hd_params%Ep4b
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = hd_params%Es2b
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = hd_params%Es4b
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = hd_params%Es6b
        frozen_hd_params%lbd = hd_params%lbd
        frozen_hd_params%g = hd_params%g
        frozen_hd_params%kappa = hd_params%kappa

    end subroutine freeze_asym_in_hd_params

    ! extract parameters of continuum coupling with frozen asymmetric
    !  stretch from full parameters
     subroutine freeze_asym_in_vde_params(vde_params, frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = vde_params%vpp0
        frozen_vde_params%vpp2b = vde_params%vpp2b
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = vde_params%vss0
        frozen_vde_params%vss2b = vde_params%vss2b
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = vde_params%vps
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = vde_params%wpp
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = vde_params%vsp
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_asym_in_vde_params

    ! extract parameters of resonant energy with frozen bending
    !  from full parameters
    subroutine freeze_bending_in_hd_params(hd_params, frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        ! parameters
        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = TPoly([0.0_rp], 'Ep2b')
        frozen_hd_params%Ep2u = hd_params%Ep2u
        frozen_hd_params%Ep4b = TPoly([0.0_rp], 'Ep4b')
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = TPoly([0.0_rp], 'Es2b')
        frozen_hd_params%Es2u = hd_params%Es2u
        frozen_hd_params%Es4b = TPoly([0.0_rp], 'Es4b')
        frozen_hd_params%Es4u = hd_params%Es4u
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([0.0_rp], 'Es6b')
        frozen_hd_params%lbd = TPoly([0.0_rp], 'lbd')
        frozen_hd_params%g = TPoly([0.0_rp], 'g')
        frozen_hd_params%kappa = TPoly([0.0_rp], 'kappa')

    end subroutine freeze_bending_in_hd_params

    ! extract parameters of continuum coupling with frozen bending
    !  from full parameters
    subroutine freeze_bending_in_vde_params(vde_params, frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = vde_params%vpp0
        frozen_vde_params%vpp2b = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'vpp2b')
        frozen_vde_params%vpp2u = vde_params%vpp2u
        frozen_vde_params%vss0 = vde_params%vss0
        frozen_vde_params%vss2b = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2b')
        frozen_vde_params%vss2u = vde_params%vss2u
        frozen_vde_params%vps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vps')
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsp')
        frozen_vde_params%vsz = vde_params%vsz

    end subroutine freeze_bending_in_vde_params

    ! extract parameters of resonant energy with frozen symmetric
    !  stretch from full parameters
    subroutine freeze_sym_in_hd_params(hd_params, frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = TPoly([hd_params%Ep0%coefs(1)], 'Ep0')
        frozen_hd_params%Ep2b = TPoly([hd_params%Ep2b%coefs(1)], 'Ep2b')
        frozen_hd_params%Ep2u = TPoly([hd_params%Ep2u%coefs(1)], 'Ep2u')
        frozen_hd_params%Ep4b = TPoly([hd_params%Ep4b%coefs(1)], 'Ep4b')
        frozen_hd_params%Es0 = TPoly([hd_params%Es0%coefs(1)], 'Es0')
        frozen_hd_params%Es2b = TPoly([hd_params%Es2b%coefs(1)], 'Es2b')
        frozen_hd_params%Es2u = TPoly([hd_params%Es2u%coefs(1)], 'Es2u')
        frozen_hd_params%Es4b = TPoly([hd_params%Es4b%coefs(1)], 'Es4b')
        frozen_hd_params%Es4u = TPoly([hd_params%Es4u%coefs(1)], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([hd_params%Es4bu%coefs(1)], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([hd_params%Es6b%coefs(1)], 'Es6b')
        frozen_hd_params%lbd = TPoly([hd_params%lbd%coefs(1)], 'lbd')
        frozen_hd_params%g = TPoly([hd_params%g%coefs(1)], 'g')
        frozen_hd_params%kappa = TPoly([hd_params%kappa%coefs(1)], 'kappa')

    end subroutine freeze_sym_in_hd_params

    ! extract parameters of continuum coupling with frozen symmetric
    !  stretch from full parameters
     subroutine freeze_sym_in_vde_params(vde_params, frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = TVdeTerm([vde_params%vpp0%a%coefs(1)], &
            & alpp, vde_params%vpp0%b, 'vpp0')
        frozen_vde_params%vpp2b = TVdeTerm2([vde_params%vpp2b%a1%coefs(1)], &
            & alpp, vde_params%vpp2b%b1, [vde_params%vpp2b%a2%coefs(1)], &
            & alpp, vde_params%vpp2b%b2, 'vpp2b')
        frozen_vde_params%vpp2u = TVdeTerm([vde_params%vpp2u%a%coefs(1)], &
            & alpp, vde_params%vpp2u%b, 'vpp2u')
        frozen_vde_params%vss0 = TVdeTerm([vde_params%vss0%a%coefs(1)], &
            & alps, vde_params%vss0%b, 'vss0')
        frozen_vde_params%vss2b = TVdeTerm([vde_params%vss2b%a%coefs(1)], &
            & alps, vde_params%vss2b%b, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([vde_params%vss2u%a%coefs(1)], &
            & alps, vde_params%vss2u%b, 'vss2u')
        frozen_vde_params%vps = TVdeTerm([vde_params%vps%a%coefs(1)], &
            & alps, vde_params%vps%b, 'vps')
        frozen_vde_params%wps = TVdeTerm([vde_params%wps%a%coefs(1)], &
            & alps, vde_params%wps%b, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([vde_params%wpp%a1%coefs(1)], &
            & alpp, vde_params%wpp%b1, [vde_params%wpp%a2%coefs(1)], &
            & alpp, vde_params%wpp%b2, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([vde_params%vpz%a%coefs(1)], &
            & alpp, vde_params%vpz%b, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([vde_params%vsp%a%coefs(1)], &
            & alpp, vde_params%vsp%b, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([vde_params%vsz%a%coefs(1)], &
            & alpp, vde_params%vsz%b, 'vsz')

    end subroutine freeze_sym_in_vde_params

    ! extract parameters of resonant energy with frozen symmetric
    !  and asymmetric stretches from full parameters
    subroutine freeze_sym_and_asym_in_hd_params(hd_params, frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = TPoly([hd_params%Ep0%coefs(1)], 'Ep0')
        frozen_hd_params%Ep2b = TPoly([hd_params%Ep2b%coefs(1)], 'Ep2b')
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = TPoly([hd_params%Ep4b%coefs(1)], 'Ep4b')
        frozen_hd_params%Es0 = TPoly([hd_params%Es0%coefs(1)], 'Es0')
        frozen_hd_params%Es2b = TPoly([hd_params%Es2b%coefs(1)], 'Es2b')
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = TPoly([hd_params%Es4b%coefs(1)], 'Es4b')
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([hd_params%Es6b%coefs(1)], 'Es6b')
        frozen_hd_params%lbd = TPoly([hd_params%lbd%coefs(1)], 'lbd')
        frozen_hd_params%g = TPoly([hd_params%g%coefs(1)], 'g')
        frozen_hd_params%kappa = TPoly([hd_params%kappa%coefs(1)], 'kappa')

    end subroutine freeze_sym_and_asym_in_hd_params

    ! extract parameters of continuum coupling with frozen symmetric
    !  and asymmetric stretches from full parameters
     subroutine freeze_sym_and_asym_in_vde_params(vde_params, &
             & frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = TVdeTerm([vde_params%vpp0%a%coefs(1)], &
            & alpp, vde_params%vpp0%b, 'vpp0')
        frozen_vde_params%vpp2b = TVdeTerm2([vde_params%vpp2b%a1%coefs(1)], &
            & alpp, vde_params%vpp2b%b1, [vde_params%vpp2b%a2%coefs(1)], &
            & alpp, vde_params%vpp2b%b2, 'vpp2b')
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = TVdeTerm([vde_params%vss0%a%coefs(1)], &
            & alps, vde_params%vss0%b, 'vss0')
        frozen_vde_params%vss2b = TVdeTerm([vde_params%vss2b%a%coefs(1)], &
            & alps, vde_params%vss2b%b, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = TVdeTerm([vde_params%vps%a%coefs(1)], &
            & alps, vde_params%vps%b, 'vps')
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([vde_params%wpp%a1%coefs(1)], &
            & alpp, vde_params%wpp%b1, [vde_params%wpp%a2%coefs(1)], &
            & alpp, vde_params%wpp%b2, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([vde_params%vsp%a%coefs(1)], &
            & alpp, vde_params%vsp%b, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_sym_and_asym_in_vde_params


    ! extract parameters of resonant energy with frozen bending and
    !  asymmetric stretch from full parameters
    subroutine freeze_bending_and_asym_in_hd_params(hd_params, &
            & frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        ! parameters
        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = TPoly([0.0_rp], 'Ep2b')
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = TPoly([0.0_rp], 'Ep4b')
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = TPoly([0.0_rp], 'Es2b')
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = TPoly([0.0_rp], 'Es4b')
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([0.0_rp], 'Es6b')
        frozen_hd_params%lbd = TPoly([0.0_rp], 'lbd')
        frozen_hd_params%g = TPoly([0.0_rp], 'g')
        frozen_hd_params%kappa = TPoly([0.0_rp], 'kappa')

    end subroutine freeze_bending_and_asym_in_hd_params

    ! extract parameters of continuum coupling with frozen bending and
    !  asymmetric stretch from full parameters
    subroutine freeze_bending_and_asym_in_vde_params(vde_params, &
            & frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = vde_params%vpp0
        frozen_vde_params%vpp2b = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'vpp2b')
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = vde_params%vss0
        frozen_vde_params%vss2b = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vps')
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_bending_and_asym_in_vde_params

    ! extract parameters of resonant energy with frozen asymmetric
    !  stretch and no Sigma state from full parameters
    subroutine freeze_asym_and_Sigma_state_in_hd_params(hd_params, &
            & frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = hd_params%Ep2b
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = hd_params%Ep4b
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = hd_params%Es2b
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = hd_params%Es4b
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = hd_params%Es6b
        frozen_hd_params%lbd = TPoly([0.0_rp], 'lbd')
        frozen_hd_params%g = hd_params%g
        frozen_hd_params%kappa = hd_params%kappa

    end subroutine freeze_asym_and_Sigma_state_in_hd_params

    ! extract parameters of continuum coupling with frozen asymmetric
    !  stretch and no Sigma state from full parameters
     subroutine freeze_asym_and_Sigma_state_in_vde_params(vde_params, &
             & frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = vde_params%vpp0
        frozen_vde_params%vpp2b = vde_params%vpp2b
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss0')
        frozen_vde_params%vss2b = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = vde_params%vps
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = vde_params%wpp
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_asym_and_Sigma_state_in_vde_params

    ! extract parameters of resonant energy with frozen asymmetric
    !  stretch and no Sigma state from full parameters
    subroutine freeze_bending_asym_and_Sigma_state_in_hd_params(hd_params, &
            & frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = TPoly([0.0_rp], 'Ep2b')
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = TPoly([0.0_rp], 'Ep4b')
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = TPoly([0.0_rp], 'Es2b')
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = TPoly([0.0_rp], 'Es4b')
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([0.0_rp], 'Es4b')
        frozen_hd_params%lbd = TPoly([0.0_rp], 'lbd')
        frozen_hd_params%g = TPoly([0.0_rp], 'g')
        frozen_hd_params%kappa = TPoly([0.0_rp], 'g')

    end subroutine freeze_bending_asym_and_Sigma_state_in_hd_params

    ! extract parameters of continuum coupling with frozen asymmetric
    !  stretch and no Sigma state from full parameters
     subroutine freeze_bending_asym_and_Sigma_state_in_vde_params(vde_params, &
             & frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = vde_params%vpp0
        frozen_vde_params%vpp2b = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'vpp2b')
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss0')
        frozen_vde_params%vss2b = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vps')
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([0.0_rp], alpp, 1.0_rp, [0.0_rp], &
            & alpp, 1.0_rp, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_bending_asym_and_Sigma_state_in_vde_params

    ! extract parameters of resonant energy with frozen symmetric
    !  and asymmetric stretches from full parameters
    subroutine freeze_sym_asym_and_Sigma_state_in_hd_params(hd_params, frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = TPoly([hd_params%Ep0%coefs(1)], 'Ep0')
        frozen_hd_params%Ep2b = TPoly([hd_params%Ep2b%coefs(1)], 'Ep2b')
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = TPoly([hd_params%Ep4b%coefs(1)], 'Ep4b')
        frozen_hd_params%Es0 = TPoly([hd_params%Es0%coefs(1)], 'Es0')
        frozen_hd_params%Es2b = TPoly([hd_params%Es2b%coefs(1)], 'Es2b')
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = TPoly([hd_params%Es4b%coefs(1)], 'Es4b')
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = TPoly([hd_params%Es6b%coefs(1)], 'Es6b')
        frozen_hd_params%lbd = TPoly([0.0], 'lbd')
        frozen_hd_params%g = TPoly([hd_params%g%coefs(1)], 'g')
        frozen_hd_params%kappa = TPoly([hd_params%kappa%coefs(1)], 'kappa')

    end subroutine freeze_sym_asym_and_Sigma_state_in_hd_params

    ! extract parameters of continuum coupling with frozen symmetric
    !  and asymmetric stretches from full parameters
     subroutine freeze_sym_asym_and_Sigma_state_in_vde_params(vde_params, &
             & frozen_vde_params)
        type(TVdeParams), intent(in) :: vde_params
        type(TVdeParams), intent(out) :: frozen_vde_params
        real(rp) :: alpp, alps

        alpp = 0.75_rp
        alps = 0.25_rp

        frozen_vde_params%vpp0 = TVdeTerm([vde_params%vpp0%a%coefs(1)], &
            & alpp, vde_params%vpp0%b, 'vpp0')
        frozen_vde_params%vpp2b = TVdeTerm2([vde_params%vpp2b%a1%coefs(1)], &
            & alpp, vde_params%vpp2b%b1, [vde_params%vpp2b%a2%coefs(1)], &
            & alpp, vde_params%vpp2b%b2, 'vpp2b')
        frozen_vde_params%vpp2u = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpp2u')
        frozen_vde_params%vss0 = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss0')
        frozen_vde_params%vss2b = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2b')
        frozen_vde_params%vss2u = TVdeTerm([0.0_rp], alps, 1.0_rp, 'vss2u')
        frozen_vde_params%vps = TVdeTerm([vde_params%vps%a%coefs(1)], &
            & alps, vde_params%vps%b, 'vps')
        frozen_vde_params%wps = TVdeTerm([0.0_rp], alps, 1.0_rp, 'wps')
        frozen_vde_params%wpp = TVdeTerm2([vde_params%wpp%a1%coefs(1)], &
            & alpp, vde_params%wpp%b1, [vde_params%wpp%a2%coefs(1)], &
            & alpp, vde_params%wpp%b2, 'wpp')
        frozen_vde_params%vpz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vpz')
        frozen_vde_params%vsp = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsp')
        frozen_vde_params%vsz = TVdeTerm([0.0_rp], alpp, 1.0_rp, 'vsz')

    end subroutine freeze_sym_asym_and_Sigma_state_in_vde_params


    subroutine freeze_direct_coupling_and_asym(hd_params, &
            & frozen_hd_params)
        type(THdParams), intent(in) :: hd_params
        type(THdParams), intent(out) :: frozen_hd_params

        frozen_hd_params%Ep0 = hd_params%Ep0
        frozen_hd_params%Ep2b = hd_params%Ep2b
        frozen_hd_params%Ep2u = TPoly([0.0_rp], 'Ep2u')
        frozen_hd_params%Ep4b = hd_params%Ep4b
        frozen_hd_params%Es0 = hd_params%Es0
        frozen_hd_params%Es2b = hd_params%Es2b
        frozen_hd_params%Es2u = TPoly([0.0_rp], 'Es2u')
        frozen_hd_params%Es4b = hd_params%Es4b
        frozen_hd_params%Es4u = TPoly([0.0_rp], 'Es4u')
        frozen_hd_params%Es4bu = TPoly([0.0_rp], 'Es4bu')
        frozen_hd_params%Es6b = hd_params%Es6b
        frozen_hd_params%lbd = TPoly([0.0_rp], 'lbd')
        frozen_hd_params%g = TPoly([0.0_rp], 'g')
        frozen_hd_params%kappa = TPoly([0.0_rp], 'kappa')

    end subroutine freeze_direct_coupling_and_asym


    ! print info about all parameters of hd term of hamiltonian
    subroutine print_hd_params(params, print_unit_id)
        type(THdParams), intent(in) :: params
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Parameters of Hd term of Hamiltonian'
        write(id, '(A)') repeat('-', 79)
        call params%Ep0%print(id)
        call params%Ep2b%print(id)
        call params%Ep2u%print(id)
        call params%Ep4b%print(id)
        call params%Es0%print(id)
        call params%Es2b%print(id)
        call params%Es2u%print(id)
        call params%Es4b%print(id)
        call params%Es4u%print(id)
        call params%Es4bu%print(id)
        call params%Es6b%print(id)
        call params%lbd%print(id)
        call params%g%print(id)
        call params%kappa%print(id)
        write(id, '(A)') repeat('#', 79)

    end subroutine print_hd_params

    ! print info about all parameters of continuum coupling vde
    subroutine print_vde_params(params, print_unit_id)
        type(TVdeParams), intent(in) :: params
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Parameters of coupling Vde to continuum'
        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'coupling to s-wave:'
        call params%vss0%print(id)
        call params%vss2b%print(id)
        call params%vss2u%print(id)
        call params%vps%print(id)
        call params%wps%print(id)
        write(id, *)
        write(id, '(A)') 'coupling to p-wave:'
        call params%vpp0%print(id)
        call params%vpp2b%print(id)
        call params%vpp2u%print(id)
        call params%wpp%print(id)
        call params%vpz%print(id)
        call params%vsp%print(id)
        call params%vsz%print(id)
        write(id, '(A)') repeat('#', 79)

    end subroutine print_vde_params


end module model_typedef

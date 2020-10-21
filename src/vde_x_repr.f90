module vde_x_repr

    ! =========================================================================
    ! Continuum coupling operators Vde in X reprezentation
    ! =========================================================================
    ! in total twelve Vde operators acting on full wave function in x repr 
    ! three discrete states Pi+, Sigma, Pi-
    ! four electronic continua p+, s, p-, pz

    use envir
    use basis
    use model

    contains

    complex(rp) function initial_vib_fn(s, t, rho, phi)
        real(rp), intent(in) :: s, t, rho, phi

        initial_vib_fn = vib_basis_fn_x_repr(0,0,0,0, s, t, rho, phi, &
            & 1.0_rp, 1.0_rp, 1.0_rp)

    end function initial_vib_fn

    ! Vde P+ p+
    complex(rp) function vde_in_pp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        real(rp) :: hlp
        complex(rp) :: f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vpp0%eval(energy, s)
        hlp = hlp + params%vpp2b%eval(energy, s) * rho * rho
        hlp = hlp + params%vpp2u%eval(energy, s) * t * t
        vde_in_pp_x_repr = hlp * f

    end function vde_in_pp_x_repr

    ! Vde P+ s
    complex(rp) function vde_in_ps_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vps%eval(energy, s) + params%wps%eval(energy,s) * t * t
        hlp = hlp * rho * exp(-imag_i * phi)
        vde_in_ps_x_repr = hlp * f

    end function vde_in_ps_x_repr

    ! Vde P+ p-
    complex(rp) function vde_in_pm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%wpp%eval(energy, s) * rho * rho * exp(-2.0_rp*imag_i*phi)
        vde_in_pm_x_repr = hlp * f

    end function vde_in_pm_x_repr

    ! Vde P+ pz
    complex(rp) function vde_in_pz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vpz%eval(energy, s) * rho * exp(-imag_i * phi) * t
        vde_in_pz_x_repr = hlp * f

    end function vde_in_pz_x_repr

    ! Vde Sigma p+
    complex(rp) function vde_in_sp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vsp%eval(energy, s) * rho * exp(imag_i * phi)
        vde_in_sp_x_repr = hlp * f

    end function vde_in_sp_x_repr

    ! Vde Sigma s
    complex(rp) function vde_in_ss_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vss0%eval(energy, s)
        hlp = hlp + params%vss2b%eval(energy, s) * rho * rho
        hlp = hlp + params%vss2u%eval(energy, s) * t * t
        vde_in_ss_x_repr = hlp * f

    end function vde_in_ss_x_repr

    ! Vde Sigma p-
    complex(rp) function vde_in_sm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vsp%eval(energy, s) * rho * exp(-imag_i * phi)
        vde_in_sm_x_repr = hlp * f

    end function vde_in_sm_x_repr

    ! Vde Sigma pz
    complex(rp) function vde_in_sz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vsz%eval(energy, s) * t
        vde_in_sz_x_repr = hlp * f

    end function vde_in_sz_x_repr

    ! Vde Pi- p+
    complex(rp) function vde_in_mp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%wpp%eval(energy, s) * rho*rho * exp(2.0_rp*imag_i * phi)
        vde_in_mp_x_repr = hlp * f

    end function vde_in_mp_x_repr

    ! Vde Pi- s
    complex(rp) function vde_in_ms_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vps%eval(energy, s)
        hlp = hlp + params%wps%eval(energy,s) * t * t
        hlp = hlp * rho * exp(imag_i * phi)
        vde_in_ms_x_repr = hlp * f

    end function vde_in_ms_x_repr

    ! Vde Pi- p-
    complex(rp) function vde_in_mm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vpp0%eval(energy, s)
        hlp = hlp + params%vpp2b%eval(energy, s) * rho * rho
        hlp = hlp + params%vpp2u%eval(energy, s) * t * t
        vde_in_mm_x_repr = hlp * f

    end function vde_in_mm_x_repr

    ! Vde Pi- pz
    complex(rp) function vde_in_mz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        hlp = params%vpz%eval(energy, s) * rho * exp(imag_i * phi) * t
        vde_in_mz_x_repr = hlp * f

    end function vde_in_mz_x_repr

    ! Vde P+ p+^*
    complex(rp) function vde_out_pp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        real(rp) :: hlp
        complex(rp) :: f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%vpp0%eval(energy, s)
        hlp = hlp + params%vpp2b%eval(energy, s) * rho * rho
        hlp = hlp + params%vpp2u%eval(energy, s) * t * t
        vde_out_pp_x_repr = hlp * f

    end function vde_out_pp_x_repr

    ! Vde P+ s^*
    complex(rp) function vde_out_ps_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho * exp(imag_i*phi)
        hlp = hlp * (params%vps%eval(energy, s) &
            & + params%wps%eval(energy, s) * t**2)
        vde_out_ps_x_repr = hlp * f

    end function vde_out_ps_x_repr

    ! Vde P+ p-^*
    complex(rp) function vde_out_pm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho**2 * exp(2.0_rp*imag_i*phi)
        hlp = hlp * params%wpp%eval(energy, s)
        vde_out_pm_x_repr = hlp * f

    end function vde_out_pm_x_repr

    ! Vde P+ pz^*
    complex(rp) function vde_out_pz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho * exp(imag_i*phi) * t * params%vpz%eval(energy, s)
        vde_out_pz_x_repr = hlp * f

    end function vde_out_pz_x_repr

    ! Vde Sigma p+^*
    complex(rp) function vde_out_sp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho * exp(-imag_i*phi) * params%vsp%eval(energy, s)
        vde_out_sp_x_repr = hlp * f

    end function vde_out_sp_x_repr

    ! Vde Sigma s^*
    complex(rp) function vde_out_ss_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%vss0%eval(energy, s)
        hlp = hlp + params%vss2b%eval(energy, s) * rho**2
        hlp = hlp + params%vss2u%eval(energy, s) * t**2
        vde_out_ss_x_repr = hlp * f

    end function vde_out_ss_x_repr

    ! Vde Sigma p-^*
    complex(rp) function vde_out_sm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho * exp(imag_i*phi) * params%vsp%eval(energy, s)
        vde_out_sm_x_repr = hlp * f

    end function vde_out_sm_x_repr

    ! Vde Sigma pz^*
    complex(rp) function vde_out_sz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%vsz%eval(energy, s) * t
        vde_out_sz_x_repr = hlp * f

    end function vde_out_sz_x_repr

    ! Vde Pi- p+^*
    complex(rp) function vde_out_mp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%wpp%eval(energy, s) * rho**2 * exp(-2.0_rp * imag_i * phi)
        vde_out_mp_x_repr = hlp * f

    end function vde_out_mp_x_repr

    ! Vde Pi- s^*
    complex(rp) function vde_out_ms_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = rho * exp(-imag_i * phi)
        hlp = hlp * (params%vps%eval(energy, s) &
            & + params%wps%eval(energy, s) * t**2)

        vde_out_ms_x_repr = hlp * f

    end function vde_out_ms_x_repr


    ! Vde Pi- p-^*
    complex(rp) function vde_out_mm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%vpp0%eval(energy, s)
        hlp = hlp + params%vpp2b%eval(energy, s) * rho**2
        hlp = hlp + params%vpp2u%eval(energy, s) * t**2
        vde_out_mm_x_repr = hlp * f

    end function vde_out_mm_x_repr

    ! Vde Pi- pz^*
    complex(rp) function vde_out_mz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        hlp = params%vpz%eval(energy, s) * t * rho * exp(-imag_i * phi)
        vde_out_mz_x_repr = hlp * f

    end function vde_out_mz_x_repr


end module vde_x_repr

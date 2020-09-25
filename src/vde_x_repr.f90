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
    use lho

    contains

    complex(rp) function initial_vib_fn(s, t, rho, phi)
        real(rp), intent(in) :: s, t, rho, phi

        initial_vib_fn = vib_basis_fn_x_repr(0,0,0,0, s, t, rho, phi, &
            & 1.0_rp, 1.0_rp, 1.0_rp)

    end function initial_vib_fn

    ! Vde P+ p+
    complex(rp) function vde_pp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        real(rp) :: vde
        complex(rp) :: f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vpp0%eval(energy, s)
        vde = vde + params%vpp2b%eval(energy, s) * rho * rho
        vde = vde + params%vpp2u%eval(energy, s) * t * t
        vde_pp_x_repr = vde * f

    end function vde_pp_x_repr

    ! Vde P+ s
    complex(rp) function vde_ps_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vps%eval(energy, s) + params%wps%eval(energy,s) * t * t
        vde = vde * rho * exp(-imag_i * phi)
        vde_ps_x_repr = vde * f

    end function vde_ps_x_repr

    ! Vde P+ p-
    complex(rp) function vde_pm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%wpp%eval(energy, s) * rho * rho * exp(-2.0_rp*imag_i*phi)
        vde_pm_x_repr = vde * f

    end function vde_pm_x_repr

    ! Vde P+ pz
    complex(rp) function vde_pz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 1
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vpz%eval(energy, s) * rho * exp(-imag_i * phi) * t
        vde_pz_x_repr = vde * f

    end function vde_pz_x_repr

    ! Vde Sigma p+
    complex(rp) function vde_sp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vsp%eval(energy, s) * rho * exp(imag_i * phi)
        vde_sp_x_repr = vde * f

    end function vde_sp_x_repr

    ! Vde Sigma s
    complex(rp) function vde_ss_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vss0%eval(energy, s)
        vde = vde + params%vss2b%eval(energy, s) * rho * rho
        vde = vde + params%vss2u%eval(energy, s) * t * t
        vde_ss_x_repr = vde * f

    end function vde_ss_x_repr

    ! Vde Sigma p-
    complex(rp) function vde_sm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vsp%eval(energy, s) * rho * exp(-imag_i * phi)
        vde_sm_x_repr = vde * f

    end function vde_sm_x_repr

    ! Vde Sigma pz
    complex(rp) function vde_sz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vsz%eval(energy, s) * t
        vde_sz_x_repr = vde * f

    end function vde_sz_x_repr

    ! Vde Pi- p+
    complex(rp) function vde_mp_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%wpp%eval(energy, s) * rho*rho * exp(2.0_rp*imag_i * phi)
        vde_mp_x_repr = vde * f

    end function vde_mp_x_repr

    ! Vde Pi- s
    complex(rp) function vde_ms_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vps%eval(energy, s)
        vde = vde + params%wps%eval(energy,s) * t * t
        vde = vde * rho * exp(imag_i * phi)
        vde_ms_x_repr = vde * f

    end function vde_ms_x_repr

    ! Vde Pi- p-
    complex(rp) function vde_mm_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vpp0%eval(energy, s)
        vde = vde + params%vpp2b%eval(energy, s) * rho * rho
        vde = vde + params%vpp2u%eval(energy, s) * t * t
        vde_mm_x_repr = vde * f

    end function vde_mm_x_repr

    ! Vde Pi- pz
    complex(rp) function vde_mz_x_repr(psi, energy, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f
        integer :: d

        d = 3
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        vde = params%vpz%eval(energy, s) * rho * exp(imag_i * phi) * t
        vde_mz_x_repr = vde * f

    end function vde_mz_x_repr


end module vde_x_repr

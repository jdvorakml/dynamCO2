module vde_x_repr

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


    complex(rp) function vde_Pp_pp_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        real(rp) :: vde
        complex(rp) :: f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vpp0%eval(energy, s)
        vde = vde + params%vpp2b%eval(energy, s) * rho * rho
        vde = vde + params%vpp2u%eval(energy, s) * t * t
        vde_Pp_pp_x_repr = vde * f

    end function vde_Pp_pp_x_repr


    complex(rp) function vde_Pp_s_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vps%eval(energy, s) + params%wps%eval(energy,s) * t * t
        vde = vde * rho * exp(-imag_i * phi)
        vde_Pp_s_x_repr = vde * f

    end function vde_Pp_s_x_repr


    complex(rp) function vde_Pp_pm_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%wpp%eval(energy, s) * rho * rho * exp(-2.0_rp*imag_i*phi)
        vde_Pp_pm_x_repr = vde * f

    end function vde_Pp_pm_x_repr


    complex(rp) function vde_Pp_pz_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vpz%eval(energy, s) * rho * exp(-imag_i * phi) * t
        vde_Pp_pz_x_repr = vde * f

    end function vde_Pp_pz_x_repr


    complex(rp) function vde_S_pp_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vsp%eval(energy, s) * rho * exp(imag_i * phi)
        vde_S_pp_x_repr = vde * f

    end function vde_S_pp_x_repr


    complex(rp) function vde_S_s_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vss0%eval(energy, s)
        vde = vde + params%vss2b%eval(energy, s) * rho * rho
        vde = vde + params%vss2u%eval(energy, s) * t * t
        vde_S_s_x_repr = vde * f

    end function vde_S_s_x_repr


    complex(rp) function vde_S_pm_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vsp%eval(energy, s) * rho * exp(-imag_i * phi)
        vde_S_pm_x_repr = vde * f

    end function vde_S_pm_x_repr


    complex(rp) function vde_S_pz_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vsz%eval(energy, s) * t
        vde_S_pz_x_repr = vde * f

    end function vde_S_pz_x_repr


    complex(rp) function vde_Pm_pp_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%wpp%eval(energy, s) * rho*rho * exp(2.0_rp*imag_i * phi)
        vde_Pm_pp_x_repr = vde * f

    end function vde_Pm_pp_x_repr


    complex(rp) function vde_Pm_s_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vps%eval(energy, s)
        vde = vde + params%wps%eval(energy,s) * t * t
        vde = vde * rho * exp(imag_i * phi)
        vde_Pm_s_x_repr = vde * f

    end function vde_Pm_s_x_repr


    complex(rp) function vde_Pm_pm_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vpp0%eval(energy, s)
        vde = vde + params%vpp2b%eval(energy, s) * rho * rho
        vde = vde + params%vpp2u%eval(energy, s) * t * t
        vde_Pm_pm_x_repr = vde * f

    end function vde_Pm_pm_x_repr


    complex(rp) function vde_Pm_pz_x_repr(energy, s, t, rho, phi, params)
        real(rp), intent(in) :: energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: vde, f

        f = initial_vib_fn(s, t, rho, phi)
        vde = params%vpz%eval(energy, s) * rho * exp(imag_i * phi) * t
        vde_Pm_pz_x_repr = vde * f

    end function vde_Pm_pz_x_repr


end module vde_x_repr

module hd_operator_x_repr

    use envir
    use basis
    use model

    implicit none

    contains

    complex(rp) function hd_epi_x_repr(d, psi, s, t, rho, phi, params)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: s, t, rho, phi
        type(THdParams), intent(in) :: params
        complex(rp) :: f
        real(rp) :: h

        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        h = params%Ep0%eval(s)
        h = h + params%Ep2b%eval(s) * rho**2
        h = h + params%Ep2u%eval(s) * t**2
        h = h + params%Ep4b%eval(s) * rho**4

        hd_epi_x_repr = h * f

    end function hd_epi_x_repr


    complex(rp) function hd_esigma_x_repr(psi, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: s, t, rho, phi
        type(THdParams), intent(in) :: params
        complex(rp) :: f
        real(rp) :: h
        integer :: d

        d = 2
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        h = params%Es0%eval(s)
        h = h + params%Es2b%eval(s) * rho**2
        h = h + params%Es2u%eval(s) * t**2
        h = h + params%Es4b%eval(s) * rho**4
        h = h + params%Es4u%eval(s) * t**4
        h = h + params%Es4bu%eval(s) * rho**2 * t**2

        hd_esigma_x_repr = h * f

    end function hd_esigma_x_repr


end module hd_operator_x_repr

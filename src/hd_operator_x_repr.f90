module hd_operator_x_repr

    ! =========================================================================
    ! Resonant energy operator Hd in x representation
    ! =========================================================================

    use envir
    use basis
    use model_params
    use lho_operators, only: lval
    implicit none

    contains

    complex(rp) function hd_epi_x_repr(psi, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: s, t, rho, phi
        type(THdParams), intent(in) :: params
        complex(rp) :: f
        real(rp) :: h

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        h = params%Ep0%eval(s)
        h = h + params%Ep2b%eval(s) * rho**2
        h = h + params%Ep2u%eval(s) * t**2
        h = h + params%Ep4b%eval(s) * rho**4

        hd_epi_x_repr = h * f

    end function hd_epi_x_repr


    complex(rp) function hd_esigma_x_repr(psi, s, t, rho, phi, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        real(rp), intent(in) :: s, t, rho, phi
        type(THdParams), intent(in) :: params
        complex(rp) :: f
        real(rp) :: h

        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)
        h = params%Es0%eval(s)
        h = h + params%Es2b%eval(s) * rho**2
        h = h + params%Es2u%eval(s) * t**2
        h = h + params%Es4b%eval(s) * rho**4
        h = h + params%Es4u%eval(s) * t**4
        h = h + params%Es4bu%eval(s) * rho**2 * t**2
        h = h + params%Es6b%eval(s) * rho**6

        hd_esigma_x_repr = h * f

    end function hd_esigma_x_repr

    ! return <x|Hd|psi>
    subroutine hd_op_x_repr(psi, s, t, rho, phi, f, params)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: s, t, rho, phi
        complex(rp), intent(out) :: f(3)
        type(THdParams), intent(in) :: params
        complex(rp) :: g(3)
        real(rp) :: h
        integer :: d

        f = (0.0_rp, 0.0_rp)
        do d = 1, 3
            g(d) = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)
        end do

        h = params%g%eval(s) + params%kappa%eval(s) * rho**2
        ! Epi * psi_Pi+ + lbd*Q- * psi_Sigma + (g + kappa*rho^2)*Q-^2*psi_Pi-
        f(1) = hd_epi_x_repr(psi(:,:,:,:,1), s, t, rho, pi, params)
        f(1) = f(1) + params%lbd%eval(s) * rho * exp(-imag_i * phi) * g(2)
        f(1) = f(1) + h * rho**2 * exp(-2.0_rp*imag_i*phi) * g(3)
        
        ! lbd*Q+ * psi_Pi+ + E_Sigma * psi_Sigma + lbd*Q- * psi_Pi-
        f(2) = hd_esigma_x_repr(psi(:,:,:,:,2), s, t, rho, phi, params)
        f(2) = f(2) + params%lbd%eval(s) * rho * exp(imag_i*phi) * g(1)
        f(2) = f(2) + params%lbd%eval(s) * rho * exp(-imag_i*phi) * g(3)

        ! (g + kappa*rho^2)*Q-^2*psi_Pi+ + lbd*Q+*psi_Sigma + E_Pi * psi_Pi-
        f(3) = hd_epi_x_repr(psi(:,:,:,:,3), s, t, rho, phi, params)
        f(3) = f(3) + h * rho**2 * exp(2.0_rp*imag_i*phi) * g(1)
        f(3) = f(3) + params%lbd%eval(s) * rho * exp(imag_i*phi) * g(2)

    end subroutine hd_op_x_repr

end module hd_operator_x_repr

module hd_operator

    use envir
    use basis
    use model
    use psi_operators

    implicit none

    contains

    subroutine hd_epi(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        type(THdParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call spoly_on_psi(psi_in, pp, params%Ep0%coefs)
        psi = pp

        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%Ep2b%coefs)
        psi = psi + pp2

        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%Ep4b%coefs)
        psi = psi + pp

        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%Ep2u%coefs)
        psi = psi + pp2

        deallocate(pp, pp2)

    end subroutine hd_epi


    subroutine hd_esigma(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        type(THdParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), &
            & pp3(:,:,:,:)

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        call spoly_on_psi(psi_in, pp, params%Es0%coefs)
        psi = pp

        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%Es2b%coefs)
        psi = psi + pp2
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp3, params%Es4b%coefs)
        psi = psi + pp3
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp3, params%Es4bu%coefs)
        psi = psi + pp3

        call t2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%Es2u%coefs)
        psi = psi + pp2

        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%Es4u%coefs)
        psi = psi + pp

        deallocate(pp, pp2, pp3)

    end subroutine hd_esigma


    subroutine hd(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(THdParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi(:,:,:,:,1))
        allocate(pp2, mold=psi(:,:,:,:,1))

        ! Epi * psi_Pi+ + lbd*Q- * psi_Sigma + (g + kappa*rho^2)*Q-^2*psi_Pi-
        call hd_epi(psi_in(:,:,:,:,1), pp, params)
        psi(:,:,:,:,1) = pp

        call Qm_on_psi(psi_in(:,:,:,:,2), pp)
        call spoly_on_psi(pp, pp2, params%lbd%coefs)
        psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2

        call Qm2_on_psi(psi_in(:,:,:,:,3), pp)
        call spoly_on_psi(pp, pp2, params%g%coefs)
        psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2

        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%kappa%coefs)
        psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp


        ! lbd*Q+ * psi_Pi+ + E_Sigma * psi_Sigma + lbd*Q- * psi_Pi-
        call hd_esigma(psi_in(:,:,:,:,2), pp, params)
        psi(:,:,:,:,2) = pp

        call Qp_on_psi(psi_in(:,:,:,:,1), pp)
        call spoly_on_psi(pp, pp2, params%lbd%coefs)
        psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2

        call Qm_on_psi(psi_in(:,:,:,:,3), pp)
        call spoly_on_psi(pp, pp2, params%lbd%coefs)
        psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2

        ! (g + kappa*rho^2)*Q-^2*psi_Pi+ + lbd*Q+*psi_Sigma + E_Pi * psi_Pi-
        call hd_epi(psi_in(:,:,:,:,3), pp, params)
        psi(:,:,:,:,3) = pp

        call Qp2_on_psi(psi_in(:,:,:,:,1), pp)
        call spoly_on_psi(pp, pp2, params%g%coefs)
        psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2

        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%kappa%coefs)
        psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp

        call Qp_on_psi(psi_in(:,:,:,:,2), pp)
        call spoly_on_psi(pp, pp2, params%lbd%coefs)
        psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2
        
        deallocate(pp, pp2)

    end subroutine hd


end module hd_operator

module restricted_hd_operator

    ! =========================================================================
    ! Resonant energy operator Hd
    ! =========================================================================
    ! basis in symmetric and asymmetric stretches is restricted to states
    !  (nsmin, nsmax), (ntmin, ntmax), where nsmin or ntmin are not in
    !  general 0
    !
    ! resonant energy matrix Hd
    ! ___Hd____|__________ Pi+_________|____Sigma_____|_______Pi-____________
    ! ___Pi+___|           EPi             lbd*Q-        (g+kappa*rho^2)*Q-^2
    ! __Sigma__|          lbd*Q+           E_Sigma          lbd*Q-
    ! ___Pi-___|  (g+kappa*rho^2)*Q+^2     lbd*Q+             EPi
    !
    !  where EPi = Ep0 + (Ep2b + Ep4b*rho^2) * rho^2 + Ep2u * t^2,
    !        ESigma = Es0 + (Es2b + Es4b*rho^2 + Es4bu*t^2) * rho^2 + 
    !                   + (Es2u + Es4u*t^2) * t^2
    !
    ! how to run |psi> = Hd|psi_in>
    !      call restricted_hd_op(psi_in, psi, params)
    !       params = parameters of resonant energy operator
    ! #########################################################################

    use envir
    use model_params
    use lho_operators, only: lval
    use psi_operators

    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Resonant energy operator Hd
    ! -------------------------------------------------------------------------
    ! resonant energy part Hd of full Hamiltonian
    subroutine restricted_hd_op(nsmin, ntmin, nbmin, psi_in, psi, params, bmask)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi_in(nsmin:,ntmin:,nbmin:,-2:,:)
        complex(rp), intent(out) :: psi(nsmin:,ntmin:,nbmin:,-2:,:)
        type(THdParams), intent(in) :: params
        type(TBasisMask), optional, intent(in) :: bmask
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        logical :: use_mask

        psi = (0.0_rp, 0.0_rp)
        !allocate(pp, mold=psi(:,:,:,:,1))
        !allocate(pp2, mold=psi(:,:,:,:,1))
        !pp = (0.0_rp, 0.0_rp)
        !pp2 = (0.0_rp, 0.0_rp)

        if (present(bmask)) then
            use_mask = bmask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            allocate(pp, mold=psi(:,:,:,:,1))
            allocate(pp2, mold=psi(:,:,:,:,1))

            ! Epi * psi_Pi+ + lbd*Q- * psi_Sigma + (g+kappa*rho^2)*Q-^2*psi_Pi-
            call restricted_hd_epi(nsmin, ntmin, nbmin, psi_in(:,:,:,:,1), pp, &
                & params, bmask)
            !psi(:,:,:,:,1) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,1), bmask)

            call restricted_Qm_on_psi(nbmin, psi_in(:,:,:,:,2), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs, basis_mask=bmask)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,1), bmask)

            call restricted_Qm2_on_psi(nbmin, psi_in(:,:,:,:,3), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%g%coefs, basis_mask=bmask)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,1), bmask)

            call restricted_rho2_on_psi(nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, &
                & params%kappa%coefs, basis_mask=bmask)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,1), bmask)


            ! lbd*Q+ * psi_Pi+ + E_Sigma * psi_Sigma + lbd*Q- * psi_Pi-
            call restricted_hd_esigma(nsmin, ntmin, nbmin, psi_in(:,:,:,:,2), pp, &
                & params, bmask)
            !psi(:,:,:,:,2) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,2), bmask)

            call restricted_Qp_on_psi(nbmin, psi_in(:,:,:,:,1), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs, basis_mask=bmask)
            !psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,2), bmask)

            call restricted_Qm_on_psi(nbmin, psi_in(:,:,:,:,3), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs, basis_mask=bmask)
            !psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,2), bmask)

            ! (g + kappa*rho^2)*Q-^2*psi_Pi+ + lbd*Q+*psi_Sigma + E_Pi*psi_Pi-
            call restricted_hd_epi(nsmin, ntmin, nbmin, psi_in(:,:,:,:,3), pp, &
                & params, bmask)
            !psi(:,:,:,:,3) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,3), bmask)

            call restricted_Qp2_on_psi(nbmin, psi_in(:,:,:,:,1), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%g%coefs, basis_mask=bmask)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,3), bmask)

            call restricted_rho2_on_psi(nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, &
                & params%kappa%coefs, basis_mask=bmask)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,3), bmask)

            call restricted_Qp_on_psi(nbmin, psi_in(:,:,:,:,2), pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs, basis_mask=bmask)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,3), bmask)

        else
            allocate(pp, mold=psi(:,:,:,:,1))
            allocate(pp2, mold=psi(:,:,:,:,1))

            ! Epi * psi_Pi+ + lbd*Q- * psi_Sigma + (g+kappa*rho^2)*Q-^2*psi_Pi-
            call restricted_hd_epi(nsmin, ntmin, nbmin, psi_in(:,:,:,:,1), pp, params)
            !psi(:,:,:,:,1) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,1))

            call restricted_Qm_on_psi(nbmin, psi_in(:,:,:,:,2), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,1))

            call restricted_Qm2_on_psi(nbmin, psi_in(:,:,:,:,3), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, params%g%coefs)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,1))

            call restricted_rho2_on_psi(nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, &
                & params%kappa%coefs)
            !psi(:,:,:,:,1) = psi(:,:,:,:,1) + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,1))


            ! lbd*Q+ * psi_Pi+ + E_Sigma * psi_Sigma + lbd*Q- * psi_Pi-
            call restricted_hd_esigma(nsmin, ntmin, nbmin, psi_in(:,:,:,:,2), pp, &
                & params)
            !psi(:,:,:,:,2) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,2))

            call restricted_Qp_on_psi(nbmin, psi_in(:,:,:,:,1), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%lbd%coefs)
            !psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,2))

            call restricted_Qm_on_psi(nbmin, psi_in(:,:,:,:,3), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                params%lbd%coefs)
            !psi(:,:,:,:,2) = psi(:,:,:,:,2) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,2))

            ! (g + kappa*rho^2)*Q-^2*psi_Pi+ + lbd*Q+*psi_Sigma + E_Pi*psi_Pi-
            call restricted_hd_epi(nsmin, ntmin, nbmin, psi_in(:,:,:,:,3), pp, params)
            !psi(:,:,:,:,3) = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,3))

            call restricted_Qp2_on_psi(nbmin, psi_in(:,:,:,:,1), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, params%g%coefs)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,3))

            call restricted_rho2_on_psi(nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, & 
                params%kappa%coefs)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi(:,:,:,:,3))

            call restricted_Qp_on_psi(nbmin, psi_in(:,:,:,:,2), pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                params%lbd%coefs)
            !psi(:,:,:,:,3) = psi(:,:,:,:,3) + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi(:,:,:,:,3))
        end if
         
        deallocate(pp, pp2)

    end subroutine restricted_hd_op

    ! diagonal element Epi = Ep0 + Ep2b * rho^2 + Ep2u * t^2 + Ep4b * rho^4
    subroutine restricted_hd_epi(nsmin, ntmin, nbmin, psi_in, psi, params, bmask)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi_in(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,nbmin:,-2:)
        type(THdParams), intent(in) :: params
        type(TBasisMask), optional, intent(in) :: bmask
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        logical :: use_mask

        psi = (0.0_rp, 0.0_rp)
        !allocate(pp, mold=psi)
        !allocate(pp2, mold=psi)
        !pp = (0.0_rp, 0.0_rp)
        !pp2 = (0.0_rp, 0.0_rp)

        if (present(bmask)) then
            use_mask = bmask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            allocate(pp, mold=psi)
            allocate(pp2, mold=psi)

            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, pp, & 
                & params%Ep0%coefs, basis_mask=bmask)
            !psi = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi, bmask)

            call restricted_rho2_on_psi(nbmin, psi_in, pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Ep2b%coefs, basis_mask=bmask)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi, bmask)

            call restricted_rho2_on_psi(nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, & 
                & params%Ep4b%coefs, basis_mask=bmask)
            !psi = psi + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi, bmask)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, pp, &
                & basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Ep2u%coefs, basis_mask=bmask)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi, bmask)

        else
            allocate(pp, mold=psi)
            allocate(pp2, mold=psi)

            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, pp, & 
                & params%Ep0%coefs)
            !psi = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi)

            call restricted_rho2_on_psi(nbmin, psi_in, pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Ep2b%coefs)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi)

            call restricted_rho2_on_psi(nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, & 
                & params%Ep4b%coefs)
            !psi = psi + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%Ep2u%coefs)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi)
        end if

        deallocate(pp, pp2)

    end subroutine restricted_hd_epi

    ! diagonal element Esigma = Es0 + Es2b * rho^2 + Es2u * t^2 + Es4b * rho^4
    !                            + Es4u * t^4 + Es4bu * rho^2 * t^2
    subroutine restricted_hd_esigma(nsmin, ntmin, nbmin, psi_in, psi, params, bmask)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi_in(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,nbmin:,-2:)
        type(THdParams), intent(in) :: params
        type(TBasisMask), optional, intent(in) :: bmask
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:), &
            & pp3(:,:,:,:)
        logical :: use_mask

        psi = (0.0_rp, 0.0_rp)
       ! allocate(pp, mold=psi)
       ! allocate(pp2, mold=psi)
       ! allocate(pp3, mold=psi)
       ! pp = (0.0_rp, 0.0_rp)
       ! pp2 = (0.0_rp, 0.0_rp)
       ! pp3 = (0.0_rp, 0.0_rp)

        if (present(bmask)) then
            use_mask = bmask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            allocate(pp, mold=psi)
            allocate(pp2, mold=psi)
            allocate(pp3, mold=psi)
 
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, pp, &
                & params%Es0%coefs, basis_mask=bmask)
            !psi = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi, bmask)

            call restricted_rho2_on_psi(nbmin, psi_in, pp, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Es2b%coefs, basis_mask=bmask)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi, bmask)

            call restricted_rho2_on_psi(nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp3, &
                & params%Es4b%coefs, basis_mask=bmask)
            !psi = psi + pp3
            call restricted_add_vib1_to_vib2(nbmin, pp3, psi, bmask)

            call restricted_rho2_on_psi(nbmin, pp2, pp3, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp3, pp2, &
                & params%Es6b%coefs, basis_mask=bmask)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi, bmask)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp3, & 
                & params%Es4bu%coefs, basis_mask=bmask)
            !psi = psi + pp3
            call restricted_add_vib1_to_vib2(nbmin, pp3, psi, bmask)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, pp, &
                & basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Es2u%coefs, basis_mask=bmask)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi, bmask)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, pp, pp2, basis_mask=bmask)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, & 
                & params%Es4u%coefs, basis_mask=bmask)
            !psi = psi + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi, bmask)

        else
            allocate(pp, mold=psi)
            allocate(pp2, mold=psi)
            allocate(pp3, mold=psi)

            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, pp, &
                & params%Es0%coefs)
            !psi = pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi)

            call restricted_rho2_on_psi(nbmin, psi_in, pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, & 
                & params%Es2b%coefs)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi)

            call restricted_rho2_on_psi(nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp3, &
                & params%Es4b%coefs)
            !psi = psi + pp3
            call restricted_add_vib1_to_vib2(nbmin, pp3, psi)

            call restricted_rho2_on_psi(nbmin, pp2, pp3)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp3, pp2, &
                & params%Es6b%coefs)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp3, &
                & params%Es4bu%coefs)
            !psi = psi + pp3
            call restricted_add_vib1_to_vib2(nbmin, pp3, psi)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, pp)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp, pp2, &
                & params%Es2u%coefs)
            !psi = psi + pp2
            call restricted_add_vib1_to_vib2(nbmin, pp2, psi)

            call restricted_t2_on_psi(nsmin, ntmin, nbmin, pp, pp2)
            call restricted_spoly_on_psi(nsmin, ntmin, nbmin, pp2, pp, &
                & params%Es4u%coefs)
            !psi = psi + pp
            call restricted_add_vib1_to_vib2(nbmin, pp, psi)
        end if

        deallocate(pp, pp2, pp3)

    end subroutine restricted_hd_esigma
    ! #########################################################################

end module restricted_hd_operator

module h0_and_hd

    ! =========================================================================
    ! Neutral Hamiltonian H0 and Resonant energy Hd
    ! =========================================================================
    ! implement operators (E-H0) and Hd
    !
    ! how to run |psi> = (E-H0)|psi_in>
    !  1) first precalculate energy term for given energy E (tot_energy), i.e.
    !      call precalc_h0_energies(tot_energy, ns, nt, nb)
    !       ns = number of symmetric stretch states
    !       nt = number of asymmetric stretch states
    !       nb = number of bending states
    !  2) apply (E-H0) on vector - |psi> = (E-H0)|psi_in>
    !      call emh0_op(psi_in, psi)
    !
    ! how to run |psi> = Hd|psi_in>
    !      call hd_op(psi_in, psi, params)
    !       params = parameters of resonant energy matrix
    ! #########################################################################

    use envir
    use model_params
    use lho_operators, only: lval
    use psi_operators

    implicit none

    ! store precalculated energies E - E(ns,nt,nb) for (E-H0) operator
    real(rp), allocatable, save, private :: aux_h0_energies(:,:,:)

    contains

    ! energy of vibrational states of neutral potential
    ! E0(ns, nt, nb) = omg_s * (ns + 1/2) + omg_t * (nt + 1/2) +
    !                   + omg_b * (nb + 1)
    real(rp) function neutral_energy(ns, nt, nb)
        integer, intent(in) :: ns, nt, nb
        real(rp) :: energy

        energy = OMG_SYM * (ns + 0.5_rp)
        energy = energy + OMG_ASYM * (nt + 0.5_rp)
        energy = energy + OMG_BEND * (nb + 1.0_rp)
        neutral_energy = energy

    end function neutral_energy

    ! -------------------------------------------------------------------------
    ! Neutral Hamiltonian H0
    ! -------------------------------------------------------------------------
    ! precalculate array of energies E - E0(ns,nt,nb) for given total energy E
    subroutine precalc_h0_energies(tot_energy, ns, nt, nb)
        real(rp), intent(in) :: tot_energy
        integer, intent(in) :: ns, nt, nb
        integer :: is, it, ib

        if (allocated(aux_h0_energies)) deallocate(aux_h0_energies)
        allocate(aux_h0_energies(0:ns-1, 0:nt-1, 0:nb-1))

        do ib = 0, nb - 1
            do it = 0, nt - 1
                do is = 0, ns - 1
                    aux_h0_energies(is,it,ib) = tot_energy &
                        & - neutral_energy(is, it, ib)
                end do
            end do
        end do

    end subroutine precalc_h0_energies

    ! (E - H0) operator
    subroutine emh0_op(psi_in, psi)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)

        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            psi(is,it,ib,lb,d) = aux_h0_energies(is,it,ib) &
                                & * psi_in(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine emh0_op

    ! neutral Hamiltonian H0 - not used
    subroutine h0(psi_in, psi)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(rp) :: energy
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            energy = neutral_energy(is, it, ib)
                            psi(is,it,ib,lb,d) = energy * psi_in(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine h0
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Resonant energy Hd
    ! -------------------------------------------------------------------------
    ! resonant energy part of Hamiltonian Hd
    subroutine hd_op(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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

    end subroutine hd_op

    ! diagonal element Epi = Ep0 + Ep2b * rho^2 + Ep2u * t^2 + Ep4b * rho^4
    subroutine hd_epi(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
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

    ! diagonal element Esigma = Es0 + Es2b * rho^2 + Es2u * t^2 + Es4b * rho^4
    !                            + Es4u * t^4 + Es4bu * rho^2 * t^2
    subroutine hd_esigma(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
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
    ! #########################################################################

end module h0_and_hd

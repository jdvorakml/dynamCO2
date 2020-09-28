module hd_operator

    use envir
    use basis
    use model
    use psi_operators

    implicit none

    contains

    subroutine hd_epi(d, psi_in, psi, params)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(THdParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call spoly_on_psi(d, psi_in, pp, params%Ep0%coefs)
        psi = pp

        call rho2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%Ep2b%coefs)
        psi = psi + pp2

        call rho2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%Ep4b%coefs)
        psi = psi + pp

        call t2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%Ep2u%coefs)
        psi = psi + pp2

        deallocate(pp, pp2)

    end subroutine hd_epi


    subroutine hd_esigma(psi_in, psi, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(THdParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:), &
            & pp3(:,:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)
        allocate(pp3, mold=psi)

        call spoly_on_psi(d, psi_in, pp, params%Es0%coefs)
        psi = pp

        call rho2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%Es2b%coefs)
        psi = psi + pp2
        call rho2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp3, params%Es4b%coefs)
        psi = psi + pp3
        call t2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp3, params%Es4bu%coefs)
        psi = psi + pp3

        call t2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%Es2u%coefs)
        psi = psi + pp2

        call t2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%Es4u%coefs)
        psi = psi + pp

        deallocate(pp, pp2, pp3)

    end subroutine hd_esigma


  !  subroutine hd(psi_in, psi, params)
  !      complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
  !      complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
  !      type(THdParams), intent(in) :: params
  !      complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:), &
  !          & pp3(:,:,:,:,:)
  !      integer :: d

  !      psi = (0.0_rp, 0.0_rp)
  !      allocate(pp, mold=psi)
  !      allocate(pp2, mold=psi)
  !      allocate(pp3, mold=psi)

  !      ! Epi * psi_Pi+ + lbd*Q- * psi_Sigma + (g + kappa*rho^2)*Q-^2*psi_Pi-
  !      call hd_epi(1, psi_in, pp, params)
  !      psi(:,:,:,:,1) = pp(:,:,:,:,1)

  !      call Qm_on_psi(2, psi_in, pp)
  !      call spoly_on_psi(d, 

  !      deallocate(pp, pp2, pp3)

  !  end subroutine hd


end module hd_operator

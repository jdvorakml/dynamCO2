module vde

    use envir
    use basis
    use model
    use psi_operators

    implicit none

    contains

    subroutine vde_Pp_pp(energy, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: phi(:,:,:,:,:), pp(:,:,:,:,:), &
            & pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(phi, mold=psi)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        phi = (0.0_rp, 0.0_rp)
        phi(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call spoly_on_psi(d, phi, pp, params%vpp0%a%coefs)
        psi = psi + params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(d, phi, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2b%a1%coefs)
        psi = psi + params%vpp2b%eval_epart1(energy) * pp2

        call spoly_on_psi(d, pp, pp2, params%vpp2b%a2%coefs)
        psi = psi + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(d, phi, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2u%a%coefs)
        psi = psi + params%vpp2u%eval_epart(energy) * pp2

        deallocate(phi, pp, pp2)

    end subroutine vde_Pp_pp


    subroutine vde_Pp_s(energy, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: phi(:,:,:,:,:), pp(:,:,:,:,:), &
            & pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(phi, mold=psi)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        phi = (0.0_rp, 0.0_rp)
        phi(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call Qm_on_psi(d, phi, pp)
        call spoly_on_psi(d, pp, pp2, params%vps%a%coefs)
        psi = params%vps%eval_epart(energy) * pp2

        call t2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%wps%a%coefs)
        psi = psi + params%wps%eval_epart(energy) * pp

        deallocate(phi, pp, pp2)

    end subroutine vde_Pp_s



    subroutine vde_Pp_pz(energy, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: phi(:,:,:,:,:), pp(:,:,:,:,:), &
            & pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(phi, mold=psi)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        phi = (0.0_rp, 0.0_rp)
        phi(0,0,0,0, d) = (1.0_rp, 0.0_rp)

        call t_on_psi(d, phi, pp)
        call Qm_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, psi, params%vpz%a%coefs)

        psi = psi * params%vpz%eval_epart(energy)

        deallocate(phi, pp, pp2)

    end subroutine vde_Pp_pz


end module vde

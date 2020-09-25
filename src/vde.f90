module vde

    ! =========================================================================
    ! Continuum coupling operators Vde
    ! =========================================================================
    ! in total twelve Vde operators acting on full wave function
    ! three discrete states Pi+, Sigma, Pi-
    ! four electronic continua p+, s, p-, pz

    use envir
    use basis
    use model
    use psi_operators

    implicit none

    contains

    ! Vde Pi+ p+
    subroutine vde_pp(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call spoly_on_psi(d, psi_in, pp, params%vpp0%a%coefs)
        psi = psi + params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2b%a1%coefs)
        psi = psi + params%vpp2b%eval_epart1(energy) * pp2

        call spoly_on_psi(d, pp, pp2, params%vpp2b%a2%coefs)
        psi = psi + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2u%a%coefs)
        psi = psi + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_pp

    ! Vde Pi+ s
    subroutine vde_ps(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qm_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vps%a%coefs)
        psi = params%vps%eval_epart(energy) * pp2

        call t2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%wps%a%coefs)
        psi = psi + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_ps

    ! Vde Pi+ p-
    subroutine vde_pm(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qm2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%wpp%a1%coefs)
        psi = params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(d, pp, pp2, params%wpp%a2%coefs)
        psi = psi + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_pm

    ! Vde Pi+ pz
    subroutine vde_pz(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call t_on_psi(d, psi_in, pp)
        call Qm_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, psi, params%vpz%a%coefs)

        psi = psi * params%vpz%eval_epart(energy)

        deallocate(pp, pp2)

    end subroutine vde_pz

    ! Vde Sigma p+ 
    subroutine vde_sp(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qp_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vsp%a%coefs)
        psi = params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sp

    ! Vde Sigma s 
    subroutine vde_ss(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call spoly_on_psi(d, psi_in, pp, params%vss0%a%coefs)
        psi = params%vss0%eval_epart(energy) * pp

        call rho2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vss2b%a%coefs)
        psi = psi + params%vss2b%eval_epart(energy) * pp2

        call t2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vss2u%a%coefs)
        psi = psi + params%vss2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_ss

    ! Vde Sigma p- 
    subroutine vde_sm(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qm_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vsp%a%coefs)
        psi = params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sm

    ! Vde Sigma pz 
    subroutine vde_sz(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call t_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vsz%a%coefs)
        psi = params%vsz%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sz

    ! Vde Pi- p+
    subroutine vde_mp(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qp2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%wpp%a1%coefs)
        psi = params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(d, pp, pp2, params%wpp%a2%coefs)
        psi = psi + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_mp

    ! Vde Pi- s
    subroutine vde_ms(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qp_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vps%a%coefs)
        psi = params%vps%eval_epart(energy) * pp2

        call t2_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%wps%a%coefs)
        psi = psi + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_ms

    ! Vde Pi- p-
    subroutine vde_mm(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call spoly_on_psi(d, psi_in, pp, params%vpp0%a%coefs)
        psi = params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2b%a1%coefs)
        psi = psi + params%vpp2b%eval_epart1(energy) * pp2

        call spoly_on_psi(d, pp, pp2, params%vpp2b%a2%coefs)
        psi = psi + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(d, psi_in, pp)
        call spoly_on_psi(d, pp, pp2, params%vpp2u%a%coefs)
        psi = psi + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_mm

    ! Vde Pi- pz
    subroutine vde_mz(energy, psi_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:), pp2(:,:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call t_on_psi(d, psi_in, pp)
        call Qp_on_psi(d, pp, pp2)
        call spoly_on_psi(d, pp2, pp, params%vpz%a%coefs)
        psi = params%vpz%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_mz


end module vde

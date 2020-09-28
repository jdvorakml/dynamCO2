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
    subroutine vde_pp(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call spoly_on_psi(vib_in, pp, params%vpp0%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_pp

    ! Vde Pi+ s
    subroutine vde_ps(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qm_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        psi(:,:,:,:,d) = params%vps%eval_epart(energy) * pp2

        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_ps

    ! Vde Pi+ p-
    subroutine vde_pm(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qm2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        psi(:,:,:,:,d) = params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_pm

    ! Vde Pi+ pz
    subroutine vde_pz(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call t_on_psi(vib_in, pp)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)

        psi(:,:,:,:,d) = pp * params%vpz%eval_epart(energy)

        deallocate(pp, pp2)

    end subroutine vde_pz

    ! Vde Sigma p+ 
    subroutine vde_sp(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qp_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        psi(:,:,:,:,d) = params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sp

    ! Vde Sigma s 
    subroutine vde_ss(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call spoly_on_psi(vib_in, pp, params%vss0%a%coefs)
        psi(:,:,:,:,d) = params%vss0%eval_epart(energy) * pp

        call rho2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2b%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vss2b%eval_epart(energy) * pp2

        call t2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vss2u%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vss2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_ss

    ! Vde Sigma p- 
    subroutine vde_sm(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qm_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        psi(:,:,:,:,d) = params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sm

    ! Vde Sigma pz 
    subroutine vde_sz(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call t_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        psi(:,:,:,:,d) = params%vsz%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_sz

    ! Vde Pi- p+
    subroutine vde_mp(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qp2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        psi(:,:,:,:,d) = params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_mp

    ! Vde Pi- s
    subroutine vde_ms(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call Qp_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        psi(:,:,:,:,d) = params%vps%eval_epart(energy) * pp2

        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_ms

    ! Vde Pi- p-
    subroutine vde_mm(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call spoly_on_psi(vib_in, pp, params%vpp0%a%coefs)
        psi(:,:,:,:,d) = params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_mm

    ! Vde Pi- pz
    subroutine vde_mz(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        psi(:,:,:,:,d) = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_in)
        allocate(pp2, mold=vib_in)

        call t_on_psi(vib_in, pp)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi(:,:,:,:,d) = params%vpz%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_mz


end module vde

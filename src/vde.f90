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

    ! =========================================================================
    ! Vde on initial vibrational wave function - entry amplitudes
    ! =========================================================================
    ! Vde_in: |vib> --> Vde|d>|vib>
    ! energy = electron energy
    ! incoming electron is described by e_state ('p+', 's', 'p-' or 'pz' wave) 
    !  and is captured into a discrete state d_state ('Pi+', 'Sigma', 'Pi-')
    subroutine vde_in(energy, d_state, e_state, vib_in, psi, params)
        real(rp), intent(in) :: energy
        character(*), intent(in) :: d_state, e_state
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
        type(TVdeParams), intent(in) :: params

        select case (d_state)
            case ('Pi+')
                select case (e_state)
                    case ('p+')
                        call vde_in_pp(energy, vib_in, psi, params)
                    case ('s')
                        call vde_in_ps(energy, vib_in, psi, params)
                    case ('p-')
                        call vde_in_pm(energy, vib_in, psi, params)
                    case ('pz')
                        call vde_in_pz(energy, vib_in, psi, params)
                    case default
                        STOP 'vde_in: Uknown e_state! STOP...'
                end select

            case ('Sigma')
                select case (e_state)
                    case ('p+')
                        call vde_in_sp(energy, vib_in, psi, params)
                    case ('s')
                        call vde_in_ss(energy, vib_in, psi, params)
                    case ('p-')
                        call vde_in_sm(energy, vib_in, psi, params)
                    case ('pz')
                        call vde_in_sz(energy, vib_in, psi, params)
                    case default
                        STOP 'vde_in: Uknown e_state! STOP...'
                end select

            case ('Pi-')
                select case (e_state)
                    case ('p+')
                        call vde_in_mp(energy, vib_in, psi, params)
                    case ('s')
                        call vde_in_ms(energy, vib_in, psi, params)
                    case ('p-')
                        call vde_in_mm(energy, vib_in, psi, params)
                    case ('pz')
                        call vde_in_mz(energy, vib_in, psi, params)
                    case default
                        STOP 'vde_in: Uknown e_state! STOP...'
                end select

            case default
                STOP 'vde_in: Uknown d_state! STOP...'
        end select

    end subroutine vde_in


    ! Vde Pi+ p+
    subroutine vde_in_pp(energy, vib_in, psi, params)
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
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart1(energy)* pp2

        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart2(energy)* pp2

        call t2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_in_pp

    ! Vde Pi+ s
    subroutine vde_in_ps(energy, vib_in, psi, params)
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

    end subroutine vde_in_ps

    ! Vde Pi+ p-
    subroutine vde_in_pm(energy, vib_in, psi, params)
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

    end subroutine vde_in_pm

    ! Vde Pi+ pz
    subroutine vde_in_pz(energy, vib_in, psi, params)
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

    end subroutine vde_in_pz

    ! Vde Sigma p+ 
    subroutine vde_in_sp(energy, vib_in, psi, params)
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

    end subroutine vde_in_sp

    ! Vde Sigma s 
    subroutine vde_in_ss(energy, vib_in, psi, params)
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

    end subroutine vde_in_ss

    ! Vde Sigma p- 
    subroutine vde_in_sm(energy, vib_in, psi, params)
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

    end subroutine vde_in_sm

    ! Vde Sigma pz 
    subroutine vde_in_sz(energy, vib_in, psi, params)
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

    end subroutine vde_in_sz

    ! Vde Pi- p+
    subroutine vde_in_mp(energy, vib_in, psi, params)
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

    end subroutine vde_in_mp

    ! Vde Pi- s
    subroutine vde_in_ms(energy, vib_in, psi, params)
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

    end subroutine vde_in_ms

    ! Vde Pi- p-
    subroutine vde_in_mm(energy, vib_in, psi, params)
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
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart1(energy)* pp2

        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2b%eval_epart2(energy)* pp2

        call t2_on_psi(vib_in, pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        psi(:,:,:,:,d) = psi(:,:,:,:,d) + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_in_mm

    ! Vde Pi- pz
    subroutine vde_in_mz(energy, vib_in, psi, params)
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

    end subroutine vde_in_mz
    ! #########################################################################

    ! =========================================================================
    ! Vde on full wave function - exit amplitudes
    ! =========================================================================
    ! Vde_out: |psi> --> Vde^*<d|psi> (result is a state in vibrational space)
    ! energy = electron energy
    ! outgoing electron is described by e_state ('p+', 's', 'p-' or 'pz' wave) 
    !  and is released from a discrete state d_state ('Pi+', 'Sigma', 'Pi-')
    subroutine vde_out(energy, d_state, e_state, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        character(*), intent(in) :: d_state, e_state
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params

        select case (d_state)
            case ('Pi+')
                select case (e_state)
                    case ('p+')
                        call vde_out_pp(energy, psi_in, vib_out, params)
                    case ('s')
                        call vde_out_ps(energy, psi_in, vib_out, params)
                    case ('p-')
                        call vde_out_pm(energy, psi_in, vib_out, params)
                    case ('pz')
                        call vde_out_pz(energy, psi_in, vib_out, params)
                    case default
                        STOP 'vde_out: Uknown e_state! STOP...'
                end select

            case ('Sigma')
                select case (e_state)
                    case ('p+')
                        call vde_out_sp(energy, psi_in, vib_out, params)
                    case ('s')
                        call vde_out_ss(energy, psi_in, vib_out, params)
                    case ('p-')
                        call vde_out_sm(energy, psi_in, vib_out, params)
                    case ('pz')
                        call vde_out_sz(energy, psi_in, vib_out, params)
                    case default
                        STOP 'vde_out: Uknown e_state! STOP...'
                end select

            case ('Pi-')
                select case (e_state)
                    case ('p+')
                        call vde_out_mp(energy, psi_in, vib_out, params)
                    case ('s')
                        call vde_out_ms(energy, psi_in, vib_out, params)
                    case ('p-')
                        call vde_out_mm(energy, psi_in, vib_out, params)
                    case ('pz')
                        call vde_out_mz(energy, psi_in, vib_out, params)
                    case default
                        STOP 'vde_out: Uknown e_state! STOP...'
                end select

            case default
                STOP 'vde_out: Uknown d_state! STOP...'
        end select

    end subroutine vde_out

    ! Vde Pi+ p+^*
    subroutine vde_out_pp(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call spoly_on_psi(psi_in(:,:,:,:,d), pp, params%vpp0%a%coefs)
        vib_out = vib_out + params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        vib_out = vib_out + params%vpp2b%eval_epart1(energy) * pp2

        call rho2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        vib_out = vib_out + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(psi_in(:,:,:,:,d) , pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        vib_out = vib_out  + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_pp

    ! Vde Pi+ s^*
    subroutine vde_out_ps(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qp_on_psi(psi_in(:,:,:,:,d), pp)

        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        vib_out = vib_out + params%vps%eval_epart(energy) * pp2

        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        vib_out = vib_out + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_out_ps

    ! Vde Pi+ p-^*
    subroutine vde_out_pm(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qp2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        vib_out = vib_out + params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        vib_out = vib_out + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_pm

    ! Vde Pi+ pz^*
    subroutine vde_out_pz(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 1
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qp_on_psi(psi_in(:,:,:,:,d), pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        vib_out = vib_out + params%vpz%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_out_pz

    ! Vde Sigma p+^*
    subroutine vde_out_sp(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qm_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        vib_out = vib_out + params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_sp

    ! Vde Sigma s^*
    subroutine vde_out_ss(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)
        
        call spoly_on_psi(psi_in(:,:,:,:,d), pp, params%vss0%a%coefs)
        vib_out = vib_out + params%vss0%eval_epart(energy) * pp

        call rho2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vss2b%a%coefs)
        vib_out = vib_out + params%vss2b%eval_epart(energy) * pp2

        call t2_on_psi(psi_in(:,:,:,:,d) , pp)
        call spoly_on_psi(pp, pp2, params%vss2u%a%coefs)
        vib_out = vib_out + params%vss2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_ss

    ! Vde Sigma p-^*
    subroutine vde_out_sm(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qp_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vsp%a%coefs)
        vib_out = vib_out + params%vsp%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_sm

    ! Vde Sigma pz^*
    subroutine vde_out_sz(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 2
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call t_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)
        vib_out = vib_out + params%vsz%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_sz


    ! Vde Pi- p+^*
    subroutine vde_out_mp(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qm2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%wpp%a1%coefs)
        vib_out = vib_out + params%wpp%eval_epart1(energy) * pp2

        call spoly_on_psi(pp, pp2, params%wpp%a2%coefs)
        vib_out = vib_out + params%wpp%eval_epart2(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_mp

    ! Vde Pi- s^*
    subroutine vde_out_ms(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qm_on_psi(psi_in(:,:,:,:,d), pp)

        call spoly_on_psi(pp, pp2, params%vps%a%coefs)
        vib_out = vib_out + params%vps%eval_epart(energy) * pp2

        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wps%a%coefs)
        vib_out = vib_out + params%wps%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_out_ms

    ! Vde Pi- p-^*
    subroutine vde_out_mm(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call spoly_on_psi(psi_in(:,:,:,:,d), pp, params%vpp0%a%coefs)
        vib_out = vib_out + params%vpp0%eval_epart(energy) * pp

        call rho2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a1%coefs)
        vib_out = vib_out + params%vpp2b%eval_epart1(energy) * pp2

        call rho2_on_psi(psi_in(:,:,:,:,d), pp)
        call spoly_on_psi(pp, pp2, params%vpp2b%a2%coefs)
        vib_out = vib_out + params%vpp2b%eval_epart2(energy) * pp2

        call t2_on_psi(psi_in(:,:,:,:,d) , pp)
        call spoly_on_psi(pp, pp2, params%vpp2u%a%coefs)
        vib_out = vib_out  + params%vpp2u%eval_epart(energy) * pp2

        deallocate(pp, pp2)

    end subroutine vde_out_mm

    ! Vde Pi- pz^*
    subroutine vde_out_mz(energy, psi_in, vib_out, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-lb_max:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        vib_out = (0.0_rp, 0.0_rp)
        allocate(pp, mold=vib_out)
        allocate(pp2, mold=vib_out)

        call Qm_on_psi(psi_in(:,:,:,:,d), pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        vib_out = vib_out + params%vpz%eval_epart(energy) * pp

        deallocate(pp, pp2)

    end subroutine vde_out_mz
    ! #########################################################################


end module vde

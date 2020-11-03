module vde

    ! =========================================================================
    ! Continuum coupling operators Vde
    ! =========================================================================
    ! in total twelve Vde operators acting on full wave function
    ! three discrete states Pi+, Sigma, Pi-
    ! four electronic continua p+, s, p-, pz 
    ! that implies 12 different initial vectors b for Ax = b

    ! e^- + CO2(Sigma_g^+, vi=0) -> CO2^- -> e^- + CO2(Sigma_g^+, vf)
    ! The symmetry of the full wave function is given by the incoming electron
    ! since the molecule is in its initial vibrational state, which totally 
    ! symmetric (ground electronic state, which is totally symmetric too).
    ! There are four electronic partial waves included in the model.
    ! The wave function symmetry is conserved throughout the process since
    ! the Hamiltonian is totally symmetric.
    ! In addition, the z projection K of the total angular momentum and 
    !  the parity are conserved in the reaction (both these properties
    !  are given by the incoming electron too.)
    ! There are four electronic partial waves included in the model:
    !  e-wave ... irred. repr., parity, z-projection ... notation
    !  p+ ... Pi_u, ungerade, K = 1          ...  Pi_u(+)
    !  s  ... Sigma_g^+, gerade, K = 0       ...  Sigma_g^+
    !  p- ... Pi_u, ungerade, K = -1         ...  Pi_u(-)
    !  pz ... Sigma_u^+, ungerade, K = 0     ...  Sigma_u^+

    ! Back to initial states - we do not have to solve Ax = b
    ! for each initial state b separately.
    ! 1) We can calculated contribution from one electronic state and 
    !    all three discrete states all at once since they contribute to 
    !    the T-matrix in the same manne, i.e. we have four diiferent rhs
    !       (Vde_Pi+_e|vi>  )
    !   b = (Vde_Sigma_e|vi>), where e = p+, s, p-, or pz.
    !       (Vde_Pi-_e|vi>  )
    ! 2) Operator (E - H) does not mix different symmetries, thus, we can
    !    solve Ax = b for all incoming waves in the same time and we are
    !    able to decompose the individual symmetric parts after the calculation
    !    (p+, s, p-, pz parts manifest themselves differently in the T-matrix).
    !    So, we can use 
    !       b = b_p+ + b_s + b_p+ + b_pz
    !    and solve Ax = b only once for each energy of the incoming electron.
    ! #########################################################################

    use envir
    use model_params
    use psi_operators

    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Decompose wf to parts with different symmetries
    ! -------------------------------------------------------------------------
    !
    ! extract from wave function psi_in the part psi_sym that has given
    ! symmetry sym = 'p+', 's', 'p-', 'pz'
    subroutine extract_sym_part_of_wf(sym, psi_in, psi_sym)
        character(*), intent(in) :: sym
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)

        select case (sym)
            case ('p+')
                call extract_pp_part_of_wf(psi_in, psi_sym)
            case ('s')
                call extract_s_part_of_wf(psi_in, psi_sym)
            case ('p-')
                call extract_pm_part_of_wf(psi_in, psi_sym)
            case ('pz')
                call extract_pz_part_of_wf(psi_in, psi_sym)
            case default
                STOP 'extract_sym_part_of_wf: Uknown sym! STOP...'
        end select

    end subroutine extract_sym_part_of_wf

    ! extract wave function part that has symmetry of p+ partial wave, 
    !  i.e. Pi_u(+) symmetry
    subroutine extract_pp_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = 0
        d = 1
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = 1
        d = 2
        nt = 0
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 2
        d = 3
        nt = 0
        lb = 2
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pp_part_of_wf

    ! extract wave function part that has symmetry of s partial wave, 
    !  i.e. Sigma_g^+ symmetry
    subroutine extract_s_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = -1
        d = 1
        nt = 0
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = 0
        d = 2
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 1
        d = 3
        nt = 0
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_s_part_of_wf

    ! extract wave function part that has symmetry of p- partial wave, 
    !  i.e. Pi_u(-) symmetry
    subroutine extract_pm_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = -2
        d = 1
        nt = 0
        lb = -2
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = -1
        d = 2
        nt = 0
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 0
        d = 3
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pm_part_of_wf

    ! extract wave function part that has symmetry of pz partial wave, 
    !  i.e. Sigma_u^+ symmetry
    subroutine extract_pz_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = -1
        d = 1
        nt = 1
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = 0
        d = 2
        nt = 1
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 1
        d = 3
        nt = 1
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pz_part_of_wf
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Vde on initial vibrational wave function - entry amplitudes
    ! -------------------------------------------------------------------------
    !
    ! return the initial vector containing all contributions, i.e.
    !                (Vde_Pi+_e|vib_in>  )
    !   psi = \sum_e (Vde_Sigma_e|vib_in>), where e = p+, s, p-, and pz.
    !                (Vde_Pi-_e|vib_in>  )
    ! energy = energy of the incoming electron
    ! vib_in = initial vibrational state of the molecule
    subroutine vde_in_all_states(energy, vib_in, psi, params)
        real(rp), intent(in) :: energy
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:)
        character(10) :: d_states(3), e_states(4)
        character(:), allocatable :: d_char, e_char
        integer :: i, j

        d_states(1) = 'Pi+'
        d_states(2) = 'Sigma'
        d_states(3) = 'Pi-'
        e_states(1) = 'p+'
        e_states(2) = 's'
        e_states(3) = 'p-'
        e_states(4) = 'pz'

        allocate(pp, mold=psi)
        psi = (0.0_rp, 0.0_rp)

        do i = 1, 3
            d_char = trim(d_states(i))
            do j = 1, 4
                e_char = trim(e_states(j))

                call vde_in(energy, d_char, e_char, vib_in, pp, params)
                psi = psi + pp

            end do
        end do

        deallocate(pp)

    end subroutine vde_in_all_states

    ! return the initial vector containing all contributions for one symmetry,
    ! i.e.
    !         (Vde_Pi+_e|vib_in>  )
    !   psi = (Vde_Sigma_e|vib_in>), where e = p+, s, p-, or pz.
    !         (Vde_Pi-_e|vib_in>  )
    ! e_sym = electron state symmetry = p+, s, p-, pz, p
    !  e_sym = p returns sum of p+ and p- contributions
    ! energy = energy of the incoming electron
    ! vib_in = initial vibrational state of the molecule
    subroutine vde_in_one_e_sym(energy, e_sym, vib_in, psi, params)
        real(rp), intent(in) :: energy
        character(*), intent(in) :: e_sym
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:,:)
        character(10) :: d_states(3)
        character(:), allocatable :: d_char
        integer :: i

        d_states(1) = 'Pi+'
        d_states(2) = 'Sigma'
        d_states(3) = 'Pi-'

        allocate(pp, mold=psi)
        psi = (0.0_rp, 0.0_rp)

        if (e_sym == 'p') then
            do i = 1, 3
                d_char = trim(d_states(i))
                call vde_in(energy, d_char, 'p+', vib_in, pp, params)
                psi = psi + pp
                call vde_in(energy, d_char, 'p-', vib_in, pp, params)
                psi = psi + pp
            end do
        else
            do i = 1, 3
                d_char = trim(d_states(i))
                call vde_in(energy, d_char, e_sym, vib_in, pp, params)
                psi = psi + pp
            end do
        end if

        deallocate(pp)

    end subroutine vde_in_one_e_sym

   
    ! Vde_in: |vib> --> Vde|d>|vib>
    ! energy = electron energy
    ! incoming electron is described by e_state ('p+', 's', 'p-' or 'pz' wave) 
    !  and is captured into a discrete state d_state ('Pi+', 'Sigma', 'Pi-')
    subroutine vde_in(energy, d_state, e_state, vib_in, psi, params)
        real(rp), intent(in) :: energy
        character(*), intent(in) :: d_state, e_state
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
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
        complex(rp), intent(in) :: vib_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        integer :: d

        d = 3
        psi = (0.0_rp, 0.0_rp)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: vib_out(0:,0:,0:,-2:)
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

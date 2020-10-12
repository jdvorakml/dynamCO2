module fpotential_opt

    ! =========================================================================
    ! Operator F(E) - Optimized version
    ! =========================================================================
    ! Nonlocal potential matrix F(E)
    ! ____F____|__Pi+__|__Sigma__|__Pi-__
    ! ___Pi+___|  F++      F+S      F+-
    ! __Sigma__|  FS+      FSS      FS-
    ! ___Pi-___|  F-+      F-S      F--a
    !
    ! terms Fpq (p,q = +, S, -) act on vibrational wave function
    ! Fpq(E) is given as a sum of "fundamental" terms
    ! Vpe_a * f(E-H0) * Vqe_a^*, where Vpe_a and Vqe_a are coordinate operators
    ! and f(E-H0) is operator function of H0, f(E-H0) doesn't commute with 
    ! Vpe_a and Vqe_a
    ! f(E-H0) depends on alpha and b parameters of Vpe and Vqe
    !
    ! notation Vpe x Vqe^* = Vpe_a * f(E-H0) * Vqe_a^*
    !          Vpe & Vqe^* = f(E-H0)
    ! #########################################################################

    use envir
    use basis
    use psi_operators
    use h0_and_hd
    implicit none

    ! auxiliary arrays to store energy-dependent terms of F(E) operator
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp0_vsp(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b1_vsp(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b2_vsp(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2u_vsp(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp0_wpp1(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b1_wpp1(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b2_wpp1(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2u_wpp1(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp0_wpp2(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b1_wpp2(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2b2_wpp2(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpp2u_wpp2(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vps_vss0(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vps_vss2b(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vps_vss2u(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_wps_vss0(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_wps_vss2b(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_wps_vss2u(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vps_vps(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vps_wps(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_wps_wps(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpz_vsz(:,:,:,:)
    complex(rp), allocatable, target, save, private :: aux_f_e_vpz_vpz(:,:,:,:)

    contains
 
    ! -------------------------------------------------------------------------
    ! Energy part of F(E) operator - f(E-H0)
    ! -------------------------------------------------------------------------

    ! precalculate all energy-dependent term of F(E) operator for 
    !  given total energy E
    ! in total, there are 23 different combination of continuum-coupling terms
    ! psi(ns,nt,nb,lb) = f(E-En, alp1, alp2, b1, b2) * phi(ns,nt,nb,lb),
    !  where En = E0(ns,nt,nb) = ns * (omg_s + 1/2) + nt * (omg_t + 1/2) 
    !           + nb * (omg_b + 1),
    !  f(e,...) = delta(e,...) - i/2 * gamma(e)
    !  Vde1_epart = (b1*e)^alp1 * exp(-b1*e)
    !  Vde2_epart = (b1*e)^alp1 * exp(-b1*e)
    !  delta(e) = v.p.\int dx vdx1 * vdx2 / (e - x) = 
    !           = b1^alp1 * b2^alp2 * delta_int(e, alp1+alp2, b1+b2)
    !  gamma(e) = 2 * pi * Vde1_epart * Vde2_epart
    !           = 2 * pi * b1^alp1 * b2^alp2 * e^(alp1+alp2) * exp(-(b1+b2)*e)
     subroutine precalc_all_f_energy_terms(tot_energy, params)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        real(rp) :: alp1, alp2, b1, b2

        if (allocated(aux_f_e_vpp0_vsp)) deallocate(aux_f_e_vpp0_vsp)
        if (allocated(aux_f_e_vpp2b1_vsp)) deallocate(aux_f_e_vpp2b1_vsp)
        if (allocated(aux_f_e_vpp2b2_vsp)) deallocate(aux_f_e_vpp2b2_vsp)
        if (allocated(aux_f_e_vpp2u_vsp)) deallocate(aux_f_e_vpp2u_vsp)
        if (allocated(aux_f_e_vpp0_wpp1)) deallocate(aux_f_e_vpp0_wpp1)
        if (allocated(aux_f_e_vpp2b1_wpp1)) deallocate(aux_f_e_vpp2b1_wpp1)
        if (allocated(aux_f_e_vpp2b2_wpp1)) deallocate(aux_f_e_vpp2b2_wpp1)
        if (allocated(aux_f_e_vpp2u_wpp1)) deallocate(aux_f_e_vpp2u_wpp1)
        if (allocated(aux_f_e_vpp0_wpp2)) deallocate(aux_f_e_vpp0_wpp2)
        if (allocated(aux_f_e_vpp2b1_wpp2)) deallocate(aux_f_e_vpp2b1_wpp2)
        if (allocated(aux_f_e_vpp2b2_wpp2)) deallocate(aux_f_e_vpp2b2_wpp2)
        if (allocated(aux_f_e_vpp2u_wpp2)) deallocate(aux_f_e_vpp2u_wpp2)
        if (allocated(aux_f_e_vps_vss0)) deallocate(aux_f_e_vps_vss0)
        if (allocated(aux_f_e_vps_vss2b)) deallocate(aux_f_e_vps_vss2b)
        if (allocated(aux_f_e_vps_vss2u)) deallocate(aux_f_e_vps_vss2u)
        if (allocated(aux_f_e_wps_vss0)) deallocate(aux_f_e_wps_vss0)
        if (allocated(aux_f_e_wps_vss2b)) deallocate(aux_f_e_wps_vss2b)
        if (allocated(aux_f_e_wps_vss2u)) deallocate(aux_f_e_wps_vss2u)
        if (allocated(aux_f_e_vps_vps)) deallocate(aux_f_e_vps_vps)
        if (allocated(aux_f_e_vps_wps)) deallocate(aux_f_e_vps_wps)
        if (allocated(aux_f_e_wps_wps)) deallocate(aux_f_e_wps_wps)
        if (allocated(aux_f_e_vpz_vsz)) deallocate(aux_f_e_vpz_vsz)
        if (allocated(aux_f_e_vpz_vpz)) deallocate(aux_f_e_vpz_vpz)

        allocate(aux_f_e_vpp0_vsp(0:ns_size-1,0:nt_size-1,0:nb_size-1, &
            & -lb_max:lb_max))
        allocate(aux_f_e_vpp2b1_vsp, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2b2_vsp, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2u_vsp, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp0_wpp1, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2b1_wpp1, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2b2_wpp1, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2u_wpp1, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp0_wpp2, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2b1_wpp2, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2b2_wpp2, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpp2u_wpp2, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vps_vss0, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vps_vss2b, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vps_vss2u, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_wps_vss0, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_wps_vss2b, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_wps_vss2u, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vps_vps, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vps_wps, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_wps_wps, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpz_vsz, mold=aux_f_e_vpp0_vsp)
        allocate(aux_f_e_vpz_vpz, mold=aux_f_e_vpp0_vsp)

        ! vpp0 & vsp
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, aux_f_e_vpp0_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & vsp
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b1_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & vsp
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b2_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2u & vsp
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, aux_f_e_vpp2u_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp0 & wpp1
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, aux_f_e_vpp0_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & wpp1
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b1_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & wpp1
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b2_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2u & wpp1
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, aux_f_e_vpp2u_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp0 & wpp2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, aux_f_e_vpp0_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & wpp2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b1_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & wpp2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, aux_f_e_vpp2b2_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2u & wpp2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, aux_f_e_vpp2u_wpp2, alp1, alp2, &
            & b1, b2)

        ! vps & vss0
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(tot_energy, aux_f_e_vps_vss0, alp1, alp2, &
            & b1, b2)

        ! vps & vss2b
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(tot_energy, aux_f_e_vps_vss2b, alp1, alp2, &
            & b1, b2)

        ! vps & vss2u
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, aux_f_e_vps_vss2u, alp1, alp2, &
            & b1, b2)

        ! wps & vss0
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(tot_energy, aux_f_e_wps_vss0, alp1, alp2, &
            & b1, b2)

        ! wps & vss2b
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(tot_energy, aux_f_e_wps_vss2b, alp1, alp2, &
            & b1, b2)

        ! wps & vss2u
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, aux_f_e_wps_vss2u, alp1, alp2, &
            & b1, b2)

        ! vps & vps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, aux_f_e_vps_vps, alp1, alp2, &
            & b1, b2)

        ! vps & wps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(tot_energy, aux_f_e_vps_wps, alp1, alp2, &
            & b1, b2)

        ! wps & wps
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(tot_energy, aux_f_e_wps_wps, alp1, alp2, &
            & b1, b2)

        ! vpz & vsz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        call calc_f_e_term(tot_energy, aux_f_e_vpz_vsz, alp1, alp2, &
            & b1, b2)

        ! vpz & vpz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, aux_f_e_vpz_vpz, alp1, alp2, &
            & b1, b2)

    end subroutine precalc_all_f_energy_terms

    ! calculate energy-dependent term of F(E) for one combination of
    ! continuum-coupling terms given by alp1, alp2, b1, b2 and return it
    ! as f_term array
    ! TODO optimize V0 energies
    subroutine calc_f_e_term(tot_energy, f_term, alp1, alp2, b1, b2)
        real(rp), intent(in) :: tot_energy, alp1, alp2, b1, b2
        complex(rp), intent(out) :: f_term(0:,0:,0:,-lb_max:)
        real(rp) :: alpha, beta, a, api, gal, piOsin, cosal, ele, del, gm
        integer :: ib, j, lb, it, is

        f_term = (0.0_rp, 0.0_rp)

        alpha = alp1 + alp2
        beta = b1 + b2
        a = b1**alp1 * b2**alp2
        api = pi * a
    
        ! precalc functions for delta integral
        gal = gamma(alpha)
        piOsin = pi / sin(pi * alpha)
        cosal = cos(pi * alpha)

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        ele = tot_energy - neutral_energy(is, it, ib)
                        del = a * delta_int_opt(ele, alpha, beta, gal, piOsin, cosal)
                        if (ele < 0.0_rp) then
                            gm = 0.0_rp
                        else
                            gm = api * ele**alpha * exp(-beta * ele)
                        end if
                        f_term(is,it,ib,lb) = del - imag_i * gm
                    end do
                end do
            end do
        end do

    end subroutine calc_f_e_term

    ! apply energy operator f(E-H0) of one combination of continuum-coupling 
    ! terms given by string term on vector psi_in
    ! psi(ns,nt,nb,lb) = f(E-E0(ns,nt,nb)) * psi_in(ns,nt,nb,lb)
    subroutine f_energy_op(psi_in, psi, term)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        character(*), intent(in) :: term
        complex(rp), pointer :: f(:,:,:,:)
        integer :: is, it, ib, lb, j

        psi = (0.0_rp, 0.0_rp)

        ! select the precalculated and stored energy-dependent term
        select case (term)
            case ('vpp0_vsp')
                f => aux_f_e_vpp0_vsp
            case ('vsp_vpp0')
                f => aux_f_e_vpp0_vsp
            
            case ('vpp2b1_vsp')
                f => aux_f_e_vpp2b1_vsp
            case ('vsp_vpp2b1')
                f => aux_f_e_vpp2b1_vsp

            case ('vpp2b2_vsp')
                f => aux_f_e_vpp2b2_vsp
            case ('vsp_vpp2b2')
                f => aux_f_e_vpp2b2_vsp

            case ('vpp2u_vsp')
                f => aux_f_e_vpp2u_vsp
            case ('vsp_vpp2u')
                f => aux_f_e_vpp2u_vsp

            case ('vpp0_wpp1')
                f => aux_f_e_vpp0_wpp1
            case ('wpp1_vpp0')
                f => aux_f_e_vpp0_wpp1
            
            case ('vpp2b1_wpp1')
                f => aux_f_e_vpp2b1_wpp1
            case ('wpp1_vpp2b1')
                f => aux_f_e_vpp2b1_wpp1

            case ('vpp2b2_wpp1')
                f => aux_f_e_vpp2b2_wpp1
            case ('wpp1_vpp2b2')
                f => aux_f_e_vpp2b2_wpp1

            case ('vpp2u_wpp1')
                f => aux_f_e_vpp2u_wpp1
            case ('wpp1_vpp2u')
                f => aux_f_e_vpp2u_wpp1

            case ('vpp0_wpp2')
                f => aux_f_e_vpp0_wpp2
            case ('wpp2_vpp0')
                f => aux_f_e_vpp0_wpp2
            
            case ('vpp2b1_wpp2')
                f => aux_f_e_vpp2b1_wpp2
            case ('wpp2_vpp2b1')
                f => aux_f_e_vpp2b1_wpp2

            case ('vpp2b2_wpp2')
                f => aux_f_e_vpp2b2_wpp2
            case ('wpp2_vpp2b2')
                f => aux_f_e_vpp2b2_wpp2

            case ('vpp2u_wpp2')
                f => aux_f_e_vpp2u_wpp2
            case ('wpp2_vpp2u')
                f => aux_f_e_vpp2u_wpp2

            case ('vps_vss0')
                f => aux_f_e_vps_vss0
            case ('vss0_vps')
                f => aux_f_e_vps_vss0

            case ('vps_vss2b')
                f => aux_f_e_vps_vss2b
            case ('vss2b_vps')
                f => aux_f_e_vps_vss2b

            case ('vps_vss2u')
                f => aux_f_e_vps_vss2u
            case ('vss2u_vps')
                f => aux_f_e_vps_vss2u

            case ('wps_vss0')
                f => aux_f_e_wps_vss0
            case ('vss0_wps')
                f => aux_f_e_wps_vss0

            case ('wps_vss2b')
                f => aux_f_e_wps_vss2b
            case ('vss2b_wps')
                f => aux_f_e_wps_vss2b

            case ('wps_vss2u')
                f => aux_f_e_wps_vss2u
            case ('vss2u_wps')
                f => aux_f_e_wps_vss2u

            case ('vps_vps')
                f => aux_f_e_vps_vps

            case ('vps_wps')
                f => aux_f_e_vps_wps
            case ('wps_vps')
                f => aux_f_e_vps_wps

            case ('wps_wps')
                f => aux_f_e_wps_wps

            case ('vpz_vsz')
                f => aux_f_e_vpz_vsz
            case ('vsz_vpz')
                f => aux_f_e_vpz_vsz

            case ('vpz_vpz')
                f => aux_f_e_vpz_vpz

            case default
                print '(A)', 'f_energy_operator: Uknow term!'
                print '(A)', 'STOP'
                stop
        end select

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        psi(is,it,ib,lb) = f(is,it,ib,lb) * psi_in(is,it,ib,lb)
                    end do
                end do
            end do
        end do

        nullify(f)

    end subroutine f_energy_op

    ! calculate integral vp\int_0^\infty x^\alpha e^{-\beta x}/(E-x) dx
    ! optimize version - precalculated values of functions below are 
    !  input parameters
    ! gal = EulerGamma(al)
    ! piOsin = pi / sin(pi * al)
    ! cosal = cos(pi * al)
    real(rp) function delta_int_opt(e, al, be, gal, piOsin, cosal)
        real(rp), intent(in) :: e, al, be, gal, piOsin, cosal
        real(rp) :: pp, hlp, pp2, z, eps
        integer :: i

        eps = 1.0e-10_rp
        z = e * be
        if (z > -5.0_rp) then  ! series for the confluent hyp. geom. fc.
            pp = -al
            hlp = 1.0_rp
            do i = 1, 200
                pp = pp * z / i
                pp2 = pp / (i - al)
                hlp = hlp + pp2
                if (abs(pp2 / hlp) < eps) exit
            end do
            hlp = hlp * gal / be**al      ! adding other terms
            if (z > 0.0_rp) then
                hlp = e**al * piOsin * cosal - hlp
            else
                hlp = (-e)**al * piOsin - hlp
            end if
            delta_int_opt = exp(-z) * hlp
        else                              ! continues fraction for del
            hlp = 0.0_rp
            do i = 6, 1, -1
                hlp = (i + al) / (1.0_rp + i / (hlp - z))
            end do
            hlp = 1.0_rp / (hlp - z)
            delta_int_opt = -hlp * al * gal / be**al
        end if

    end function delta_int_opt
   ! #########################################################################

end module fpotential_opt

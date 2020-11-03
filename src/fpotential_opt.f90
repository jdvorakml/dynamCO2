module fpotential_opt

    ! =========================================================================
    ! Operator F(E) - Optimized version
    ! =========================================================================
    ! Nonlocal potential matrix F(E)
    ! ____F____|__Pi+__|__Sigma__|__Pi-__
    ! ___Pi+___|  F++      F+S      F+-
    ! __Sigma__|  FS+      FSS      FS-
    ! ___Pi-___|  F-+      F-S      F--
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
    !
    ! how to run |psi> = F(E)|psi_in> 
    !  1) precalculated energy terms for energy E (tot_energy), i.e.
    !      call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, params)
    !       ns = number of symmetric stretch states
    !       nt = number of asymmetric stretch states
    !       nb = number of bending states
    !       params = parameters of continuum coupling
    !  2) allocate auxiliary array, i.e.
    !      call alloc_aux_arrays_for_f(ns, nt, nb)
    !  3) apply F(E) on vector
    !      call full_f_op(psi_in, psi, params, hemr_conjg)
    !       if herm_conjg = False, then |psi> = F(E)|psi_in>
    !       if herm_conjg = True, then |psi> = F(E)^T*|psi_in>, where F(E)^T*
    !        is hermitian conjugate of F(E)
    !  4) deallocate all auxiliary arrays
    !      call dealloc_all_f_energy_terms()
    !      call dealloc_aux_arrays_for_f()
    ! #########################################################################

    use envir
    use model_params
    use lho_operators, only: lval
    use psi_operators
    use h0_and_hd
    implicit none

    ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
    complex(rp), allocatable, save, private :: pp(:,:,:,:), pp2(:,:,:,:)
    ! auxiliary arrays for f_column1_op
    complex(rp), allocatable, save, private :: rho2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: t2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: Qpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: Qp2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: tQpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: t2Qpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp0_in1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2b1_rho2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2b2_rho2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2u_t2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: vps_Qpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: wps_t2Qpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: wpp1_Qp2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: wpp2_Qp2in1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpz_tQpin1(:,:,:,:)
    complex(rp), allocatable, save, private :: vpz_t_vpz_tQpin1(:,:,:,:)
    ! auxiliary arrays for f_column2_op
    complex(rp), allocatable, save, private :: tin2(:,:,:,:)
    complex(rp), allocatable, save, private :: vsp_in2(:,:,:,:)
    complex(rp), allocatable, save, private :: vss0_in2(:,:,:,:)
    complex(rp), allocatable, save, private :: vss2b_rho2in2(:,:,:,:)
    complex(rp), allocatable, save, private :: vss2u_t2in2(:,:,:,:)
    complex(rp), allocatable, save, private :: vsp_Qpin2(:,:,:,:)
    complex(rp), allocatable, save, private :: vsp_Qmin2(:,:,:,:)
    complex(rp), allocatable, save, private :: vsz_tin2(:,:,:,:)
    complex(rp), allocatable, save, private :: vpz_t_vsz_tin2(:,:,:,:)
    ! auxiliary arrays for f_column3_op
    complex(rp), allocatable, save, private :: Qmin3(:,:,:,:)
    complex(rp), allocatable, save, private :: Qm2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: rho2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: t2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: wpp1_Qm2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: wpp2_Qm2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: vps_Qmin3(:,:,:,:)
    complex(rp), allocatable, save, private :: wps_t2Qmin3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp0_in3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2b1_rho2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2b2_rho2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpp2u_t2in3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpz_tQmin3(:,:,:,:)
    complex(rp), allocatable, save, private :: vpz_t_vpz_tQmin3(:,:,:,:)

    ! auxiliary arrays to store energy-dependent terms of F(E) operator
    complex(rp), allocatable, save, protected :: f_e_vpp0_vpp0(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_vpp2b1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_vpp2b2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_vpp2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_vpp2b1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_vpp2b2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_vpp2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b2_vpp2b2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b2_vpp2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2u_vpp2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wpp1_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wpp1_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wpp2_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vsp_vsp(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss0_vss0(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss0_vss2b(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss0_vss2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss2b_vss2b(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss2b_vss2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vss2u_vss2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vsz_vsz(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_vsp(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_vsp(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b2_vsp(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2u_vsp(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b2_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2u_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp0_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b1_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2b2_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpp2u_wpp2(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vps_vss0(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vps_vss2b(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vps_vss2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wps_vss0(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wps_vss2b(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wps_vss2u(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vps_vps(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vps_wps(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_wps_wps(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpz_vsz(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vpz_vpz(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vsp_wpp1(:,:,:,:)
    complex(rp), allocatable, save, protected :: f_e_vsp_wpp2(:,:,:,:)

    contains
 
    ! -------------------------------------------------------------------------
    ! Energy part of F(E) operator - f(E-H0)
    ! -------------------------------------------------------------------------

    ! precalculate all energy-dependent term of F(E) operator for 
    !  given total energy E (tot_energy variable)
    ! in total, there are 46 different combination of continuum-coupling terms
    !
    ! |psi> = f(E-H0)|phi>, f(E-H0) is diagonal matrix
    ! psi(ns,nt,nb,lb) = f(E-En, alp1, alp2, b1, b2) * phi(ns,nt,nb,lb),
    !  where En = E0(ns,nt,nb) = ns * (omg_s + 1/2) + nt * (omg_t + 1/2) 
    !           + nb * (omg_b + 1),
    !  f(e) = delta(e) - i/2 * gamma(e)
    !  Vde1_epart = (b1*e)^alp1 * exp(-b1*e)
    !  Vde2_epart = (b1*e)^alp1 * exp(-b1*e)
    !  delta(e) = v.p.\int dx Vde1_epart * (e - x)^-1 * Vde2_epart = 
    !           = b1^alp1 * b2^alp2 * delta_int(e, alp1+alp2, b1+b2)
    !  gamma(e) = 2 * pi * Vde1_epart * Vde2_epart
    !           = 2 * pi * b1^alp1 * b2^alp2 * e^(alp1+alp2) * exp(-(b1+b2)*e)
    ! 
    ! arguments:
    !  tot_energy - total energy E
    !  basis size:
    !  ns = number of symmetric stretch states
    !  nt = number of asymmetric stretch states
    !  nb = number of bending states
    !  params - parameters of continuum coupling
    subroutine precalc_all_f_energy_terms(tot_energy, ns, nt, nb, params)
        real(rp), intent(in) :: tot_energy
        integer, intent(in) :: ns, nt, nb
        type(TVdeParams), intent(in) :: params
        real(rp) :: alp1, alp2, b1, b2

        if (allocated(f_e_vpp0_vpp0)) deallocate(f_e_vpp0_vpp0)
        if (allocated(f_e_vpp0_vpp2b1)) deallocate(f_e_vpp0_vpp2b1)
        if (allocated(f_e_vpp0_vpp2b2)) deallocate(f_e_vpp0_vpp2b2)
        if (allocated(f_e_vpp0_vpp2u)) deallocate(f_e_vpp0_vpp2u)
        if (allocated(f_e_vpp2b1_vpp2b1)) deallocate(f_e_vpp2b1_vpp2b1)
        if (allocated(f_e_vpp2b1_vpp2b2)) deallocate(f_e_vpp2b1_vpp2b2)
        if (allocated(f_e_vpp2b1_vpp2u)) deallocate(f_e_vpp2b1_vpp2u)
        if (allocated(f_e_vpp2b2_vpp2b2)) deallocate(f_e_vpp2b2_vpp2b2)
        if (allocated(f_e_vpp2b2_vpp2u)) deallocate(f_e_vpp2b2_vpp2u)
        if (allocated(f_e_vpp2u_vpp2u)) deallocate(f_e_vpp2u_vpp2u)
        if (allocated(f_e_wpp1_wpp1)) deallocate(f_e_wpp1_wpp1)
        if (allocated(f_e_wpp1_wpp2)) deallocate(f_e_wpp1_wpp2)
        if (allocated(f_e_wpp2_wpp2)) deallocate(f_e_wpp2_wpp2)
        if (allocated(f_e_vsp_vsp)) deallocate(f_e_vsp_vsp)
        if (allocated(f_e_vss0_vss0)) deallocate(f_e_vss0_vss0)
        if (allocated(f_e_vss0_vss2b)) deallocate(f_e_vss0_vss2b)
        if (allocated(f_e_vss0_vss2u)) deallocate(f_e_vss0_vss2u)
        if (allocated(f_e_vss2b_vss2b)) deallocate(f_e_vss2b_vss2b)
        if (allocated(f_e_vss2b_vss2u)) deallocate(f_e_vss2b_vss2u)
        if (allocated(f_e_vss2u_vss2u)) deallocate(f_e_vss2u_vss2u)
        if (allocated(f_e_vsz_vsz)) deallocate(f_e_vsz_vsz)
        if (allocated(f_e_vpp0_vsp)) deallocate(f_e_vpp0_vsp)
        if (allocated(f_e_vpp2b1_vsp)) deallocate(f_e_vpp2b1_vsp)
        if (allocated(f_e_vpp2b2_vsp)) deallocate(f_e_vpp2b2_vsp)
        if (allocated(f_e_vpp2u_vsp)) deallocate(f_e_vpp2u_vsp)
        if (allocated(f_e_vpp0_wpp1)) deallocate(f_e_vpp0_wpp1)
        if (allocated(f_e_vpp2b1_wpp1)) deallocate(f_e_vpp2b1_wpp1)
        if (allocated(f_e_vpp2b2_wpp1)) deallocate(f_e_vpp2b2_wpp1)
        if (allocated(f_e_vpp2u_wpp1)) deallocate(f_e_vpp2u_wpp1)
        if (allocated(f_e_vpp0_wpp2)) deallocate(f_e_vpp0_wpp2)
        if (allocated(f_e_vpp2b1_wpp2)) deallocate(f_e_vpp2b1_wpp2)
        if (allocated(f_e_vpp2b2_wpp2)) deallocate(f_e_vpp2b2_wpp2)
        if (allocated(f_e_vpp2u_wpp2)) deallocate(f_e_vpp2u_wpp2)
        if (allocated(f_e_vps_vss0)) deallocate(f_e_vps_vss0)
        if (allocated(f_e_vps_vss2b)) deallocate(f_e_vps_vss2b)
        if (allocated(f_e_vps_vss2u)) deallocate(f_e_vps_vss2u)
        if (allocated(f_e_wps_vss0)) deallocate(f_e_wps_vss0)
        if (allocated(f_e_wps_vss2b)) deallocate(f_e_wps_vss2b)
        if (allocated(f_e_wps_vss2u)) deallocate(f_e_wps_vss2u)
        if (allocated(f_e_vps_vps)) deallocate(f_e_vps_vps)
        if (allocated(f_e_vps_wps)) deallocate(f_e_vps_wps)
        if (allocated(f_e_wps_wps)) deallocate(f_e_wps_wps)
        if (allocated(f_e_vpz_vsz)) deallocate(f_e_vpz_vsz)
        if (allocated(f_e_vpz_vpz)) deallocate(f_e_vpz_vpz)
        if (allocated(f_e_vsp_wpp1)) deallocate(f_e_vsp_wpp1)
        if (allocated(f_e_vsp_wpp2)) deallocate(f_e_vsp_wpp2)

        allocate(f_e_vpp0_vsp(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(f_e_vpp0_vpp0, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp0_vpp2b1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp0_vpp2b2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp0_vpp2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_vpp2b1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_vpp2b2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_vpp2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b2_vpp2b2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b2_vpp2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2u_vpp2u, mold=f_e_vpp0_vsp)
        allocate(f_e_wpp1_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_wpp1_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_wpp2_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_vsp_vsp, mold=f_e_vpp0_vsp)
        allocate(f_e_vss0_vss0, mold=f_e_vpp0_vsp)
        allocate(f_e_vss0_vss2b, mold=f_e_vpp0_vsp)
        allocate(f_e_vss0_vss2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vss2b_vss2b, mold=f_e_vpp0_vsp)
        allocate(f_e_vss2b_vss2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vss2u_vss2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vsz_vsz, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_vsp, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b2_vsp, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2u_vsp, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp0_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b2_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2u_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp0_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b1_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2b2_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_vpp2u_wpp2, mold=f_e_vpp0_vsp)
        allocate(f_e_vps_vss0, mold=f_e_vpp0_vsp)
        allocate(f_e_vps_vss2b, mold=f_e_vpp0_vsp)
        allocate(f_e_vps_vss2u, mold=f_e_vpp0_vsp)
        allocate(f_e_wps_vss0, mold=f_e_vpp0_vsp)
        allocate(f_e_wps_vss2b, mold=f_e_vpp0_vsp)
        allocate(f_e_wps_vss2u, mold=f_e_vpp0_vsp)
        allocate(f_e_vps_vps, mold=f_e_vpp0_vsp)
        allocate(f_e_vps_wps, mold=f_e_vpp0_vsp)
        allocate(f_e_wps_wps, mold=f_e_vpp0_vsp)
        allocate(f_e_vpz_vsz, mold=f_e_vpp0_vsp)
        allocate(f_e_vpz_vpz, mold=f_e_vpp0_vsp)
        allocate(f_e_vsp_wpp1, mold=f_e_vpp0_vsp)
        allocate(f_e_vsp_wpp2, mold=f_e_vpp0_vsp)

        ! vpp0 & vpp0
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vpp0_vpp0, alp1, alp2, &
            & b1, b2)

        ! vpp0 & vpp2b1
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        call calc_f_e_term(tot_energy, f_e_vpp0_vpp2b1, alp1, alp2, &
            & b1, b2)

        ! vpp0 & vpp2b2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        call calc_f_e_term(tot_energy, f_e_vpp0_vpp2b2, alp1, alp2, &
            & b1, b2)

        ! vpp0 & vpp2u
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(tot_energy, f_e_vpp0_vpp2u, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & vpp2b1
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vpp2b1_vpp2b1, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & vpp2b2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        call calc_f_e_term(tot_energy, f_e_vpp2b1_vpp2b2, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & vpp2u
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(tot_energy, f_e_vpp2b1_vpp2u, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & vpp2b2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vpp2b2_vpp2b2, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & vpp2u
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(tot_energy, f_e_vpp2b2_vpp2u, alp1, alp2, &
            & b1, b2)

        ! vpp2u & vpp2u
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vpp2u_vpp2u, alp1, alp2, &
            & b1, b2)

        ! wpp1 & wpp1
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_wpp1_wpp1, alp1, alp2, &
            & b1, b2)

        ! wpp1 & wpp2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_wpp1_wpp2, alp1, alp2, &
            & b1, b2)

        ! wpp2 & wpp2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_wpp2_wpp2, alp1, alp2, &
            & b1, b2)

        ! vsp & vsp
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vsp_vsp, alp1, alp2, &
            & b1, b2)

        ! vss0 & vss0
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vss0_vss0, alp1, alp2, &
            & b1, b2)

        ! vss0 & vss2b
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(tot_energy, f_e_vss0_vss2b, alp1, alp2, &
            & b1, b2)

        ! vss0 & vss2u
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, f_e_vss0_vss2u, alp1, alp2, &
            & b1, b2)

        ! vss2b & vss2b
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vss2b_vss2b, alp1, alp2, &
            & b1, b2)

        ! vss2b & vss2u
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, f_e_vss2b_vss2u, alp1, alp2, &
            & b1, b2)

        ! vss2u & vss2u
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, f_e_vss2u_vss2u, alp1, alp2, &
            & b1, b2)

        ! vsz & vsz
        alp1 = params%vsz%alp
        b1 = params%vsz%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vsz_vsz, alp1, alp2, &
            & b1, b2)

        ! vpp0 & vsp
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, f_e_vpp0_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & vsp
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, f_e_vpp2b1_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & vsp
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, f_e_vpp2b2_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp2u & vsp
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(tot_energy, f_e_vpp2u_vsp, alp1, alp2, &
            & b1, b2)

        ! vpp0 & wpp1
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, f_e_vpp0_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & wpp1
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, f_e_vpp2b1_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & wpp1
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, f_e_vpp2b2_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp2u & wpp1
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, f_e_vpp2u_wpp1, alp1, alp2, &
            & b1, b2)

        ! vpp0 & wpp2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_vpp0_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2b1 & wpp2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_vpp2b1_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2b2 & wpp2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_vpp2b2_wpp2, alp1, alp2, &
            & b1, b2)

        ! vpp2u & wpp2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_vpp2u_wpp2, alp1, alp2, &
            & b1, b2)

        ! vps & vss0
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(tot_energy, f_e_vps_vss0, alp1, alp2, &
            & b1, b2)

        ! vps & vss2b
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(tot_energy, f_e_vps_vss2b, alp1, alp2, &
            & b1, b2)

        ! vps & vss2u
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, f_e_vps_vss2u, alp1, alp2, &
            & b1, b2)

        ! wps & vss0
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(tot_energy, f_e_wps_vss0, alp1, alp2, &
            & b1, b2)

        ! wps & vss2b
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(tot_energy, f_e_wps_vss2b, alp1, alp2, &
            & b1, b2)

        ! wps & vss2u
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(tot_energy, f_e_wps_vss2u, alp1, alp2, &
            & b1, b2)

        ! vps & vps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vps_vps, alp1, alp2, &
            & b1, b2)

        ! vps & wps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(tot_energy, f_e_vps_wps, alp1, alp2, &
            & b1, b2)

        ! wps & wps
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(tot_energy, f_e_wps_wps, alp1, alp2, &
            & b1, b2)

        ! vpz & vsz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        call calc_f_e_term(tot_energy, f_e_vpz_vsz, alp1, alp2, &
            & b1, b2)

        ! vpz & vpz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(tot_energy, f_e_vpz_vpz, alp1, alp2, &
            & b1, b2)

        ! vsp & wpp1
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(tot_energy, f_e_vsp_wpp1, alp1, alp2, &
            & b1, b2)

        ! vsp & wpp2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(tot_energy, f_e_vsp_wpp2, alp1, alp2, &
            & b1, b2)

    end subroutine precalc_all_f_energy_terms


    ! deallocate auxiliary arrays for energy terms of F(E)
    subroutine dealloc_all_f_energy_terms()

        print '(A)', 'dealloc_all_f_energy_terms: deallocating &
            &auxiliary energy arrays for F(E)'

        if (allocated(f_e_vpp0_vpp0)) deallocate(f_e_vpp0_vpp0)
        if (allocated(f_e_vpp0_vpp2b1)) deallocate(f_e_vpp0_vpp2b1)
        if (allocated(f_e_vpp0_vpp2b2)) deallocate(f_e_vpp0_vpp2b2)
        if (allocated(f_e_vpp0_vpp2u)) deallocate(f_e_vpp0_vpp2u)
        if (allocated(f_e_vpp2b1_vpp2b1)) deallocate(f_e_vpp2b1_vpp2b1)
        if (allocated(f_e_vpp2b1_vpp2b2)) deallocate(f_e_vpp2b1_vpp2b2)
        if (allocated(f_e_vpp2b1_vpp2u)) deallocate(f_e_vpp2b1_vpp2u)
        if (allocated(f_e_vpp2b2_vpp2b2)) deallocate(f_e_vpp2b2_vpp2b2)
        if (allocated(f_e_vpp2b2_vpp2u)) deallocate(f_e_vpp2b2_vpp2u)
        if (allocated(f_e_vpp2u_vpp2u)) deallocate(f_e_vpp2u_vpp2u)
        if (allocated(f_e_wpp1_wpp1)) deallocate(f_e_wpp1_wpp1)
        if (allocated(f_e_wpp1_wpp2)) deallocate(f_e_wpp1_wpp2)
        if (allocated(f_e_wpp2_wpp2)) deallocate(f_e_wpp2_wpp2)
        if (allocated(f_e_vsp_vsp)) deallocate(f_e_vsp_vsp)
        if (allocated(f_e_vss0_vss0)) deallocate(f_e_vss0_vss0)
        if (allocated(f_e_vss0_vss2b)) deallocate(f_e_vss0_vss2b)
        if (allocated(f_e_vss0_vss2u)) deallocate(f_e_vss0_vss2u)
        if (allocated(f_e_vss2b_vss2b)) deallocate(f_e_vss2b_vss2b)
        if (allocated(f_e_vss2b_vss2u)) deallocate(f_e_vss2b_vss2u)
        if (allocated(f_e_vss2u_vss2u)) deallocate(f_e_vss2u_vss2u)
        if (allocated(f_e_vsz_vsz)) deallocate(f_e_vsz_vsz)
        if (allocated(f_e_vpp0_vsp)) deallocate(f_e_vpp0_vsp)
        if (allocated(f_e_vpp2b1_vsp)) deallocate(f_e_vpp2b1_vsp)
        if (allocated(f_e_vpp2b2_vsp)) deallocate(f_e_vpp2b2_vsp)
        if (allocated(f_e_vpp2u_vsp)) deallocate(f_e_vpp2u_vsp)
        if (allocated(f_e_vpp0_wpp1)) deallocate(f_e_vpp0_wpp1)
        if (allocated(f_e_vpp2b1_wpp1)) deallocate(f_e_vpp2b1_wpp1)
        if (allocated(f_e_vpp2b2_wpp1)) deallocate(f_e_vpp2b2_wpp1)
        if (allocated(f_e_vpp2u_wpp1)) deallocate(f_e_vpp2u_wpp1)
        if (allocated(f_e_vpp0_wpp2)) deallocate(f_e_vpp0_wpp2)
        if (allocated(f_e_vpp2b1_wpp2)) deallocate(f_e_vpp2b1_wpp2)
        if (allocated(f_e_vpp2b2_wpp2)) deallocate(f_e_vpp2b2_wpp2)
        if (allocated(f_e_vpp2u_wpp2)) deallocate(f_e_vpp2u_wpp2)
        if (allocated(f_e_vps_vss0)) deallocate(f_e_vps_vss0)
        if (allocated(f_e_vps_vss2b)) deallocate(f_e_vps_vss2b)
        if (allocated(f_e_vps_vss2u)) deallocate(f_e_vps_vss2u)
        if (allocated(f_e_wps_vss0)) deallocate(f_e_wps_vss0)
        if (allocated(f_e_wps_vss2b)) deallocate(f_e_wps_vss2b)
        if (allocated(f_e_wps_vss2u)) deallocate(f_e_wps_vss2u)
        if (allocated(f_e_vps_vps)) deallocate(f_e_vps_vps)
        if (allocated(f_e_vps_wps)) deallocate(f_e_vps_wps)
        if (allocated(f_e_wps_wps)) deallocate(f_e_wps_wps)
        if (allocated(f_e_vpz_vsz)) deallocate(f_e_vpz_vsz)
        if (allocated(f_e_vpz_vpz)) deallocate(f_e_vpz_vpz)
        if (allocated(f_e_vsp_wpp1)) deallocate(f_e_vsp_wpp1)
        if (allocated(f_e_vsp_wpp2)) deallocate(f_e_vsp_wpp2)

    end subroutine dealloc_all_f_energy_terms

    ! calculate energy-dependent term of F(E) for one combination of
    ! continuum-coupling terms given by alp1, alp2, b1, b2 and return it
    ! as f_term array for given energy tot_energy
    subroutine calc_f_e_term(tot_energy, f_term, alp1, alp2, b1, b2)
        real(rp), intent(in) :: tot_energy, alp1, alp2, b1, b2
        complex(rp), intent(out) :: f_term(0:,0:,0:,-2:)
        real(rp) :: alpha, beta, a, api, gal, piOsin, cosal, ele, del, gm
        integer :: ns, nt, nb, ib, j, lb, it, is

        ns = size(f_term, 1)
        nt = size(f_term, 2)
        nb = size(f_term, 3)

        f_term = (0.0_rp, 0.0_rp)

        alpha = alp1 + alp2
        beta = b1 + b2
        a = b1**alp1 * b2**alp2
        api = pi * a
    
        ! precalc functions for delta integral
        gal = gamma(alpha)
        piOsin = pi / sin(pi * alpha)
        cosal = cos(pi * alpha)

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        ele = tot_energy - neutral_energy(is, it, ib)
                        del = a * delta_int_opt(ele, alpha, beta, gal, &
                            & piOsin, cosal)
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
    ! terms given by precalculated array f_term
    ! psi(ns,nt,nb,lb) = f(E-E0(ns,nt,nb)) * psi_in(ns,nt,nb,lb)
    ! if herm_conjg = True then apply hermitian conjugate of operator f, i.e.
    ! psi(ns,nt,nb,lb) = conjg(f(E-E0(ns,nt,nb))) * psi_in(ns,nt,nb,lb), where
    !  conjg(f) = delta + i/2 * gamma
    subroutine f_energy_op(psi_in, psi, f_term, herm_conjg)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:)
        complex(rp), target, intent(in) :: f_term(0:,0:,0:,-2:)
        logical, optional, intent(in) :: herm_conjg
        logical :: return_herm_conjg
        integer :: ns, nt, nb, is, it, ib, lb, j
        complex(rp), pointer :: f(:,:,:,:)
        complex(rp), target, allocatable :: f_pp(:,:,:,:)

        if (present(herm_conjg)) then
            return_herm_conjg = herm_conjg
        else
            return_herm_conjg = .false.
        end if

        ! if hermitian conjugate = False then just point by f
        ! to original array f_term
        ! if True allocate auxiliary array for f_term^*
        if (.not. return_herm_conjg) then
            f => f_term
        else
            allocate(f_pp, mold=f_term)
            f_pp = conjg(f_term)
            f => f_pp
        end if

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        psi(is,it,ib,lb) = f(is,it,ib,lb) * &
                            & psi_in(is,it,ib,lb)
                    end do
                end do
            end do
        end do

        if (allocated(f_pp)) deallocate(f_pp)

    end subroutine f_energy_op

    ! calculate integral vp\int_0^\infty x^\alpha e^{-\beta x}/(E-x) dx
    ! optimize version - precalculated values of functions below are given
    !  as input parameters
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

    
    ! -------------------------------------------------------------------------
    ! Full operator F(E)
    ! -------------------------------------------------------------------------
    ! operator F(E) acting on full wave function |psi>
    !         (psi+)    
    ! |psi> = (psiS)
    !         (psi-)
    !
    ! F(E)|psi> =
    ! (F++ F+S F+-) (psi+)   (F++ psi+)   (F+S psiS)   (F+- psi-)
    ! (FS+ FSS FS-) (psiS) = (FS+ psi+) + (FSS psiS) + (FS- psi-)    
    ! (F-+ F-S F--) (psi-)   (F-+ psi+)   (F-S psiS)   (F-- psi-)
    ! 
    ! The right-hand sides of "fundamental" terms Vpe_a * f(E-H0) * Vqe_a^*
    ! can be precalculated for elements in the same column for given initial 
    ! vector.


    ! allocate auxiliary arrays for subroutines that calculate F(E)
    ! basis size:
    !  ns = number of symmetric stretch states
    !  nt = number of asymmetric stretch states
    !  nb = number of bending states
    subroutine alloc_aux_arrays_for_f(ns, nt, nb)
        integer, intent(in) :: ns, nt, nb

        print '(A)', 'alloc_aux_arrays_for_f: allocating auxiliary &
            &arrays for F(E)...'

        ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
        if (allocated(pp)) deallocate(pp)
        if (allocated(pp2)) deallocate(pp2)
        
        ! auxiliary arrays for f_column1_op
        if (allocated(rho2in1)) deallocate(rho2in1)
        if (allocated(t2in1)) deallocate(t2in1)
        if (allocated(Qpin1)) deallocate(Qpin1)
        if (allocated(Qp2in1)) deallocate(Qp2in1)
        if (allocated(tQpin1)) deallocate(tQpin1)
        if (allocated(t2Qpin1)) deallocate(t2Qpin1)
        
        if (allocated(vpp0_in1)) deallocate(vpp0_in1)
        if (allocated(vpp2b1_rho2in1)) deallocate(vpp2b1_rho2in1)
        if (allocated(vpp2b2_rho2in1)) deallocate(vpp2b2_rho2in1)
        if (allocated(vpp2u_t2in1)) deallocate(vpp2u_t2in1)
        if (allocated(vps_Qpin1)) deallocate(vps_Qpin1)
        if (allocated(wps_t2Qpin1)) deallocate(wps_t2Qpin1)
        if (allocated(wpp1_Qp2in1)) deallocate(wpp1_Qp2in1)
        if (allocated(wpp2_Qp2in1)) deallocate(wpp2_Qp2in1)
        if (allocated(vpz_tQpin1)) deallocate(vpz_tQpin1)
        if (allocated(vpz_t_vpz_tQpin1)) deallocate(vpz_t_vpz_tQpin1)
        
        ! auxiliary arrays for f_column2_op
        if (allocated(tin2)) deallocate(tin2)
        if (allocated(vsp_in2)) deallocate(vsp_in2)
        if (allocated(vss0_in2)) deallocate(vss0_in2)
        if (allocated(vss2b_rho2in2)) deallocate(vss2b_rho2in2)
        if (allocated(vss2u_t2in2)) deallocate(vss2u_t2in2)
        if (allocated(vsp_Qpin2)) deallocate(vsp_Qpin2)
        if (allocated(vsp_Qmin2)) deallocate(vsp_Qmin2)
        if (allocated(vsz_tin2)) deallocate(vsz_tin2)
        if (allocated(vpz_t_vsz_tin2)) deallocate(vpz_t_vsz_tin2)
        
        ! auxiliary arrays for f_column3_op
        if (allocated(Qmin3)) deallocate(Qmin3)
        if (allocated(Qm2in3)) deallocate(Qm2in3)
        if (allocated(rho2in3)) deallocate(rho2in3)
        if (allocated(t2in3)) deallocate(t2in3)
        if (allocated(wpp1_Qm2in3)) deallocate(wpp1_Qm2in3)
        if (allocated(wpp2_Qm2in3)) deallocate(wpp2_Qm2in3)
        if (allocated(vps_Qmin3)) deallocate(vps_Qmin3)
        if (allocated(wps_t2Qmin3)) deallocate(wps_t2Qmin3)
        if (allocated(vpp0_in3)) deallocate(vpp0_in3)
        if (allocated(vpp2b1_rho2in3)) deallocate(vpp2b1_rho2in3)
        if (allocated(vpp2b2_rho2in3)) deallocate(vpp2b2_rho2in3)
        if (allocated(vpp2u_t2in3)) deallocate(vpp2u_t2in3)
        if (allocated(vpz_tQmin3)) deallocate(vpz_tQmin3)
        if (allocated(vpz_t_vpz_tQmin3)) deallocate(vpz_t_vpz_tQmin3)

        allocate(pp(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(pp2, mold=pp)

        ! auxiliary arrays for f_column1_op
        allocate(rho2in1, mold=pp)
        allocate(t2in1, mold=pp)
        allocate(Qpin1, mold=pp)
        allocate(Qp2in1, mold=pp)
        allocate(tQpin1, mold=pp)
        allocate(t2Qpin1, mold=pp)

        allocate(vpp0_in1, mold=pp)
        allocate(vpp2b1_rho2in1, mold=pp)
        allocate(vpp2b2_rho2in1, mold=pp)
        allocate(vpp2u_t2in1, mold=pp)
        allocate(vps_Qpin1, mold=pp)
        allocate(wps_t2Qpin1, mold=pp)
        allocate(wpp1_Qp2in1, mold=pp)
        allocate(wpp2_Qp2in1, mold=pp)
        allocate(vpz_tQpin1, mold=pp)
        allocate(vpz_t_vpz_tQpin1, mold=pp)

        ! auxiliary arrays for f_column2_op
        allocate(tin2, mold=pp)
        allocate(vsp_in2, mold=pp)
        allocate(vss0_in2, mold=pp)
        allocate(vss2b_rho2in2, mold=pp)
        allocate(vss2u_t2in2, mold=pp)
        allocate(vsp_Qpin2, mold=pp)
        allocate(vsp_Qmin2, mold=pp)
        allocate(vsz_tin2, mold=pp)
        allocate(vpz_t_vsz_tin2, mold=pp)

        ! auxiliary arrays for f_column3_op
        allocate(Qmin3, mold=pp)
        allocate(Qm2in3, mold=pp)
        allocate(rho2in3, mold=pp)
        allocate(t2in3, mold=pp)
        allocate(wpp1_Qm2in3, mold=pp)
        allocate(wpp2_Qm2in3, mold=pp)
        allocate(vps_Qmin3, mold=pp)
        allocate(wps_t2Qmin3, mold=pp)
        allocate(vpp0_in3, mold=pp)
        allocate(vpp2b1_rho2in3, mold=pp)
        allocate(vpp2b2_rho2in3, mold=pp)
        allocate(vpp2u_t2in3, mold=pp)
        allocate(vpz_tQmin3, mold=pp)
        allocate(vpz_t_vpz_tQmin3, mold=pp)

    end subroutine alloc_aux_arrays_for_f

    ! deallocate auxiliary array for subroutines that calculate F(E)
    subroutine dealloc_aux_arrays_for_f()

        print '(A)', 'dealloc_aux_arrays_for_f: deallocating auxiliary &
            &arrays for F(E)...'

        ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
        if (allocated(pp)) deallocate(pp)
        if (allocated(pp2)) deallocate(pp2)
        
        ! auxiliary arrays for f_column1_op
        if (allocated(rho2in1)) deallocate(rho2in1)
        if (allocated(t2in1)) deallocate(t2in1)
        if (allocated(Qpin1)) deallocate(Qpin1)
        if (allocated(Qp2in1)) deallocate(Qp2in1)
        if (allocated(tQpin1)) deallocate(tQpin1)
        if (allocated(t2Qpin1)) deallocate(t2Qpin1)
        
        if (allocated(vpp0_in1)) deallocate(vpp0_in1)
        if (allocated(vpp2b1_rho2in1)) deallocate(vpp2b1_rho2in1)
        if (allocated(vpp2b2_rho2in1)) deallocate(vpp2b2_rho2in1)
        if (allocated(vpp2u_t2in1)) deallocate(vpp2u_t2in1)
        if (allocated(vps_Qpin1)) deallocate(vps_Qpin1)
        if (allocated(wps_t2Qpin1)) deallocate(wps_t2Qpin1)
        if (allocated(wpp1_Qp2in1)) deallocate(wpp1_Qp2in1)
        if (allocated(wpp2_Qp2in1)) deallocate(wpp2_Qp2in1)
        if (allocated(vpz_tQpin1)) deallocate(vpz_tQpin1)
        if (allocated(vpz_t_vpz_tQpin1)) deallocate(vpz_t_vpz_tQpin1)
        
        ! auxiliary arrays for f_column2_op
        if (allocated(tin2)) deallocate(tin2)
        if (allocated(vsp_in2)) deallocate(vsp_in2)
        if (allocated(vss0_in2)) deallocate(vss0_in2)
        if (allocated(vss2b_rho2in2)) deallocate(vss2b_rho2in2)
        if (allocated(vss2u_t2in2)) deallocate(vss2u_t2in2)
        if (allocated(vsp_Qpin2)) deallocate(vsp_Qpin2)
        if (allocated(vsp_Qmin2)) deallocate(vsp_Qmin2)
        if (allocated(vsz_tin2)) deallocate(vsz_tin2)
        if (allocated(vpz_t_vsz_tin2)) deallocate(vpz_t_vsz_tin2)
        
        ! auxiliary arrays for f_column3_op
        if (allocated(Qmin3)) deallocate(Qmin3)
        if (allocated(Qm2in3)) deallocate(Qm2in3)
        if (allocated(rho2in3)) deallocate(rho2in3)
        if (allocated(t2in3)) deallocate(t2in3)
        if (allocated(wpp1_Qm2in3)) deallocate(wpp1_Qm2in3)
        if (allocated(wpp2_Qm2in3)) deallocate(wpp2_Qm2in3)
        if (allocated(vps_Qmin3)) deallocate(vps_Qmin3)
        if (allocated(wps_t2Qmin3)) deallocate(wps_t2Qmin3)
        if (allocated(vpp0_in3)) deallocate(vpp0_in3)
        if (allocated(vpp2b1_rho2in3)) deallocate(vpp2b1_rho2in3)
        if (allocated(vpp2b2_rho2in3)) deallocate(vpp2b2_rho2in3)
        if (allocated(vpp2u_t2in3)) deallocate(vpp2u_t2in3)
        if (allocated(vpz_tQmin3)) deallocate(vpz_tQmin3)
        if (allocated(vpz_t_vpz_tQmin3)) deallocate(vpz_t_vpz_tQmin3)

    end subroutine dealloc_aux_arrays_for_f


    ! full F(E) operator acting on full wave function
    ! return |psi> = F(E)|psi_in>
    ! if herm_conjg = False, then return F(E)|psi_in>
    ! if herm_conjg = True, then return F^T*|psi_in> (act by hermitian 
    !  conjugate of F)
    ! herm_conjg - optional, default is False
    subroutine full_f_op_opt(psi_in, psi, params, herm_conjg)
         complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
         complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
         type(TVdeParams), intent(in) :: params
         logical, optional, intent(in) :: herm_conjg
         complex(rp), allocatable :: psi1(:,:,:,:)
         complex(rp), allocatable :: psi2(:,:,:,:)
         complex(rp), allocatable :: psi3(:,:,:,:)
         integer :: ns, nt, nb, lb
         logical :: hconjg

         if (present(herm_conjg)) then
             hconjg = herm_conjg
         else
             hconjg = .false.
         end if

         ns = size(psi, 1)
         nt = size(psi, 2)
         nb = size(psi, 3)
         lb = ubound(psi, 4)

         psi = (0.0_rp, 0.0_rp)
         allocate(psi1(0:ns-1, 0:nt-1, 0:nb-1, -lb:lb))
         allocate(psi2, mold=psi1)
         allocate(psi3, mold=psi1)

         call f_column1_op(psi_in(:,:,:,:,1), psi1, psi2, psi3, params, hconjg)
         psi(:,:,:,:,1) = psi1
         psi(:,:,:,:,2) = psi2
         psi(:,:,:,:,3) = psi3

         call f_column2_op(psi_in(:,:,:,:,2), psi1, psi2, psi3, params, hconjg)
         psi(:,:,:,:,1) = psi(:,:,:,:,1) + psi1
         psi(:,:,:,:,2) = psi(:,:,:,:,2) + psi2
         psi(:,:,:,:,3) = psi(:,:,:,:,3) + psi3

         call f_column3_op(psi_in(:,:,:,:,3), psi1, psi2, psi3, params, hconjg)
         psi(:,:,:,:,1) = psi(:,:,:,:,1) + psi1
         psi(:,:,:,:,2) = psi(:,:,:,:,2) + psi2
         psi(:,:,:,:,3) = psi(:,:,:,:,3) + psi3

         deallocate(psi1, psi2, psi3)

    end subroutine full_f_op_opt
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! First column elements of F(E)
    ! -------------------------------------------------------------------------
    ! elements of F(E) in the first column, i.e.
    ! return
    !  |psi1> = F++|psi_in>
    !  |psi2> = FS+|psi_in>
    !  |psi3> = F-+|psi_in>
    subroutine f_column1_op(psi_in, psi1, psi2, psi3, params, herm_conjg) 
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi1(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi2(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi3(0:,0:,0:,-2:)
        type(TVdeParams), intent(in) :: params
        logical, optional, intent(in) :: herm_conjg
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call rho2_on_psi(psi_in, rho2in1)
        call t2_on_psi(psi_in, t2in1)
        call Qp_on_psi(psi_in, Qpin1)
        call Qp_on_psi(Qpin1, Qp2in1)
        call t_on_psi(Qpin1, tQpin1)
        call t_on_psi(tQpin1, t2Qpin1)

        call spoly_on_psi(psi_in, vpp0_in1, params%vpp0%a%coefs)
        call spoly_on_psi(rho2in1, vpp2b1_rho2in1, params%vpp2b%a1%coefs)
        call spoly_on_psi(rho2in1, vpp2b2_rho2in1, params%vpp2b%a2%coefs)
        call spoly_on_psi(t2in1, vpp2u_t2in1, params%vpp2u%a%coefs)
        call spoly_on_psi(Qpin1, vps_Qpin1, params%vps%a%coefs)
        call spoly_on_psi(t2Qpin1, wps_t2Qpin1, params%wps%a%coefs)
        call spoly_on_psi(Qp2in1, wpp1_Qp2in1, params%wpp%a1%coefs)
        call spoly_on_psi(Qp2in1, wpp2_Qp2in1, params%wpp%a2%coefs)
        call spoly_on_psi(tQpin1, vpz_tQpin1, params%vpz%a%coefs)

        call f_energy_op(vpz_tQpin1, pp2, f_e_vpz_vpz, hconjg)
        call t_on_psi(pp2, pp)
        call spoly_on_psi(pp, vpz_t_vpz_tQpin1, params%vpz%a%coefs)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F++ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F++ = F++_p+ + F++_s + F++_p- + F++_pz
        ! F++_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp0|psi_in>
        call f_energy_op(vpp0_in1, pp, f_e_vpp0_vpp0, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(vpp0_in1, pp, f_e_vpp0_vpp2b1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp0_in1, pp, f_e_vpp0_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp0_in1, pp, f_e_vpp0_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp0_vpp2b1, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_vpp2b1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp0_vpp2b2, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b1_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b2_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b2_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp0_vpp2u, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2b1_vpp2u, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2b2_vpp2u, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2u_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp


        ! F++_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vps*Q+|psi_in>
        call f_energy_op(vps_Qpin1, pp, f_e_vps_vps, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vps_Qpin1, pp, f_e_vps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! (vps*Q- + wps*t^2*Q-) x wps*t^2*Q+|psi_in>
        call f_energy_op(wps_t2Qpin1, pp, f_e_vps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wps_t2Qpin1, pp, f_e_wps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! F++_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x wpp1*Q+^2|psi_in>
        call f_energy_op(wpp1_Qp2in1, pp, f_e_wpp1_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp1_Qp2in1, pp, f_e_wpp1_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! (wpp1*Q-^2 + wpp2*Q-^2) x wpp2*Q+^2|psi_in>
        call f_energy_op(wpp2_Qp2in1, pp, f_e_wpp1_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp2_Qp2in1, pp, f_e_wpp2_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! F++_pz |psi_in>
        ! vpz*t*Q- x vpz*t*Q+
        call Qm_on_psi(vpz_t_vpz_tQpin1, pp)
        psi1 = psi1 + pp

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS+ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS+ = FS+_p+ + FS+_s + FS+_p- + FS+_pz
        ! FS+_p+ |psi_in>
        ! vspQ+ x vpp0|psi_in>
        call f_energy_op(vpp0_in1, pp, f_e_vpp0_vsp, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vspQ+ x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_vsp, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vspQ+ x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b2_vsp, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vspQ+ x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2u_vsp, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! FS+_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vps*Q+|psi_in>
        call f_energy_op(vps_Qpin1, pp, f_e_vps_vss0, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(vps_Qpin1, pp, f_e_vps_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(vps_Qpin1, pp, f_e_vps_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x wps*t^2*Q+|psi_in>
        call f_energy_op(wps_t2Qpin1, pp, f_e_wps_vss0, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(wps_t2Qpin1, pp, f_e_wps_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(wps_t2Qpin1, pp, f_e_wps_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! FS+_p- |psi_in>
        ! vsp*Q- x wpp1*Q+^2|psi_in>
        call f_energy_op(wpp1_Qp2in1, pp, f_e_vsp_wpp1, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vsp*Q- x wpp2*Q+^2|psi_in>
        call f_energy_op(wpp2_Qp2in1, pp, f_e_vsp_wpp2, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! FS+_pz |psi_in>
        ! vsz*t x vpz*t*Q+|psi_in>
        call f_energy_op(vpz_tQpin1, pp, f_e_vpz_vsz, hconjg)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsz%a%coefs)
        psi2 = psi2 + pp

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-+ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-+ = F-+_p+ + F-+_s + F-+_p- + F-+_pz
        ! F-+_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp0|psi_in>
        call f_energy_op(vpp0_in1, pp, f_e_vpp0_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp0_in1, pp, f_e_vpp0_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b1_rho2in1, pp, f_e_vpp2b1_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b2_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b2_rho2in1, pp, f_e_vpp2b2_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2u_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2u_t2in1, pp, f_e_vpp2u_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! F-+_s |psi_in>
        ! (vps*Q+ + wps*t^2*Q+) x vps*Q+|psi_in>
        call f_energy_op(vps_Qpin1, pp, f_e_vps_vps, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vps_Qpin1, pp, f_e_vps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! (vps*Q+ + wps*t^2*Q+) x wps*t^2*Q+|psi_in>
        call f_energy_op(wps_t2Qpin1, pp, f_e_vps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wps_t2Qpin1, pp, f_e_wps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! F-+_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp1*Q+^2|psi_in>
        call f_energy_op(wpp1_Qp2in1, pp, f_e_vpp0_wpp1, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(wpp1_Qp2in1, pp, f_e_vpp2b1_wpp1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wpp1_Qp2in1, pp, f_e_vpp2b2_wpp1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wpp1_Qp2in1, pp, f_e_vpp2u_wpp1, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp2*Q+^2|psi_in>
        call f_energy_op(wpp2_Qp2in1, pp, f_e_vpp0_wpp2, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(wpp2_Qp2in1, pp, f_e_vpp2b1_wpp2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wpp2_Qp2in1, pp, f_e_vpp2b2_wpp2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wpp2_Qp2in1, pp, f_e_vpp2u_wpp2, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! F-+_pz |psi_in>
        ! vpz*t*Q+ x vpz*t*Q+|psi_in>
        call Qp_on_psi(vpz_t_vpz_tQpin1, pp)
        psi3 = psi3 + pp

    end subroutine f_column1_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Second column elements of F(E)
    ! -------------------------------------------------------------------------
    ! elements of F(E) in the second column, i.e.
    ! return
    !  |psi1> = F+S|psi_in>
    !  |psi2> = FSS|psi_in>
    !  |psi3> = F-S|psi_in>
    subroutine f_column2_op(psi_in, psi1, psi2, psi3, params, herm_conjg) 
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi1(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi2(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi3(0:,0:,0:,-2:)
        type(TVdeParams), intent(in) :: params
        logical, optional, intent(in) :: herm_conjg
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call t_on_psi(psi_in, tin2)
        call spoly_on_psi(psi_in, vsp_in2, params%vsp%a%coefs)
        call Qm_on_psi(vsp_in2, vsp_Qmin2)
        call Qp_on_psi(vsp_in2, vsp_Qpin2)
        call spoly_on_psi(psi_in, vss0_in2, params%vss0%a%coefs)
        
        call rho2_on_psi(psi_in, pp)
        call spoly_on_psi(pp, vss2b_rho2in2, params%vss2b%a%coefs)
        call t_on_psi(tin2, pp)
        call spoly_on_psi(pp, vss2u_t2in2, params%vss2u%a%coefs)

        call spoly_on_psi(tin2, vsz_tin2, params%vsz%a%coefs)

        call f_energy_op(vsz_tin2, pp, f_e_vpz_vsz, hconjg)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, vpz_t_vsz_tin2, params%vpz%a%coefs)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+S element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+S = F+S_p+ + F+S_s + F+S_p- + F+S_pz
        ! F+S_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vsp*Q-|psi_in>
        call f_energy_op(vsp_Qmin2, pp, f_e_vpp0_vsp, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(vsp_Qmin2, pp, f_e_vpp2b1_vsp, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vsp_Qmin2, pp, f_e_vpp2b2_vsp, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vsp_Qmin2, pp, f_e_vpp2u_vsp, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! F+S_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vss0|psi_in>
        call f_energy_op(vss0_in2, pp, f_e_vps_vss0, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vss0_in2, pp, f_e_wps_vss0, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! (vps*Q- + wps*t^2*Q-) x vss2b*rho^2|psi_in>
        call f_energy_op(vss2b_rho2in2, pp, f_e_vps_vss2b, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vss2b_rho2in2, pp, f_e_wps_vss2b, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! (vps*Q- + wps*t^2*Q-) x vss2u*t^2|psi_in>
        call f_energy_op(vss2u_t2in2, pp, f_e_vps_vss2u, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vss2u_t2in2, pp, f_e_wps_vss2u, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! F+S_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x vsp*Qp|psi_in>
        call f_energy_op(vsp_Qpin2, pp, f_e_vsp_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vsp_Qpin2, pp, f_e_vsp_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! F+S_pz |psi_in>
        ! vpz*t*Q- x vsz*t|psi_in>
        call Qm_on_psi(vpz_t_vsz_tin2, pp)
        psi1 = psi1 + pp

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FSS element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FSS = FSS_p+ + FSS_s + FSS_p- + FSS_pz
        ! FSS_p+ |psi_in>
        call f_energy_op(vsp_Qmin2, pp, f_e_vsp_vsp, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! FSS_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss0|psi_in>
        call f_energy_op(vss0_in2, pp, f_e_vss0_vss0, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(vss0_in2, pp, f_e_vss0_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(vss0_in2, pp, f_e_vss0_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss2b*rho^2|psi_in>
        call f_energy_op(vss2b_rho2in2, pp, f_e_vss0_vss2b, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(vss2b_rho2in2, pp, f_e_vss2b_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(vss2b_rho2in2, pp, f_e_vss2b_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss2u*t^2|psi_in>
        call f_energy_op(vss2u_t2in2, pp, f_e_vss0_vss2u, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(vss2u_t2in2, pp, f_e_vss2b_vss2u, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(vss2u_t2in2, pp, f_e_vss2u_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! FSS_p- |psi_in>
        ! vsp*Q- x vsp*Q+|psi_in>
        call f_energy_op(vsp_Qpin2, pp, f_e_vsp_vsp, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! FSS_pz |psi_in>
        ! vsz*t x vsz*t|psi_in>
        call f_energy_op(vsz_tin2, pp, f_e_vsz_vsz, hconjg)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsz%a%coefs)
        psi2 = psi2 + pp

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-S element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-S = F-S_p+ + F-S_s + F-S_p- + F-S_pz
        ! F-S_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x vsp*Q-|psi_in>
        call f_energy_op(vsp_Qmin2, pp, f_e_vsp_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vsp_Qmin2, pp, f_e_vsp_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! F-S_s |psi_in>
        ! (vps*Q+ + wps*t^2*Q+) x vss0|psi_in>
        call f_energy_op(vss0_in2, pp, f_e_vps_vss0, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vss0_in2, pp, f_e_wps_vss0, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! (vps*Q+ + wps*t^2*Q+) x vss2b*rho^2|psi_in>
        call f_energy_op(vss2b_rho2in2, pp, f_e_vps_vss2b, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vss2b_rho2in2, pp, f_e_wps_vss2b, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! (vps*Q+ + wps*t^2*Q+) x vss2u*t^2|psi_in>
        call f_energy_op(vss2u_t2in2, pp, f_e_vps_vss2u, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vss2u_t2in2, pp, f_e_wps_vss2u, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! F-S_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vsp*Q+|psi_in>
        call f_energy_op(vsp_Qpin2, pp, f_e_vpp0_vsp, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(vsp_Qpin2, pp, f_e_vpp2b1_vsp, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vsp_Qpin2, pp, f_e_vpp2b2_vsp, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vsp_Qpin2, pp, f_e_vpp2u_vsp, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! F-S_pz |psi_in>
        ! vpz*t*Q+ x vsz*t|psi_in>
        call Qp_on_psi(vpz_t_vsz_tin2, pp)
        psi3 = psi3 + pp
  
    end subroutine f_column2_op
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Third column elements of F(E)
    ! -------------------------------------------------------------------------
    ! elements of F(E) in the third column, i.e.
    ! return
    !  |psi1> = F+-|psi_in>
    !  |psi2> = FS-|psi_in>
    !  |psi3> = F--|psi_in>
    subroutine f_column3_op(psi_in, psi1, psi2, psi3, params, herm_conjg) 
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi1(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi2(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi3(0:,0:,0:,-2:)
        type(TVdeParams), intent(in) :: params
        logical, optional, intent(in) :: herm_conjg
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call Qm_on_psi(psi_in, Qmin3)
        call Qm_on_psi(Qmin3, Qm2in3)
        call rho2_on_psi(psi_in, rho2in3)
        call t2_on_psi(psi_in, t2in3)

        call spoly_on_psi(Qm2in3, wpp1_Qm2in3, params%wpp%a1%coefs)
        call spoly_on_psi(Qm2in3, wpp2_Qm2in3, params%wpp%a2%coefs)
        call spoly_on_psi(Qmin3, vps_Qmin3, params%vps%a%coefs)

        call Qm_on_psi(t2in3, pp)
        call spoly_on_psi(pp, wps_t2Qmin3, params%wps%a%coefs)
        call spoly_on_psi(psi_in, vpp0_in3, params%vpp0%a%coefs)
        call spoly_on_psi(rho2in3, vpp2b1_rho2in3, params%vpp2b%a1%coefs)
        call spoly_on_psi(rho2in3, vpp2b2_rho2in3, params%vpp2b%a2%coefs)
        call spoly_on_psi(t2in3, vpp2u_t2in3, params%vpp2u%a%coefs)

        call t_on_psi(Qmin3, pp)
        call spoly_on_psi(pp, vpz_tQmin3, params%vpz%a%coefs)
        call f_energy_op(vpz_tQmin3, pp, f_e_vpz_vpz, hconjg)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, vpz_t_vpz_tQmin3, params%vpz%a%coefs)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+- = F+-_p+ + F+-_s + F+-_p- + F+-_pz
        ! F+-_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp1*Q-^2|psi_in>
        call f_energy_op(wpp1_Qm2in3, pp, f_e_vpp0_wpp1, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(wpp1_Qm2in3, pp, f_e_vpp2b1_wpp1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp1_Qm2in3, pp, f_e_vpp2b2_wpp1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp1_Qm2in3, pp, f_e_vpp2u_wpp1, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp2*Q-^2|psi_in>
        call f_energy_op(wpp2_Qm2in3, pp, f_e_vpp0_wpp2, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi1 = psi1 + pp2

        call f_energy_op(wpp2_Qm2in3, pp, f_e_vpp2b1_wpp2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp2_Qm2in3, pp, f_e_vpp2b2_wpp2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wpp2_Qm2in3, pp, f_e_vpp2u_wpp2, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi1 = psi1 + pp

        ! F+-_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vps*Q-|psi_in>
        call f_energy_op(vps_Qmin3, pp, f_e_vps_vps, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vps_Qmin3, pp, f_e_vps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! (vps*Q- + wps*t^2*Q-) x wps*t^2*Q-|psi_in>
        call f_energy_op(wps_t2Qmin3, pp, f_e_vps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi1 = psi1 + pp

        call f_energy_op(wps_t2Qmin3, pp, f_e_wps_wps, hconjg)
        call Qm_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi1 = psi1 + pp2

        ! F+-_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp0|psi_in>
        call f_energy_op(vpp0_in3, pp, f_e_vpp0_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp0_in3, pp, f_e_vpp0_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b2_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b2_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2u_wpp1, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi1 = psi1 + pp

        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2u_wpp2, hconjg)
        call Qm2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi1 = psi1 + pp

        ! F+-_pz |psi_in>
        ! vpz*t*Q- x vpz*t*Q-|psi_in>
        call Qm_on_psi(vpz_t_vpz_tQmin3, pp)
        psi1 = psi1 + pp
       
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS- = FS-_p+ + FS-_s + FS-_p- + FS-_pz
        ! FS-_p+ |psi_in>
        ! vsp*Q+ x wpp1*Q-^2|psi_in>
        call f_energy_op(wpp1_Qm2in3, pp, f_e_vsp_wpp1, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp
        
        ! vsp*Q+ x wpp2*Q-^2|psi_in>
        call f_energy_op(wpp2_Qm2in3, pp, f_e_vsp_wpp2, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp
       
        ! FS-_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vps*Q-|psi_in>
        call f_energy_op(vps_Qmin3, pp, f_e_vps_vss0, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(vps_Qmin3, pp, f_e_vps_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(vps_Qmin3, pp, f_e_vps_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x wps*t^2*Q-|psi_in>
        call f_energy_op(wps_t2Qmin3, pp, f_e_wps_vss0, hconjg)
        call spoly_on_psi(pp, pp2, params%vss0%a%coefs)
        psi2 = psi2 + pp2

        call f_energy_op(wps_t2Qmin3, pp, f_e_wps_vss2b, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2b%a%coefs)
        psi2 = psi2 + pp

        call f_energy_op(wps_t2Qmin3, pp, f_e_wps_vss2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vss2u%a%coefs)
        psi2 = psi2 + pp

        ! FS-_p- |psi_in>
        ! vsp*Q- x vpp0|psi_in>
        call f_energy_op(vpp0_in3, pp, f_e_vpp0_vsp, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vsp*Q- x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_vsp, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vsp*Q- x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b2_vsp, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! vsp*Q- x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2u_vsp, hconjg)
        call Qm_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsp%a%coefs)
        psi2 = psi2 + pp

        ! FS-_pz |psi_in>
        ! vsz*t x vpz*t*Q-|psi_in>
        call f_energy_op(vpz_tQmin3, pp, f_e_vpz_vsz, hconjg)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsz%a%coefs)
        psi2 = psi2 + pp


        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-- = F--_p+ + F--_s + F--_p- + F--_pz
        ! F--_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x wpp1*Q-^2|psi_in>
        call f_energy_op(wpp1_Qm2in3, pp, f_e_wpp1_wpp1, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp
    
        call f_energy_op(wpp1_Qm2in3, pp, f_e_wpp1_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! (wpp1*Q+^2 + wpp2*Q+^2) x wpp2*Q-^2|psi_in>
        call f_energy_op(wpp2_Qm2in3, pp, f_e_wpp1_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a1%coefs)
        psi3 = psi3 + pp
    
        call f_energy_op(wpp2_Qm2in3, pp, f_e_wpp2_wpp2, hconjg)
        call Qp2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%wpp%a2%coefs)
        psi3 = psi3 + pp

        ! F--_s |psi_in>
        ! (vps*Q+  + wps*t^2*Q+) x vps*Q-|psi_in>
        call f_energy_op(vps_Qmin3, pp, f_e_vps_vps, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vps_Qmin3, pp, f_e_vps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! (vps*Q+  + wps*t^2*Q+) x wps*t^2*Q-|psi_in>
        call f_energy_op(wps_t2Qmin3, pp, f_e_vps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vps%a%coefs)
        psi3 = psi3 + pp

        call f_energy_op(wps_t2Qmin3, pp, f_e_wps_wps, hconjg)
        call Qp_on_psi(pp, pp2)
        call t2_on_psi(pp2, pp)
        call spoly_on_psi(pp, pp2, params%wps%a%coefs)
        psi3 = psi3 + pp2

        ! F--_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp0|psi_in>
        call f_energy_op(vpp0_in3, pp, f_e_vpp0_vpp0, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(vpp0_in3, pp, f_e_vpp0_vpp2b1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp0_in3, pp, f_e_vpp0_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp0_in3, pp, f_e_vpp0_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp0_vpp2b1, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_vpp2b1, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b1_rho2in3, pp, f_e_vpp2b1_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp0_vpp2b2, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b1_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b2_vpp2b2, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2b2_rho2in3, pp, f_e_vpp2b2_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2u*t^2|psi_in>
        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp0_vpp2u, hconjg)
        call spoly_on_psi(pp, pp2, params%vpp0%a%coefs)
        psi3 = psi3 + pp2

        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2b1_vpp2u, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a1%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2b2_vpp2u, hconjg)
        call rho2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2b%a2%coefs)
        psi3 = psi3 + pp

        call f_energy_op(vpp2u_t2in3, pp, f_e_vpp2u_vpp2u, hconjg)
        call t2_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpp2u%a%coefs)
        psi3 = psi3 + pp

        ! F--_pz |psi_in>
        ! vpz*t*Q+ x vpz*t*Q-|psi_in>
        call Qp_on_psi(vpz_t_vpz_tQmin3, pp)
        psi3 = psi3 + pp

    end subroutine f_column3_op
    ! #########################################################################

end module fpotential_opt

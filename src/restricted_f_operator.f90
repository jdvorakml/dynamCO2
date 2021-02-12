module restricted_f_operator

    ! =========================================================================
    ! Operator F(E) - Optimized OOP version
    ! =========================================================================
    ! basis in symmetric and asymmetric stretches is restricted to states
    !  (nsmin, nsmax), (ntmin, ntmax), where nsmin or ntmin are not in
    !  general 0
    !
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
    !  1) initiate instance of TRestrictedOperatorF class using init method
    !      type(TRestrictedOperatorF) :: op_f
    !      call op_f%init(ns, nt, nb, vde_params) 
    !       ns = number of symmetric stretch states
    !       nt = number of asymmetric stretch states
    !       nb = number of bending states
    !       vde_params = parameters of continuum coupling
    !  2) precalculate energy terms for energy E (tot_energy)
    !      call f_op%precalc_energy_terms(tot_energy)
    !  3) apply F(E) on vector
    !      call f_op%apply_op(psi_in, psi, herm_conjg)
    !       if herm_conjg = False, then |psi> = F(E)|psi_in>
    !       if herm_conjg = True, then |psi> = F(E)^T*|psi_in>, where F(E)^T*
    !        is hermitian conjugate of F(E)
    ! #########################################################################

    use envir
    use basis
    use model_params
    use lho_operators, only: lval
    use psi_operators
    implicit none

    private
    public :: TRestrictedOperatorF

    ! -------------------------------------------------------------------------
    ! F(E) operator class
    ! -------------------------------------------------------------------------
    type :: TRestrictedOperatorF
        ! basis size
        integer, private :: ns
        integer, private :: nt
        integer, private :: nb
        ! lowest states for sym and asym stretches
        integer, private :: nsmin
        integer, private :: ntmin
        integer, private :: nbmin
        ! vibrational frequencies
        real(rp), private :: omg_sym
        real(rp), private :: omg_bend
        real(rp), private :: omg_asym
        ! parameters of continuum coupling Vde
        type(TVdeParams), private :: vde_parameters
        ! basis reduction type
        type(TBasisMask), private :: basis_mask
        ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
        complex(rp), allocatable, private :: pp(:,:,:,:), pp2(:,:,:,:)
        ! auxiliary arrays for f_column1_op
        complex(rp), allocatable, private :: rho2in1(:,:,:,:)
        complex(rp), allocatable, private :: t2in1(:,:,:,:)
        complex(rp), allocatable, private :: Qpin1(:,:,:,:)
        complex(rp), allocatable, private :: Qp2in1(:,:,:,:)
        complex(rp), allocatable, private :: tQpin1(:,:,:,:)
        complex(rp), allocatable, private :: t2Qpin1(:,:,:,:)
        complex(rp), allocatable, private :: vpp0_in1(:,:,:,:)
        complex(rp), allocatable, private :: vpp2b1_rho2in1(:,:,:,:)
        complex(rp), allocatable, private :: vpp2b2_rho2in1(:,:,:,:)
        complex(rp), allocatable, private :: vpp2u_t2in1(:,:,:,:)
        complex(rp), allocatable, private :: vps_Qpin1(:,:,:,:)
        complex(rp), allocatable, private :: wps_t2Qpin1(:,:,:,:)
        complex(rp), allocatable, private :: wpp1_Qp2in1(:,:,:,:)
        complex(rp), allocatable, private :: wpp2_Qp2in1(:,:,:,:)
        complex(rp), allocatable, private :: vpz_tQpin1(:,:,:,:)
        complex(rp), allocatable, private :: vpz_t_vpz_tQpin1(:,:,:,:)
        ! auxiliary arrays for f_column2_op
        complex(rp), allocatable, private :: tin2(:,:,:,:)
        complex(rp), allocatable, private :: vsp_in2(:,:,:,:)
        complex(rp), allocatable, private :: vss0_in2(:,:,:,:)
        complex(rp), allocatable, private :: vss2b_rho2in2(:,:,:,:)
        complex(rp), allocatable, private :: vss2u_t2in2(:,:,:,:)
        complex(rp), allocatable, private :: vsp_Qpin2(:,:,:,:)
        complex(rp), allocatable, private :: vsp_Qmin2(:,:,:,:)
        complex(rp), allocatable, private :: vsz_tin2(:,:,:,:)
        complex(rp), allocatable, private :: vpz_t_vsz_tin2(:,:,:,:)
        ! auxiliary arrays for f_column3_op
        complex(rp), allocatable, private :: Qmin3(:,:,:,:)
        complex(rp), allocatable, private :: Qm2in3(:,:,:,:)
        complex(rp), allocatable, private :: rho2in3(:,:,:,:)
        complex(rp), allocatable, private :: t2in3(:,:,:,:)
        complex(rp), allocatable, private :: wpp1_Qm2in3(:,:,:,:)
        complex(rp), allocatable, private :: wpp2_Qm2in3(:,:,:,:)
        complex(rp), allocatable, private :: vps_Qmin3(:,:,:,:)
        complex(rp), allocatable, private :: wps_t2Qmin3(:,:,:,:)
        complex(rp), allocatable, private :: vpp0_in3(:,:,:,:)
        complex(rp), allocatable, private :: vpp2b1_rho2in3(:,:,:,:)
        complex(rp), allocatable, private :: vpp2b2_rho2in3(:,:,:,:)
        complex(rp), allocatable, private :: vpp2u_t2in3(:,:,:,:)
        complex(rp), allocatable, private :: vpz_tQmin3(:,:,:,:)
        complex(rp), allocatable, private :: vpz_t_vpz_tQmin3(:,:,:,:)

        ! auxiliary arrays to store energy-dependent terms of F(E) operator
        complex(rp), allocatable, private :: f_e_vpp0_vpp0(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_vpp2b1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_vpp2b2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_vpp2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_vpp2b1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_vpp2b2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_vpp2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b2_vpp2b2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b2_vpp2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2u_vpp2u(:,:,:)
        complex(rp), allocatable, private :: f_e_wpp1_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_wpp1_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_wpp2_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_vsp_vsp(:,:,:)
        complex(rp), allocatable, private :: f_e_vss0_vss0(:,:,:)
        complex(rp), allocatable, private :: f_e_vss0_vss2b(:,:,:)
        complex(rp), allocatable, private :: f_e_vss0_vss2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vss2b_vss2b(:,:,:)
        complex(rp), allocatable, private :: f_e_vss2b_vss2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vss2u_vss2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vsz_vsz(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_vsp(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_vsp(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b2_vsp(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2u_vsp(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b2_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2u_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp0_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b1_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2b2_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_vpp2u_wpp2(:,:,:)
        complex(rp), allocatable, private :: f_e_vps_vss0(:,:,:)
        complex(rp), allocatable, private :: f_e_vps_vss2b(:,:,:)
        complex(rp), allocatable, private :: f_e_vps_vss2u(:,:,:)
        complex(rp), allocatable, private :: f_e_wps_vss0(:,:,:)
        complex(rp), allocatable, private :: f_e_wps_vss2b(:,:,:)
        complex(rp), allocatable, private :: f_e_wps_vss2u(:,:,:)
        complex(rp), allocatable, private :: f_e_vps_vps(:,:,:)
        complex(rp), allocatable, private :: f_e_vps_wps(:,:,:)
        complex(rp), allocatable, private :: f_e_wps_wps(:,:,:)
        complex(rp), allocatable, private :: f_e_vpz_vsz(:,:,:)
        complex(rp), allocatable, private :: f_e_vpz_vpz(:,:,:)
        complex(rp), allocatable, private :: f_e_vsp_wpp1(:,:,:)
        complex(rp), allocatable, private :: f_e_vsp_wpp2(:,:,:)

        contains
            ! initialize object
            procedure, pass :: init => init_f
            ! precalculate all energy-dependent terms
            procedure, pass :: precalc_energy_terms
            ! apply operator F(E)
            procedure, pass :: apply_op => apply_op_f
            final :: destructor_TRestrictedOperatorF

    end type TRestrictedOperatorF
    ! #########################################################################

    contains

    ! initialize instance of TRestrictedOperatorF
    ! ns = number of symmetric stretch basis states
    ! nt = number of asymmetric stretch basis states
    ! nb = number of bending basis states
    ! omegas = [omg_sym, omg_bend, omg_asym] - vib freqs
    ! vde_params = parameters of continuum coupling
    subroutine init_f(self, nsmin, ntmin, nbmin, ns, nt, nb, omegas, vde_params, &
            & basis_mask) 
        class(TRestrictedOperatorF), intent(inout) :: self
        integer, intent(in) :: nsmin, ntmin, nbmin, ns, nt, nb
        real(rp), intent(in) :: omegas(3)
        type(TVdeParams), intent(in) :: vde_params
        type(TBasisMask), optional, intent(in) :: basis_mask

        self%nsmin = nsmin
        self%ntmin = ntmin
        self%nbmin = nbmin
        self%ns = ns
        self%nt = nt
        self%nb = nb
        self%omg_sym = omegas(1)
        self%omg_bend = omegas(2)
        self%omg_asym = omegas(3)
        self%vde_parameters = vde_params

        if (present(basis_mask)) then
            self%basis_mask = basis_mask
        else
            self%basis_mask%use_mask = .false.
        end if

        !print '(A)', 'TRestrictedOperatorF: allocating auxiliary arrays...'
        call alloc_aux_arrays_for_f(self)

    end subroutine init_f


    subroutine destructor_TRestrictedOperatorF(self)
        type(TRestrictedOperatorF), intent(inout) :: self

        print '(A)', 'TRestrictedOperatorF: deallocating energy arrays...'
        call dealloc_all_f_energy_terms(self)
        print '(A)', 'TRestrictedOperatorF: deallocating auxiliary arrays...'
        call dealloc_aux_arrays_for_f(self)

    end subroutine destructor_TRestrictedOperatorF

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
    !  Vde2_epart = (b2*e)^alp2 * exp(-b2*e)
    !  delta(e) = v.p.\int dx Vde1_epart * (e - x)^-1 * Vde2_epart = 
    !           = b1^alp1 * b2^alp2 * delta_int(e, alp1+alp2, b1+b2)
    !  gamma(e) = 2 * pi * Vde1_epart * Vde2_epart
    !           = 2 * pi * b1^alp1 * b2^alp2 * e^(alp1+alp2) * exp(-(b1+b2)*e)
    ! 
    subroutine precalc_energy_terms(self, tot_energy)
        class(TRestrictedOperatorF), intent(inout) :: self
        real(rp), intent(in) :: tot_energy
        type(TVdeParams) :: params
        real(rp) :: alp1, alp2, b1, b2, omg_sym, omg_bend, omg_asym
        integer :: nsmin, ntmin, nsmax, ntmax, nbmin, nbmax

        params = self%vde_parameters
        omg_sym = self%omg_sym
        omg_bend = self%omg_bend
        omg_asym = self%omg_asym

        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin
        nsmax = nsmin + self%ns - 1
        ntmax = ntmin + self%nt - 1
        nbmax = nbmin + self%nb - 1

        if (allocated(self%f_e_vpp0_vpp0)) deallocate(self%f_e_vpp0_vpp0)
        if (allocated(self%f_e_vpp0_vpp2b1)) deallocate(self%f_e_vpp0_vpp2b1)
        if (allocated(self%f_e_vpp0_vpp2b2)) deallocate(self%f_e_vpp0_vpp2b2)
        if (allocated(self%f_e_vpp0_vpp2u)) deallocate(self%f_e_vpp0_vpp2u)
        if (allocated(self%f_e_vpp2b1_vpp2b1)) deallocate(self%f_e_vpp2b1_vpp2b1)
        if (allocated(self%f_e_vpp2b1_vpp2b2)) deallocate(self%f_e_vpp2b1_vpp2b2)
        if (allocated(self%f_e_vpp2b1_vpp2u)) deallocate(self%f_e_vpp2b1_vpp2u)
        if (allocated(self%f_e_vpp2b2_vpp2b2)) deallocate(self%f_e_vpp2b2_vpp2b2)
        if (allocated(self%f_e_vpp2b2_vpp2u)) deallocate(self%f_e_vpp2b2_vpp2u)
        if (allocated(self%f_e_vpp2u_vpp2u)) deallocate(self%f_e_vpp2u_vpp2u)
        if (allocated(self%f_e_wpp1_wpp1)) deallocate(self%f_e_wpp1_wpp1)
        if (allocated(self%f_e_wpp1_wpp2)) deallocate(self%f_e_wpp1_wpp2)
        if (allocated(self%f_e_wpp2_wpp2)) deallocate(self%f_e_wpp2_wpp2)
        if (allocated(self%f_e_vsp_vsp)) deallocate(self%f_e_vsp_vsp)
        if (allocated(self%f_e_vss0_vss0)) deallocate(self%f_e_vss0_vss0)
        if (allocated(self%f_e_vss0_vss2b)) deallocate(self%f_e_vss0_vss2b)
        if (allocated(self%f_e_vss0_vss2u)) deallocate(self%f_e_vss0_vss2u)
        if (allocated(self%f_e_vss2b_vss2b)) deallocate(self%f_e_vss2b_vss2b)
        if (allocated(self%f_e_vss2b_vss2u)) deallocate(self%f_e_vss2b_vss2u)
        if (allocated(self%f_e_vss2u_vss2u)) deallocate(self%f_e_vss2u_vss2u)
        if (allocated(self%f_e_vsz_vsz)) deallocate(self%f_e_vsz_vsz)
        if (allocated(self%f_e_vpp0_vsp)) deallocate(self%f_e_vpp0_vsp)
        if (allocated(self%f_e_vpp2b1_vsp)) deallocate(self%f_e_vpp2b1_vsp)
        if (allocated(self%f_e_vpp2b2_vsp)) deallocate(self%f_e_vpp2b2_vsp)
        if (allocated(self%f_e_vpp2u_vsp)) deallocate(self%f_e_vpp2u_vsp)
        if (allocated(self%f_e_vpp0_wpp1)) deallocate(self%f_e_vpp0_wpp1)
        if (allocated(self%f_e_vpp2b1_wpp1)) deallocate(self%f_e_vpp2b1_wpp1)
        if (allocated(self%f_e_vpp2b2_wpp1)) deallocate(self%f_e_vpp2b2_wpp1)
        if (allocated(self%f_e_vpp2u_wpp1)) deallocate(self%f_e_vpp2u_wpp1)
        if (allocated(self%f_e_vpp0_wpp2)) deallocate(self%f_e_vpp0_wpp2)
        if (allocated(self%f_e_vpp2b1_wpp2)) deallocate(self%f_e_vpp2b1_wpp2)
        if (allocated(self%f_e_vpp2b2_wpp2)) deallocate(self%f_e_vpp2b2_wpp2)
        if (allocated(self%f_e_vpp2u_wpp2)) deallocate(self%f_e_vpp2u_wpp2)
        if (allocated(self%f_e_vps_vss0)) deallocate(self%f_e_vps_vss0)
        if (allocated(self%f_e_vps_vss2b)) deallocate(self%f_e_vps_vss2b)
        if (allocated(self%f_e_vps_vss2u)) deallocate(self%f_e_vps_vss2u)
        if (allocated(self%f_e_wps_vss0)) deallocate(self%f_e_wps_vss0)
        if (allocated(self%f_e_wps_vss2b)) deallocate(self%f_e_wps_vss2b)
        if (allocated(self%f_e_wps_vss2u)) deallocate(self%f_e_wps_vss2u)
        if (allocated(self%f_e_vps_vps)) deallocate(self%f_e_vps_vps)
        if (allocated(self%f_e_vps_wps)) deallocate(self%f_e_vps_wps)
        if (allocated(self%f_e_wps_wps)) deallocate(self%f_e_wps_wps)
        if (allocated(self%f_e_vpz_vsz)) deallocate(self%f_e_vpz_vsz)
        if (allocated(self%f_e_vpz_vpz)) deallocate(self%f_e_vpz_vpz)
        if (allocated(self%f_e_vsp_wpp1)) deallocate(self%f_e_vsp_wpp1)
        if (allocated(self%f_e_vsp_wpp2)) deallocate(self%f_e_vsp_wpp2)

        allocate(self%f_e_vpp0_vsp(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_vpp0(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_vpp2b1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_vpp2b2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_vpp2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_vpp2b1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_vpp2b2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_vpp2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b2_vpp2b2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b2_vpp2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2u_vpp2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wpp1_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wpp1_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wpp2_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vsp_vsp(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss0_vss0(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss0_vss2b(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss0_vss2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss2b_vss2b(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss2b_vss2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vss2u_vss2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vsz_vsz(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_vsp(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b2_vsp(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2u_vsp(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b2_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2u_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp0_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b1_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2b2_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpp2u_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vps_vss0(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vps_vss2b(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vps_vss2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wps_vss0(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wps_vss2b(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wps_vss2u(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vps_vps(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vps_wps(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_wps_wps(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpz_vsz(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vpz_vpz(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vsp_wpp1(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))
        allocate(self%f_e_vsp_wpp2(nsmin:nsmax,ntmin:ntmax,nbmin:nbmax))

        ! vpp0 & vpp0
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_vpp0, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & vpp2b1
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_vpp2b1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & vpp2b2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_vpp2b2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & vpp2u
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_vpp2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & vpp2b1
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_vpp2b1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & vpp2b2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_vpp2b2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & vpp2u
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_vpp2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b2 & vpp2b2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b2_vpp2b2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b2 & vpp2u
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b2_vpp2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2u & vpp2u
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2u_vpp2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wpp1 & wpp1
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wpp1_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wpp1 & wpp2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wpp1_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wpp2 & wpp2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wpp2_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vsp & vsp
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vsp_vsp, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss0 & vss0
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss0_vss0, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss0 & vss2b
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss0_vss2b, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss0 & vss2u
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss0_vss2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss2b & vss2b
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss2b_vss2b, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss2b & vss2u
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss2b_vss2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vss2u & vss2u
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vss2u_vss2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vsz & vsz
        alp1 = params%vsz%alp
        b1 = params%vsz%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vsz_vsz, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & vsp
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_vsp, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & vsp
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_vsp, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b2 & vsp
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b2_vsp, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2u & vsp
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2u_vsp, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & wpp1
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & wpp1
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b2 & wpp1
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b2_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2u & wpp1
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2u_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp0 & wpp2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp0_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b1 & wpp2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b1_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2b2 & wpp2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2b2_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpp2u & wpp2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpp2u_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vps & vss0
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vps_vss0, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vps & vss2b
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vps_vss2b, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vps & vss2u
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vps_vss2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wps & vss0
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wps_vss0, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wps & vss2b
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wps_vss2b, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wps & vss2u
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wps_vss2u, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vps & vps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vps_vps, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vps & wps
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vps_wps, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! wps & wps
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_wps_wps, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpz & vsz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpz_vsz, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vpz & vpz
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = alp1
        b2 = b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vpz_vpz, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vsp & wpp1
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vsp_wpp1, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

        ! vsp & wpp2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        call calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, self%f_e_vsp_wpp2, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)

    end subroutine precalc_energy_terms


    ! deallocate auxiliary arrays for energy terms of F(E)
    subroutine dealloc_all_f_energy_terms(self)
        class(TRestrictedOperatorF), intent(inout) :: self

        if (allocated(self%f_e_vpp0_vpp0)) deallocate(self%f_e_vpp0_vpp0)
        if (allocated(self%f_e_vpp0_vpp2b1)) deallocate(self%f_e_vpp0_vpp2b1)
        if (allocated(self%f_e_vpp0_vpp2b2)) deallocate(self%f_e_vpp0_vpp2b2)
        if (allocated(self%f_e_vpp0_vpp2u)) deallocate(self%f_e_vpp0_vpp2u)
        if (allocated(self%f_e_vpp2b1_vpp2b1)) deallocate(self%f_e_vpp2b1_vpp2b1)
        if (allocated(self%f_e_vpp2b1_vpp2b2)) deallocate(self%f_e_vpp2b1_vpp2b2)
        if (allocated(self%f_e_vpp2b1_vpp2u)) deallocate(self%f_e_vpp2b1_vpp2u)
        if (allocated(self%f_e_vpp2b2_vpp2b2)) deallocate(self%f_e_vpp2b2_vpp2b2)
        if (allocated(self%f_e_vpp2b2_vpp2u)) deallocate(self%f_e_vpp2b2_vpp2u)
        if (allocated(self%f_e_vpp2u_vpp2u)) deallocate(self%f_e_vpp2u_vpp2u)
        if (allocated(self%f_e_wpp1_wpp1)) deallocate(self%f_e_wpp1_wpp1)
        if (allocated(self%f_e_wpp1_wpp2)) deallocate(self%f_e_wpp1_wpp2)
        if (allocated(self%f_e_wpp2_wpp2)) deallocate(self%f_e_wpp2_wpp2)
        if (allocated(self%f_e_vsp_vsp)) deallocate(self%f_e_vsp_vsp)
        if (allocated(self%f_e_vss0_vss0)) deallocate(self%f_e_vss0_vss0)
        if (allocated(self%f_e_vss0_vss2b)) deallocate(self%f_e_vss0_vss2b)
        if (allocated(self%f_e_vss0_vss2u)) deallocate(self%f_e_vss0_vss2u)
        if (allocated(self%f_e_vss2b_vss2b)) deallocate(self%f_e_vss2b_vss2b)
        if (allocated(self%f_e_vss2b_vss2u)) deallocate(self%f_e_vss2b_vss2u)
        if (allocated(self%f_e_vss2u_vss2u)) deallocate(self%f_e_vss2u_vss2u)
        if (allocated(self%f_e_vsz_vsz)) deallocate(self%f_e_vsz_vsz)
        if (allocated(self%f_e_vpp0_vsp)) deallocate(self%f_e_vpp0_vsp)
        if (allocated(self%f_e_vpp2b1_vsp)) deallocate(self%f_e_vpp2b1_vsp)
        if (allocated(self%f_e_vpp2b2_vsp)) deallocate(self%f_e_vpp2b2_vsp)
        if (allocated(self%f_e_vpp2u_vsp)) deallocate(self%f_e_vpp2u_vsp)
        if (allocated(self%f_e_vpp0_wpp1)) deallocate(self%f_e_vpp0_wpp1)
        if (allocated(self%f_e_vpp2b1_wpp1)) deallocate(self%f_e_vpp2b1_wpp1)
        if (allocated(self%f_e_vpp2b2_wpp1)) deallocate(self%f_e_vpp2b2_wpp1)
        if (allocated(self%f_e_vpp2u_wpp1)) deallocate(self%f_e_vpp2u_wpp1)
        if (allocated(self%f_e_vpp0_wpp2)) deallocate(self%f_e_vpp0_wpp2)
        if (allocated(self%f_e_vpp2b1_wpp2)) deallocate(self%f_e_vpp2b1_wpp2)
        if (allocated(self%f_e_vpp2b2_wpp2)) deallocate(self%f_e_vpp2b2_wpp2)
        if (allocated(self%f_e_vpp2u_wpp2)) deallocate(self%f_e_vpp2u_wpp2)
        if (allocated(self%f_e_vps_vss0)) deallocate(self%f_e_vps_vss0)
        if (allocated(self%f_e_vps_vss2b)) deallocate(self%f_e_vps_vss2b)
        if (allocated(self%f_e_vps_vss2u)) deallocate(self%f_e_vps_vss2u)
        if (allocated(self%f_e_wps_vss0)) deallocate(self%f_e_wps_vss0)
        if (allocated(self%f_e_wps_vss2b)) deallocate(self%f_e_wps_vss2b)
        if (allocated(self%f_e_wps_vss2u)) deallocate(self%f_e_wps_vss2u)
        if (allocated(self%f_e_vps_vps)) deallocate(self%f_e_vps_vps)
        if (allocated(self%f_e_vps_wps)) deallocate(self%f_e_vps_wps)
        if (allocated(self%f_e_wps_wps)) deallocate(self%f_e_wps_wps)
        if (allocated(self%f_e_vpz_vsz)) deallocate(self%f_e_vpz_vsz)
        if (allocated(self%f_e_vpz_vpz)) deallocate(self%f_e_vpz_vpz)
        if (allocated(self%f_e_vsp_wpp1)) deallocate(self%f_e_vsp_wpp1)
        if (allocated(self%f_e_vsp_wpp2)) deallocate(self%f_e_vsp_wpp2)

    end subroutine dealloc_all_f_energy_terms

    ! calculate energy-dependent term of F(E) for one combination of
    ! continuum-coupling terms (diagonal elements f(E-En, alp1, alp2, b1, b2))
    ! given by alp1, alp2, b1, b2 and return it as f_term array for
    ! given energy tot_energy
    ! omg_sym, omg_bend, omg_asym - vibrational frequencies
    subroutine calc_f_e_term(nsmin, ntmin, nbmin, tot_energy, f_term, alp1, alp2, &
            & b1, b2, omg_sym, omg_bend, omg_asym)
        integer, intent(in) :: nsmin, ntmin, nbmin
        real(rp), intent(in) :: tot_energy, alp1, alp2, b1, b2, &
            & omg_sym, omg_bend, omg_asym
        complex(rp), intent(out) :: f_term(nsmin:,ntmin:,nbmin:)
        real(rp) :: alpha, beta, a, api, gal, piOsin, cosal, ele, del, gm, en
        integer :: ns, nt, nb, ib, it, is, nsmax, ntmax, nbmax

        ns = size(f_term, 1)
        nt = size(f_term, 2)
        nb = size(f_term, 3)
        nsmax = nsmin + ns - 1
        ntmax = ntmin + nt - 1
        nbmax = nbmin + nb - 1

        f_term = (0.0_rp, 0.0_rp)

        alpha = alp1 + alp2
        beta = b1 + b2
        a = b1**alp1 * b2**alp2
        api = pi * a
    
        ! precalculate functions for delta integral
        gal = gamma(alpha) !Euler Gamma function
        piOsin = pi / sin(pi * alpha)
        cosal = cos(pi * alpha)

        do ib = nbmin, nbmax
            do it = ntmin, ntmax
                do is = nsmin, nsmax
                    en = neutral_energy(is, it, ib, omg_sym, omg_bend, omg_asym)
                    ele = tot_energy - en
                    del = a * delta_int_opt(ele, alpha, beta, gal, &
                        & piOsin, cosal)
                    if (ele < 0.0_rp) then
                        gm = 0.0_rp
                    else
                        gm = api * ele**alpha * exp(-beta * ele)
                    end if
                    f_term(is,it,ib) = del - imag_i * gm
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
    subroutine f_energy_op(nsmin, ntmin, nbmin, psi_in, psi, f_term, herm_conjg, &
            & basis_mask)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi_in(nsmin:,ntmin:,nbmin:,-2:)
        complex(rp), intent(out) :: psi(nsmin:,ntmin:,nbmin:,-2:)
        complex(rp), target, intent(in) :: f_term(nsmin:,ntmin:,nbmin:)
        logical, optional, intent(in) :: herm_conjg
        type(TBasisMask), optional, intent(in) :: basis_mask
        logical :: return_herm_conjg
        integer :: ns, nt, nb, is, it, ib, lb, j, nsmax, ntmax, nbmax
        complex(rp), pointer :: f(:,:,:)
        complex(rp), target, allocatable :: f_pp(:,:,:)
        logical :: use_mask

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

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        nsmax = nsmin + ns - 1
        ntmax = ntmin + nt - 1
        nbmax = nbmin + nb - 1

        psi = (0.0_rp, 0.0_rp)

        if (use_mask) then
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, basis_mask%nt_for_ib(ib) - 1
                        do is = 0, basis_mask%ns_for_it_ib(it, ib) - 1
                            psi(is,it,ib,lb) = f(is,it,ib) * &
                                & psi_in(is,it,ib,lb)
                        end do
                    end do
                end do
            end do

        else
            do ib = nbmin, nbmax
                j = lval(ib)
                do lb = -j, j, 2
                    do it = ntmin, ntmax
                        do is = nsmin, nsmax
                            psi(is,it,ib,lb) = f(is,it,ib) * &
                                & psi_in(is,it,ib,lb)
                        end do
                    end do
                end do
            end do
        end if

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
    !
    ! allocate auxiliary arrays for subroutines that calculate F(E)
    subroutine alloc_aux_arrays_for_f(self)
        class(TRestrictedOperatorF), intent(inout) :: self
        integer :: nsmin, ntmin, nsmax, ntmax, nbmin, nbmax

        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin
        nsmax = nsmin + self%ns - 1
        ntmax = ntmin + self%nt - 1
        nbmax = nbmin + self%nb - 1

        ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
        if (allocated(self%pp)) deallocate(self%pp)
        if (allocated(self%pp2)) deallocate(self%pp2)
        
        ! auxiliary arrays for f_column1_op
        if (allocated(self%rho2in1)) deallocate(self%rho2in1)
        if (allocated(self%t2in1)) deallocate(self%t2in1)
        if (allocated(self%Qpin1)) deallocate(self%Qpin1)
        if (allocated(self%Qp2in1)) deallocate(self%Qp2in1)
        if (allocated(self%tQpin1)) deallocate(self%tQpin1)
        if (allocated(self%t2Qpin1)) deallocate(self%t2Qpin1)
        
        if (allocated(self%vpp0_in1)) deallocate(self%vpp0_in1)
        if (allocated(self%vpp2b1_rho2in1)) deallocate(self%vpp2b1_rho2in1)
        if (allocated(self%vpp2b2_rho2in1)) deallocate(self%vpp2b2_rho2in1)
        if (allocated(self%vpp2u_t2in1)) deallocate(self%vpp2u_t2in1)
        if (allocated(self%vps_Qpin1)) deallocate(self%vps_Qpin1)
        if (allocated(self%wps_t2Qpin1)) deallocate(self%wps_t2Qpin1)
        if (allocated(self%wpp1_Qp2in1)) deallocate(self%wpp1_Qp2in1)
        if (allocated(self%wpp2_Qp2in1)) deallocate(self%wpp2_Qp2in1)
        if (allocated(self%vpz_tQpin1)) deallocate(self%vpz_tQpin1)
        if (allocated(self%vpz_t_vpz_tQpin1)) deallocate(self%vpz_t_vpz_tQpin1)
        
        ! auxiliary arrays for f_column2_op
        if (allocated(self%tin2)) deallocate(self%tin2)
        if (allocated(self%vsp_in2)) deallocate(self%vsp_in2)
        if (allocated(self%vss0_in2)) deallocate(self%vss0_in2)
        if (allocated(self%vss2b_rho2in2)) deallocate(self%vss2b_rho2in2)
        if (allocated(self%vss2u_t2in2)) deallocate(self%vss2u_t2in2)
        if (allocated(self%vsp_Qpin2)) deallocate(self%vsp_Qpin2)
        if (allocated(self%vsp_Qmin2)) deallocate(self%vsp_Qmin2)
        if (allocated(self%vsz_tin2)) deallocate(self%vsz_tin2)
        if (allocated(self%vpz_t_vsz_tin2)) deallocate(self%vpz_t_vsz_tin2)
        
        ! auxiliary arrays for f_column3_op
        if (allocated(self%Qmin3)) deallocate(self%Qmin3)
        if (allocated(self%Qm2in3)) deallocate(self%Qm2in3)
        if (allocated(self%rho2in3)) deallocate(self%rho2in3)
        if (allocated(self%t2in3)) deallocate(self%t2in3)
        if (allocated(self%wpp1_Qm2in3)) deallocate(self%wpp1_Qm2in3)
        if (allocated(self%wpp2_Qm2in3)) deallocate(self%wpp2_Qm2in3)
        if (allocated(self%vps_Qmin3)) deallocate(self%vps_Qmin3)
        if (allocated(self%wps_t2Qmin3)) deallocate(self%wps_t2Qmin3)
        if (allocated(self%vpp0_in3)) deallocate(self%vpp0_in3)
        if (allocated(self%vpp2b1_rho2in3)) deallocate(self%vpp2b1_rho2in3)
        if (allocated(self%vpp2b2_rho2in3)) deallocate(self%vpp2b2_rho2in3)
        if (allocated(self%vpp2u_t2in3)) deallocate(self%vpp2u_t2in3)
        if (allocated(self%vpz_tQmin3)) deallocate(self%vpz_tQmin3)
        if (allocated(self%vpz_t_vpz_tQmin3)) deallocate(self%vpz_t_vpz_tQmin3)

        allocate(self%pp(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%pp2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))

        ! auxiliary arrays for f_column1_op
        allocate(self%rho2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%t2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%Qpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%Qp2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%tQpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%t2Qpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))

        allocate(self%vpp0_in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2b1_rho2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2b2_rho2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2u_t2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vps_Qpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wps_t2Qpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wpp1_Qp2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wpp2_Qp2in1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpz_tQpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpz_t_vpz_tQpin1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))

        ! auxiliary arrays for f_column2_op
        allocate(self%tin2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vsp_in2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vss0_in2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vss2b_rho2in2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vss2u_t2in2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vsp_Qpin2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vsp_Qmin2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vsz_tin2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpz_t_vsz_tin2(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))

        ! auxiliary arrays for f_column3_op
        allocate(self%Qmin3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%Qm2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%rho2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%t2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wpp1_Qm2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wpp2_Qm2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vps_Qmin3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%wps_t2Qmin3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp0_in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2b1_rho2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2b2_rho2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpp2u_t2in3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpz_tQmin3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))
        allocate(self%vpz_t_vpz_tQmin3(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -2:2))

    end subroutine alloc_aux_arrays_for_f

    ! deallocate auxiliary array for subroutines that calculate F(E)
    subroutine dealloc_aux_arrays_for_f(self)
        class(TRestrictedOperatorF), intent(inout) :: self

        ! auxiliary arrays for f_column1_op, f_column2_op, f_column3_op
        if (allocated(self%pp)) deallocate(self%pp)
        if (allocated(self%pp2)) deallocate(self%pp2)
        
        ! auxiliary arrays for f_column1_op
        if (allocated(self%rho2in1)) deallocate(self%rho2in1)
        if (allocated(self%t2in1)) deallocate(self%t2in1)
        if (allocated(self%Qpin1)) deallocate(self%Qpin1)
        if (allocated(self%Qp2in1)) deallocate(self%Qp2in1)
        if (allocated(self%tQpin1)) deallocate(self%tQpin1)
        if (allocated(self%t2Qpin1)) deallocate(self%t2Qpin1)
        
        if (allocated(self%vpp0_in1)) deallocate(self%vpp0_in1)
        if (allocated(self%vpp2b1_rho2in1)) deallocate(self%vpp2b1_rho2in1)
        if (allocated(self%vpp2b2_rho2in1)) deallocate(self%vpp2b2_rho2in1)
        if (allocated(self%vpp2u_t2in1)) deallocate(self%vpp2u_t2in1)
        if (allocated(self%vps_Qpin1)) deallocate(self%vps_Qpin1)
        if (allocated(self%wps_t2Qpin1)) deallocate(self%wps_t2Qpin1)
        if (allocated(self%wpp1_Qp2in1)) deallocate(self%wpp1_Qp2in1)
        if (allocated(self%wpp2_Qp2in1)) deallocate(self%wpp2_Qp2in1)
        if (allocated(self%vpz_tQpin1)) deallocate(self%vpz_tQpin1)
        if (allocated(self%vpz_t_vpz_tQpin1)) deallocate(self%vpz_t_vpz_tQpin1)
        
        ! auxiliary arrays for f_column2_op
        if (allocated(self%tin2)) deallocate(self%tin2)
        if (allocated(self%vsp_in2)) deallocate(self%vsp_in2)
        if (allocated(self%vss0_in2)) deallocate(self%vss0_in2)
        if (allocated(self%vss2b_rho2in2)) deallocate(self%vss2b_rho2in2)
        if (allocated(self%vss2u_t2in2)) deallocate(self%vss2u_t2in2)
        if (allocated(self%vsp_Qpin2)) deallocate(self%vsp_Qpin2)
        if (allocated(self%vsp_Qmin2)) deallocate(self%vsp_Qmin2)
        if (allocated(self%vsz_tin2)) deallocate(self%vsz_tin2)
        if (allocated(self%vpz_t_vsz_tin2)) deallocate(self%vpz_t_vsz_tin2)
        
        ! auxiliary arrays for f_column3_op
        if (allocated(self%Qmin3)) deallocate(self%Qmin3)
        if (allocated(self%Qm2in3)) deallocate(self%Qm2in3)
        if (allocated(self%rho2in3)) deallocate(self%rho2in3)
        if (allocated(self%t2in3)) deallocate(self%t2in3)
        if (allocated(self%wpp1_Qm2in3)) deallocate(self%wpp1_Qm2in3)
        if (allocated(self%wpp2_Qm2in3)) deallocate(self%wpp2_Qm2in3)
        if (allocated(self%vps_Qmin3)) deallocate(self%vps_Qmin3)
        if (allocated(self%wps_t2Qmin3)) deallocate(self%wps_t2Qmin3)
        if (allocated(self%vpp0_in3)) deallocate(self%vpp0_in3)
        if (allocated(self%vpp2b1_rho2in3)) deallocate(self%vpp2b1_rho2in3)
        if (allocated(self%vpp2b2_rho2in3)) deallocate(self%vpp2b2_rho2in3)
        if (allocated(self%vpp2u_t2in3)) deallocate(self%vpp2u_t2in3)
        if (allocated(self%vpz_tQmin3)) deallocate(self%vpz_tQmin3)
        if (allocated(self%vpz_t_vpz_tQmin3)) deallocate(self%vpz_t_vpz_tQmin3)

    end subroutine dealloc_aux_arrays_for_f

    ! full F(E) operator acting on full wave function
    ! return |psi> = F(E)|psi_in>
    ! if herm_conjg = False, then return F(E)|psi_in>
    ! if herm_conjg = True, then return F^T*|psi_in> (act by hermitian 
    !  conjugate of F)
    ! herm_conjg - optional, default is False
    subroutine apply_op_f(self, psi_in, psi, herm_conjg)
        class(TRestrictedOperatorF), intent(inout) :: self    
        complex(rp), intent(in) :: psi_in(self%nsmin:,self%ntmin:,self%nbmin:,-2:,:)
        complex(rp), intent(out) :: psi(self%nsmin:,self%ntmin:,self%nbmin:,-2:,:)
        logical, optional, intent(in) :: herm_conjg
        complex(rp), allocatable :: psi1(:,:,:,:)
        complex(rp), allocatable :: psi2(:,:,:,:)
        complex(rp), allocatable :: psi3(:,:,:,:)
        integer :: ns, nt, nb, lb, nsmin, ntmin, nsmax, ntmax, nbmin, nbmax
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
        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin
        nsmax = nsmin + ns - 1
        ntmax = ntmin + nt - 1
        nbmax = nbmin + nb - 1

        if (ns /= self%ns) then
            stop 'TRestrictedOperatorF%apply_op: Bad ns size! STOP'
        end if
        if (nt /= self%nt) then
            stop 'TRestrictedOperatorF%apply_op: Bad nt size! STOP'
        end if
        if (nb /= self%nb) then
            stop 'TRestrictedOperatorF%apply_op: Bad nb size! STOP'
        end if

        psi = (0.0_rp, 0.0_rp)
        allocate(psi1(nsmin:nsmax, ntmin:ntmax, nbmin:nbmax, -lb:lb))
        allocate(psi2, mold=psi1)
        allocate(psi3, mold=psi1)

        call f_column1_op(self, psi_in(:,:,:,:,1), psi1, psi2, psi3, hconjg)
        !psi(:,:,:,:,1) = psi1
        call restricted_add_vib1_to_vib2(nbmin, psi1, psi(:,:,:,:,1), self%basis_mask)
        !psi(:,:,:,:,2) = psi2
        call restricted_add_vib1_to_vib2(nbmin, psi2, psi(:,:,:,:,2), self%basis_mask)
        !psi(:,:,:,:,3) = psi3
        call restricted_add_vib1_to_vib2(nbmin, psi3, psi(:,:,:,:,3), self%basis_mask)

        call f_column2_op(self, psi_in(:,:,:,:,2), psi1, psi2, psi3, hconjg)
        !psi(:,:,:,:,1) = psi(:,:,:,:,1) + psi1
        call restricted_add_vib1_to_vib2(nbmin, psi1, psi(:,:,:,:,1), self%basis_mask)
        !psi(:,:,:,:,2) = psi(:,:,:,:,2) + psi2
        call restricted_add_vib1_to_vib2(nbmin, psi2, psi(:,:,:,:,2), self%basis_mask)
        !psi(:,:,:,:,3) = psi(:,:,:,:,3) + psi3
        call restricted_add_vib1_to_vib2(nbmin, psi3, psi(:,:,:,:,3), self%basis_mask)

        call f_column3_op(self, psi_in(:,:,:,:,3), psi1, psi2, psi3, hconjg)
        !psi(:,:,:,:,1) = psi(:,:,:,:,1) + psi1
        call restricted_add_vib1_to_vib2(nbmin, psi1, psi(:,:,:,:,1), self%basis_mask)
        !psi(:,:,:,:,2) = psi(:,:,:,:,2) + psi2
        call restricted_add_vib1_to_vib2(nbmin, psi2, psi(:,:,:,:,2), self%basis_mask)
        !psi(:,:,:,:,3) = psi(:,:,:,:,3) + psi3
        call restricted_add_vib1_to_vib2(nbmin, psi3, psi(:,:,:,:,3), self%basis_mask)

        deallocate(psi1, psi2, psi3)

    end subroutine apply_op_f
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! First column elements of F(E)
    ! -------------------------------------------------------------------------
    ! elements of F(E) in the first column, i.e.
    ! return
    !  |psi1> = F++|psi_in>
    !  |psi2> = FS+|psi_in>
    !  |psi3> = F-+|psi_in>
    subroutine f_column1_op(self, psi_in, psi1, psi2, psi3, herm_conjg) 
        class(TRestrictedOperatorF), intent(inout) :: self
        complex(rp), intent(in) :: psi_in(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi1(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi2(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi3(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        logical, optional, intent(in) :: herm_conjg
        type(TVdeParams) :: params
        integer :: nsmin, ntmin, nbmin
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        params = self%vde_parameters
        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call restricted_rho2_on_psi(nbmin, psi_in, self%rho2in1, self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, self%t2in1, self%basis_mask)
        call restricted_Qp_on_psi(nbmin, psi_in, self%Qpin1, self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%Qpin1, self%Qp2in1, self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%Qpin1, self%tQpin1, self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%tQpin1, self%t2Qpin1, self%basis_mask)

        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, self%vpp0_in1, params%vpp0%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%rho2in1, self%vpp2b1_rho2in1, &
            & params%vpp2b%a1%coefs, self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%rho2in1, self%vpp2b2_rho2in1, &
            & params%vpp2b%a2%coefs, self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%t2in1, self%vpp2u_t2in1, params%vpp2u%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qpin1, self%vps_Qpin1, params%vps%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%t2Qpin1, self%wps_t2Qpin1, params%wps%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qp2in1, self%wpp1_Qp2in1, params%wpp%a1%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qp2in1, self%wpp2_Qp2in1, params%wpp%a2%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%tQpin1, self%vpz_tQpin1, params%vpz%a%coefs, &
            & self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpz_tQpin1, self%pp2, self%f_e_vpz_vpz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%vpz_t_vpz_tQpin1, params%vpz%a%coefs, &
            & self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F++ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F++ = F++_p+ + F++_s + F++_p- + F++_pz
        ! F++_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_vpp0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp0_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp0_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b1_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b2_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b2_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp0_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2b1_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2b2_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2u_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F++_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vps*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_vps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! (vps*Q- + wps*t^2*Q-) x wps*t^2*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_wps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! F++_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x wpp1*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_wpp1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_wpp1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (wpp1*Q-^2 + wpp2*Q-^2) x wpp2*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_wpp1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_wpp2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F++_pz |psi_in>
        ! vpz*t*Q- x vpz*t*Q+
        call restricted_Qm_on_psi(nbmin, self%vpz_t_vpz_tQpin1, self%pp, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS+ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS+ = FS+_p+ + FS+_s + FS+_p- + FS+_pz
        ! FS+_p+ |psi_in>
        ! vsp*Q+ x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q+ x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q+ x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b2_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q+ x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2u_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FS+_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vps*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x wps*t^2*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_wps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_wps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_wps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FS+_p- |psi_in>
        ! vsp*Q- x wpp1*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_vsp_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q- x wpp2*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_vsp_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FS+_pz |psi_in>
        ! vsz*t x vpz*t*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpz_tQpin1, self%pp, self%f_e_vpz_vsz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsz%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-+ element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-+ = F-+_p+ + F-+_s + F-+_p- + F-+_pz
        ! F-+_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in1, self%pp, self%f_e_vpp0_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in1, self%pp, self%f_e_vpp2b1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b2_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in1, self%pp, self%f_e_vpp2b2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (wpp1*Q+^2 + wpp2*Q+^2) x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2u_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in1, self%pp, self%f_e_vpp2u_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F-+_s |psi_in>
        ! (vps*Q+ + wps*t^2*Q+) x vps*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_vps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qpin1, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! (vps*Q+ + wps*t^2*Q+) x wps*t^2*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qpin1, self%pp, self%f_e_wps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! F-+_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp1*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_vpp0_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_vpp2b1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_vpp2b2_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qp2in1, self%pp, self%f_e_vpp2u_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp2*Q+^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_vpp0_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_vpp2b1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_vpp2b2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qp2in1, self%pp, self%f_e_vpp2u_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F-+_pz |psi_in>
        ! vpz*t*Q+ x vpz*t*Q+|psi_in>
        call restricted_Qp_on_psi(nbmin, self%vpz_t_vpz_tQpin1, self%pp, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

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
    subroutine f_column2_op(self, psi_in, psi1, psi2, psi3, herm_conjg) 
        class(TRestrictedOperatorF), intent(inout) :: self
        complex(rp), intent(in) :: psi_in(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi1(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi2(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi3(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        logical, optional, intent(in) :: herm_conjg
        type(TVdeParams) :: params
        integer :: nsmin, ntmin, nbmin
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        params = self%vde_parameters
        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call restricted_t_on_psi(nsmin, ntmin, nbmin, psi_in, self%tin2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, self%vsp_in2, params%vsp%a%coefs, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%vsp_in2, self%vsp_Qmin2, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%vsp_in2, self%vsp_Qpin2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, self%vss0_in2, params%vss0%a%coefs, &
            & self%basis_mask)
        
        call restricted_rho2_on_psi(nbmin, psi_in, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%vss2b_rho2in2, params%vss2b%a%coefs, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%tin2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%vss2u_t2in2, params%vss2u%a%coefs, &
            & self%basis_mask)

        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%tin2, self%vsz_tin2, params%vsz%a%coefs, &
            & self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsz_tin2, self%pp, self%f_e_vpz_vsz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%vpz_t_vsz_tin2, params%vpz%a%coefs, &
            & self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+S element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+S = F+S_p+ + F+S_s + F+S_p- + F+S_pz
        ! F+S_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vsp*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vpp0_vsp, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vpp2b1_vsp, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vpp2b2_vsp, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vpp2u_vsp, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F+S_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vss0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_vps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_wps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! (vps*Q- + wps*t^2*Q-) x vss2b*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_vps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_wps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! (vps*Q- + wps*t^2*Q-) x vss2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_vps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_wps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! F+S_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x vsp*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vsp_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vsp_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F+S_pz |psi_in>
        ! vpz*t*Q- x vsz*t|psi_in>
        call restricted_Qm_on_psi(nbmin, self%vpz_t_vsz_tin2, self%pp, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FSS element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FSS = FSS_p+ + FSS_s + FSS_p- + FSS_pz
        ! FSS_p+ |psi_in>
        ! Vsp*Q+ x vsp*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vsp_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FSS_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_vss0_vss0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_vss0_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_vss0_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss2b*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_vss0_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_vss2b_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_vss2b_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vss2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_vss0_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_vss2b_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_vss2u_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FSS_p- |psi_in>
        ! vsp*Q- x vsp*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vsp_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FSS_pz |psi_in>
        ! vsz*t x vsz*t|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsz_tin2, self%pp, self%f_e_vsz_vsz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsz%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-S element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-S = F-S_p+ + F-S_s + F-S_p- + F-S_pz
        ! F-S_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x vsp*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vsp_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qmin2, self%pp, self%f_e_vsp_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F-S_s |psi_in>
        ! (vps*Q+ + wps*t^2*Q+) x vss0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_vps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss0_in2, self%pp, self%f_e_wps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! (vps*Q+ + wps*t^2*Q+) x vss2b*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_vps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2b_rho2in2, self%pp, self%f_e_wps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! (vps*Q+ + wps*t^2*Q+) x vss2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_vps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vss2u_t2in2, self%pp, self%f_e_wps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! F-S_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vsp*Q+|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vpp0_vsp, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vpp2b1_vsp, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vpp2b2_vsp, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vsp_Qpin2, self%pp, self%f_e_vpp2u_vsp, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F-S_pz |psi_in>
        ! vpz*t*Q+ x vsz*t|psi_in>
        call restricted_Qp_on_psi(nbmin, self%vpz_t_vsz_tin2, self%pp, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)
  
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
    subroutine f_column3_op(self, psi_in, psi1, psi2, psi3, herm_conjg) 
        class(TRestrictedOperatorF), intent(inout) :: self
        complex(rp), intent(in) :: psi_in(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi1(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi2(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        complex(rp), intent(out) :: psi3(self%nsmin:,self%ntmin:,self%nbmin:,-2:)
        logical, optional, intent(in) :: herm_conjg
        type(TVdeParams) :: params
        integer :: nsmin, ntmin, nbmin
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        params = self%vde_parameters
        nsmin = self%nsmin
        ntmin = self%ntmin
        nbmin = self%nbmin

        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        ! precalculate right-hand side parts of Vpe_a * f(E-H0) * Vqe_a^*
        call restricted_Qm_on_psi(nbmin, psi_in, self%Qmin3, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%Qmin3, self%Qm2in3, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, psi_in, self%rho2in3, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, psi_in, self%t2in3, &
            & self%basis_mask)

        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qm2in3, self%wpp1_Qm2in3, params%wpp%a1%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qm2in3, self%wpp2_Qm2in3, params%wpp%a2%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%Qmin3, self%vps_Qmin3, params%vps%a%coefs, &
            & self%basis_mask)

        call restricted_Qm_on_psi(nbmin, self%t2in3, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%wps_t2Qmin3, params%wps%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi_in, self%vpp0_in3, params%vpp0%a%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%rho2in3, self%vpp2b1_rho2in3, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%rho2in3, self%vpp2b2_rho2in3, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%t2in3, self%vpp2u_t2in3, params%vpp2u%a%coefs, &
            & self%basis_mask)

        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%Qmin3, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%vpz_tQmin3, params%vpz%a%coefs, &
            & self%basis_mask)
        call f_energy_op(nsmin, ntmin, nbmin, self%vpz_tQmin3, self%pp, self%f_e_vpz_vpz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%vpz_t_vpz_tQmin3, params%vpz%a%coefs, &
            & self%basis_mask)

        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F+- = F+-_p+ + F+-_s + F+-_p- + F+-_pz
        ! F+-_p+ |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp1*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_vpp0_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_vpp2b1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_vpp2b2_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_vpp2u_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x wpp2*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_vpp0_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_vpp2b1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_vpp2b2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_vpp2u_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F+-_s |psi_in>
        ! (vps*Q- + wps*t^2*Q-) x vps*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_vps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! (vps*Q- + wps*t^2*Q-) x wps*t^2*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_wps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi1, self%basis_mask)

        ! F+-_p- |psi_in>
        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b2_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! (wpp1*Q-^2 + wpp2*Q-^2) x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2u_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2u_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qm2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)

        ! F+-_pz |psi_in>
        ! vpz*t*Q- x vpz*t*Q-|psi_in>
        call restricted_Qm_on_psi(nbmin, self%vpz_t_vpz_tQmin3, self%pp, &
            & self%basis_mask)
        !psi1 = psi1 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi1, self%basis_mask)
       
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! FS- = FS-_p+ + FS-_s + FS-_p- + FS-_pz
        ! FS-_p+ |psi_in>
        ! vsp*Q+ x wpp1*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_vsp_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)
        
        ! vsp*Q+ x wpp2*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_vsp_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)
       
        ! FS-_s |psi_in>
        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x vps*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! (vss0 + vss2b*rho^2 + vss2u*t^2) x wps*t^2*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_wps_vss0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vss0%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_wps_vss2b, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2b%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_wps_vss2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vss2u%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FS-_p- |psi_in>
        ! vsp*Q- x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q- x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q- x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b2_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! vsp*Q- x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2u_vsp, hconjg, &
            & self%basis_mask)
        call restricted_Qm_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsp%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)

        ! FS-_pz |psi_in>
        ! vsz*t x vpz*t*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpz_tQmin3, self%pp, self%f_e_vpz_vsz, hconjg, &
            & self%basis_mask)
        call restricted_t_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vsz%a%coefs, &
            & self%basis_mask)
        !psi2 = psi2 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi2, self%basis_mask)


        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-- element of F(E)
        ! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! F-- = F--_p+ + F--_s + F--_p- + F--_pz
        ! F--_p+ |psi_in>
        ! (wpp1*Q+^2 + wpp2*Q+^2) x wpp1*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_wpp1_wpp1, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)
    
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp1_Qm2in3, self%pp, self%f_e_wpp1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (wpp1*Q+^2 + wpp2*Q+^2) x wpp2*Q-^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_wpp1_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)
    
        call f_energy_op(nsmin, ntmin, nbmin, self%wpp2_Qm2in3, self%pp, self%f_e_wpp2_wpp2, hconjg, &
            & self%basis_mask)
        call restricted_Qp2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%wpp%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F--_s |psi_in>
        ! (vps*Q+  + wps*t^2*Q+) x vps*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_vps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vps_Qmin3, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! (vps*Q+  + wps*t^2*Q+) x wps*t^2*Q-|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_vps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%wps_t2Qmin3, self%pp, self%f_e_wps_wps, hconjg, &
            & self%basis_mask)
        call restricted_Qp_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%wps%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        ! F--_p- |psi_in>
        ! (vpp0 + vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp0|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_vpp0, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp0_in3, self%pp, self%f_e_vpp0_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b1*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp0_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_vpp2b1, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b1_rho2in3, self%pp, self%f_e_vpp2b1_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2b2*rho^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp0_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b1_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b2_vpp2b2, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2b2_rho2in3, self%pp, self%f_e_vpp2b2_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! (vpp0+vpp2b1*rho^2 + vpp2b2*rho^2 + vpp2u*t^2) x vpp2u*t^2|psi_in>
        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp0_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, params%vpp0%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp2
        call restricted_add_vib1_to_vib2(nbmin, self%pp2, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2b1_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a1%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2b2_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_rho2_on_psi(nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2b%a2%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        call f_energy_op(nsmin, ntmin, nbmin, self%vpp2u_t2in3, self%pp, self%f_e_vpp2u_vpp2u, hconjg, &
            & self%basis_mask)
        call restricted_t2_on_psi(nsmin, ntmin, nbmin, self%pp, self%pp2, &
            & self%basis_mask)
        call restricted_spoly_on_psi(nsmin, ntmin, nbmin, self%pp2, self%pp, params%vpp2u%a%coefs, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

        ! F--_pz |psi_in>
        ! vpz*t*Q+ x vpz*t*Q-|psi_in>
        call restricted_Qp_on_psi(nbmin, self%vpz_t_vpz_tQmin3, self%pp, &
            & self%basis_mask)
        !psi3 = psi3 + self%pp
        call restricted_add_vib1_to_vib2(nbmin, self%pp, psi3, self%basis_mask)

    end subroutine f_column3_op
    ! #########################################################################

end module restricted_f_operator

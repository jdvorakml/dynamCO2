module hamiltonian

    ! =========================================================================
    ! Hamiltonian H = H0 + Hd + F(E)
    ! =========================================================================
    ! how to run |psi> = (E-H)|psi_in>
    !  1) initialize hamiltonian object
    !      type(THamiltonian) :: ham
    !      call ham%init(ns, nt. nb, model)
    !       ns, nt, nb - numbers of basis states, see below
    !       model - optional string to select which Hd and Vde parameters
    !        should be used to calculate (E-H)|psi_in>,
    !        default = full model, other options - model with frozen asymmetric
    !        stretch (model = 'freeze_asym'), model with frozen bending
    !        (model = 'freeze_bending')
    !  2) get initial state |psi_in>, e.g.
    !       call ham%get_initial_state(ele_in, symmetry, psi)
    !        ele_in = energy of the incoming electron
    !        symmetry = symmetry of incoming electron
    !           options: p+, s, p-, pz, p, all
    !            p means sum of p+ and p- contributions
    !            all means sum of p+, s, p-, and pz contributions
    !        psi = returned initial state   
    !  3) apply operator (E-H) on vector for E = tot_energy
    !      call ham%apply_op(psi_in, psi, tot_energy, herm_conjg)
    !       if herm_conjg = False, then |psi> = (E-H)|psi_in>
    !       if herm_conjg = True, then |psi> = (E-H)^T*|psi_in>, where
    !        (E-H)^T* is hermitian conjugate of (E-H) operator
    !       herm_conjg is optional parameter, default is False
    !     - energy terms of F(E) are calculated only once when new tot_energy 
    !       is encountered
    ! #########################################################################

    use envir
    use lho_operators, only: precalc_sqrt_for_lho_ops
    use model_params
    use emh0_operator
    use hd_operator
    use f_operator
    use vde, only: vde_in_all_states, vde_in_one_e_sym
    implicit none

    private
    public :: THamiltonian

    ! -------------------------------------------------------------------------
    ! F(E) operator class
    ! -------------------------------------------------------------------------
    type :: THamiltonian
        ! basis 
        ! nd_size - number of discrete states
        ! ns_size - number of symmetric stretch vibrational states
        ! nt_size - number of asymmetric stretch vibrational states
        ! nb_size - number of bending vibrational states with angular
        !  momentum lb in interval -lb_max, -lb_max + 1, ..., lb_max
        integer, private :: ns
        integer, private :: nt
        integer, private :: nb
        integer, private :: lb_max = 2
        integer, private :: nd = 3
        ! model type
        character(:), allocatable, private :: model_type
        type(THdParams), private :: hd_parameters
        type(TVdeParams), private :: vde_parameters
        ! operator E-H0
        type(TOperatorEmH0), private :: emh0
        ! operator F(E)
        type(TOperatorF), private :: f_op
        real(rp), private :: current_total_energy = -1000.0_rp

        contains
            procedure, pass :: init => init_ham
            procedure, pass :: get_basis_size
            procedure, pass :: get_model_type
            procedure, pass :: get_initial_state
            procedure, pass :: apply_op

    end type THamiltonian
    ! #########################################################################

    contains

    ! initialize instance of THamiltonian
    ! ns = number of symmetric stretch basis states
    ! nt = number of asymmetric stretch basis states
    ! nb = number of bending basis states
    ! model - model name - load corresponding parameters,
    !   optional, default = 'full'
    !  options - 'freeze_asym', 'freeze_bending'
    subroutine init_ham(self, ns, nt, nb, model) 
        class(THamiltonian), intent(inout) :: self
        integer, intent(in) :: ns, nt, nb
        character(*), optional, intent(in) :: model

        self%ns = ns
        self%nt = nt
        self%nb = nb

        if (present(model)) then
            self%model_type = model
        else
            self%model_type = 'full'
        end if

        print '(A)', repeat('=', 79)
        print '(A)', 'Initializing E-H operator'
        print '(A)', repeat('=', 79)

        print '(A)', 'Setting basis size...'
        print '(A, I0)', 'ns_size = ', self%ns
        print '(A, I0)', 'nt_size = ', self%nt
        print '(A, I0)', 'nb_size = ', self%nb
        print '(A, I0)', 'nd_size = ', self%nd
        print '(A, I0)', 'lb_max = ', self%lb_max
        !print *

        if (self%model_type == 'full') then
            print '(A)', 'Initializing Hd and Vde parameters&
                & of full model...'
            call init_hd_params(self%hd_parameters)
            call init_vde_params(self%vde_parameters)

        else if (self%model_type == 'freeze_asym') then
            print '(A)', 'Initializing Hd and Vde parameters of model with &
                &frozen asymmetric stretch...'
            call init_hd_params_freeze_asym(self%hd_parameters)
            call init_vde_params_freeze_asym(self%vde_parameters)

        else if (self%model_type == 'freeze_bending') then
            print '(A)', 'Initializing Hd and Vde parameters of model with &
                &frozen bending...'
            call init_hd_params_freeze_bending(self%hd_parameters)
            call init_vde_params_freeze_bending(self%vde_parameters)

        else if (self%model_type == 'semifreeze_bending') then
            print '(A)', 'Initializing Hd and Vde parameters of model with &
                &semi-frozen bending...'
            call init_hd_params_semifreeze_bending(self%hd_parameters)
            call init_vde_params_semifreeze_bending(self%vde_parameters)

        else
            STOP 'Uknown model type! STOP'
        end if

        ! precalculate square roots for lho operators
        call precalc_sqrt_for_lho_ops(max(self%ns, self%nt, self%nb) + 10)

        print '(A)', 'Initializing E-H0 operator...'
        call self%emh0%init(self%ns, self%nt, self%nb)
        print '(A)', 'Initializing F(E) operator...'
        call self%f_op%init(self%ns, self%nt, self%nb, self%vde_parameters)

        print '(A)', repeat('#', 79)

    end subroutine init_ham


    subroutine get_basis_size(self, ns, nb, nt)
        class(THamiltonian), intent(in) :: self
        integer, intent(out) :: ns, nb, nt

        ns = self%ns
        nt = self%nt
        nb = self%nb

    end subroutine get_basis_size

    
    function get_model_type(self) result (model_type)
        class(THamiltonian), intent(in) :: self
        character(len=len(self%model_type)) :: model_type

        model_type = self%model_type

    end function get_model_type

    ! return initial states |psi_in> for (E-H)|psi> = |psi_in> 
    !  |psi_in> = Vde|vib_in>, where |vib_in> is ground vibrational state,
    !  model parameters used for calculating |psi_in> are the same as the
    !   params that were used in initializing Hamiltonian calculation
    !   (init_ham_calc(...))
    ! ele_in = initial electron energy
    ! symmetry = p+, s, p-, pz, p, all
    !   p - return sum of p+ and p- contirbutions
    !   all - return sum of p+, s, p-, and pz contrinutions
    ! psi - returned initial state |psi_in>
    subroutine get_initial_state(self, ele_in, symmetry, psi)
        class(THamiltonian), intent(in) :: self
        real(rp), intent(in) :: ele_in
        character(*), intent(in) :: symmetry
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: vib_in(:,:,:,:)

        allocate(vib_in(0:size(psi,1)-1,0:size(psi,2)-1,0:size(psi,3)-1,-2:2))

        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        if (symmetry == 'all') then
            call vde_in_all_states(ele_in, vib_in, psi, self%vde_parameters)
        else
            call vde_in_one_e_sym(ele_in, symmetry, vib_in, psi, &
                & self%vde_parameters)
        end if

        deallocate(vib_in)

    end subroutine get_initial_state

    ! return (E-H)|psi>
    ! if herm_conjg = False, then return (E-H)|psi>
    ! if herm_conjg = True, then return (E-H)^T*|psi> (apply hermitian conjugate
    !  of (E-H))
    ! herm_conjg - optional, default is False
    subroutine apply_op(self, psi_in, psi, tot_energy, herm_conjg)
        class(THamiltonian), intent(inout) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        logical, optional, intent(in) :: herm_conjg
        complex(rp), allocatable :: pp(:,:,:,:,:)
        real(rp) :: diff, eps
        logical :: hconjg
        integer :: ns, nt, nb

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        allocate(pp, mold=psi_in)

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        if (ns /= self%ns) then
            stop 'THamiltonian%apply_op: Bad ns size! STOP'
        end if
        if (nt /= self%nt) then
            stop 'THamiltonian%apply_op: Bad nt size! STOP'
        end if
        if (nb /= self%nb) then
            stop 'THamiltonian%apply_op: Bad nb size! STOP'
        end if

        ! for new total energy precalculate energy terms of E-H0 and F(E)
        eps = 1.0e-12_rp
        diff = abs(self%current_total_energy - tot_energy)
        if (diff > eps) then
            print '(A G0.8)', 'THamiltonian%apply_op: calculating energy terms &
                &for E = ', tot_energy

            call self%emh0%precalc_energies(tot_energy)
            call self%f_op%precalc_energy_terms(tot_energy)
            self%current_total_energy = tot_energy
        end if

        psi = (0.0_rp, 0.0_rp)
        ! E - H0
        call self%emh0%apply_op(psi_in, pp)
        psi = psi + pp
        ! Hd
        call hd_op(psi_in, pp, self%hd_parameters)
        psi = psi - pp
        ! F(E)
        call self%f_op%apply_op(psi_in, pp, hconjg)
        psi = psi - pp

        deallocate(pp)

    end subroutine apply_op

end module hamiltonian

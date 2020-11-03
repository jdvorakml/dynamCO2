module hamiltonian

    use envir
    use lho_operators, only: precalc_sqrt_for_lho_ops
    use model_params
    use h0_and_hd
    use fpotential_opt
    use vde, only: vde_in_all_states, vde_in_one_e_sym
    implicit none

    type :: THamiltonian
        integer, private :: ns_size
        integer, private :: nt_size
        integer, private :: nb_size
        integer, private :: lb_max = 2
        integer, private :: nd_size = 3
        character(:), allocatable, private :: model_type
        type(THdParams), private :: hd_parameters
        type(TVdeParams), private :: vde_parameters
        real(rp), private :: current_total_energy = -1000.0_rp

        contains
        procedure, pass :: get_basis_size
        procedure, pass :: get_initial_state
        procedure, pass :: full_op

        ! TODO destructor

    end type THamiltonian

    interface THamiltonian
        module procedure :: constructor_THamiltonian
    end interface THamiltonian

    contains


    function constructor_THamiltonian(ns, nt, nb, model) result(self)
        type(THamiltonian) :: self
        integer, intent(in) :: ns, nt, nb
        character(*), optional, intent(in) :: model

        self%ns_size = ns
        self%nt_size = nt
        self%nb_size = nb

        if (present(model)) then
            self%model_type = model
        else
            self%model_type = 'full'
        end if

        print '(A)', repeat('=', 79)
        print '(A)', 'Initializing Hamiltonian'
        print '(A)', repeat('=', 79)

        print '(A)', 'Setting basis size...'
        print '(A, I0)', 'ns_size = ', self%ns_size
        print '(A, I0)', 'nt_size = ', self%nt_size
        print '(A, I0)', 'nb_size = ', self%nb_size
        print '(A, I0)', 'lb_max = ', self%lb_max
        print '(A, I0)', 'nd_size = ', self%nd_size
        print *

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

        else
            STOP 'Uknown model type! STOP...'
        end if

        ! precalculate square roots for lho operators
        call precalc_sqrt_for_lho_ops(max(self%ns_size, self%nt_size, &
            & self%nb_size) + 10)

        print '(A)', repeat('#', 79)

    end function constructor_THamiltonian


    subroutine get_basis_size(self, ns, nb, nt)
        class(THamiltonian), intent(in) :: self
        integer, intent(out) :: ns, nb, nt

        ns = self%ns_size
        nt = self%nt_size
        nb = self%nb_size

    end subroutine get_basis_size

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
    subroutine full_op(self, psi_in, psi, tot_energy, herm_conjg)
        class(THamiltonian), intent(in) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy
        logical, optional, intent(in) :: herm_conjg
        complex(rp), allocatable :: pp(:,:,:,:,:)
        real(rp) :: diff, eps
        logical :: hconjg

        if (present(herm_conjg)) then
            hconjg = herm_conjg
        else
            hconjg = .false.
        end if

        allocate(pp, mold=psi_in)

        ! for new total energy precalculate energy terms of E-H0 and F(E)
        eps = 1.0e-12_rp
        diff = abs(self%current_total_energy - tot_energy)
        if (diff > eps) then
            print '(A G0.8)', 'THamiltonian%full_op: calculating energy terms &
                &for E = ', tot_energy

            call precalc_h0_energies(tot_energy, ns_size, nt_size, nb_size)
            call precalc_all_f_energy_terms(tot_energy, ns_size, nt_size, & 
                & nb_size, vde_parameters)
            self%current_total_energy = tot_energy
        end if

        psi = (0.0_rp, 0.0_rp)
        ! E - H0
        call emh0_op(psi_in, pp)
        psi = psi + pp
        ! Hd
        call hd_op(psi_in, pp, hd_parameters)
        psi = psi - pp
        ! F(E)
        call full_f_op_opt(psi_in, pp, vde_parameters, hconjg)
        psi = psi - pp

        deallocate(pp)

    end subroutine full_op



end module hamiltonian

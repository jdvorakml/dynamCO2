module hamiltonian2

    ! =========================================================================
    ! Hamiltonian H = H0 + Hd + F(E)
    ! =========================================================================
    ! how to run |psi> = (E-H)|psi_in>
    !  1) initialize hamiltonian calculation 
    !      call init_ham_calc(ns, nt, nb, model)
    !       ns, nt, nb - numbers of basis states, see below
    !       model - optional string to select which Hd and Vde parameters
    !        should be used to calculate (E-H)|psi_in>,
    !        default = full model, other options - model with frozen asymmetric
    !        stretch (model = 'freeze_asym'), model with frozen bending
    !        (model = 'freeze_bending')
    !  2) get initial state |psi_in>, e.g.
    !       call get_initial_state(ele_in, symmetry, psi)
    !        ele_in = energy of the incoming electron
    !        symmetry = symmetry of incoming electron
    !           options: p+, s, p-, pz, p, all
    !            p means sum of p+ and p- contributions
    !            all means sum of p+, s, p-, and pz contributions
    !        psi = returned initial state   
    !  3) apply operator (E-H) on vector for E = tot_energy
    !      call full_op(psi_in, psi, tot_energy, herm_conjg)
    !       if herm_conjg = False, then |psi> = (E-H)|psi_in>
    !       if herm_conjg = True, then |psi> = (E-H)^T*|psi_in>, where
    !        (E-H)^T* is hermitian conjugate of (E-H) operator
    !       herm_conjg is optional parameter, default is False
    !     - energy terms of F(E) are calculated only once when new tot_energy 
    !       is encountered, current calculated energy is stored is module
    !       variable current_total_energy
    !  4) after calculation - deallocate auxiliary arrays 
    !      call clean_ham_calc()
    ! #########################################################################

    use envir
    use lho_operators, only: precalc_sqrt_for_lho_ops
    use model_params
    use h0_and_hd
    use fpotential_opt
    use vde, only: vde_in_all_states, vde_in_one_e_sym
    implicit none

    ! -------------------------------------------------------------------------
    ! Module data
    ! -------------------------------------------------------------------------
    ! basis 
    ! nd_size - number of discrete states
    ! ns_size - number of symmetric stretch vibrational states
    ! nt_size - number of asymmetric stretch vibrational states
    ! nb_size - number of bending vibrational states with angular
    !  momentum lb in interval -lb_max, -lb_max + 1, ..., lb_max
    ! change by calling subroutine init_basis_size(ns, nt, nb)
    integer, save, protected :: nd_size = 3
    integer, save, protected :: ns_size = 10
    integer, save, protected :: nt_size = 4
    integer, save, protected :: nb_size = 5
    integer, save, protected :: lb_max = 2

    ! total energy being calculated - if changed, energy terms of (E-H0) 
    !  and F(E) are calculated
    real(rp), save, private :: current_total_energy = -1000.0_rp
    ! parameters of resonant energy
    type(THdParams), save, private :: hd_parameters
    ! parameters of continuum coupling
    type(TVdeParams), save, private :: vde_parameters
    ! #########################################################################

    contains

    ! set basis size
    subroutine init_basis_size(ns, nt, nb)
        integer, intent(in) :: ns, nt, nb

        ns_size = ns
        nt_size = nt
        nb_size = nb

        print '(A)', repeat('-', 79)
        print '(A)', 'Setting basis size'
        print '(A)', repeat('-', 80)
        print '(A, I0)', 'nd_size = ', nd_size
        print '(A, I0)', 'ns_size = ', ns_size
        print '(A, I0)', 'nt_size = ', nt_size
        print '(A, I0)', 'nb_size = ', nb_size
        print '(A, I0)', 'lb_max = ', lb_max
        print '(A)', repeat('#', 79)

    end subroutine init_basis_size


    ! initialize hamiltonian calculation
    subroutine init_ham_calc(ns, nt, nb, model)
        integer, intent(in) :: ns, nt, nb
        character(*), optional, intent(in) :: model
        character(:), allocatable :: model_type
        
        allocate(character(1) :: model_type)

        if (present(model)) then
            model_type = model
        else
            model_type = 'full'
        end if

        print '(A)', repeat('-', 79)
        print '(A)', 'Initializing calculation of Hamiltonian'
        print '(A)', repeat('-', 79)

        if (model_type == 'full') then
            print '(A)', 'init_ham_calc: initializing parameters&
                & of Hd and Vde of full model...'
            call init_hd_params(hd_parameters)
            call init_vde_params(vde_parameters)

        else if (model_type == 'freeze_asym') then
            print '(A)', 'init_ham_calc: initializing parameters&
                & of Hd and Vde of model with '
            print '(2A)', repeat(' ', len('init_ham_calc: ')), &
                & 'frozen asymmetric stretch...'
            call init_hd_params_freeze_asym(hd_parameters)
            call init_vde_params_freeze_asym(vde_parameters)

        else if (model_type == 'freeze_bending') then
            print '(A)', 'init_ham_calc: initializing parameters&
                & of Hd and Vde of model with '
            print '(2A)', repeat(' ', len('init_ham_calc: ')), &
                & 'frozen bending...'
            call init_hd_params_freeze_bending(hd_parameters)
            call init_vde_params_freeze_bending(vde_parameters)

        else
            STOP 'init_ham_calc: Uknown model type! STOP...'
        end if
        
        ! print parameters
        call print_hd_params(hd_parameters)
        call print_vde_params(vde_parameters)

        call init_basis_size(ns, nt, nb)
        ! precalculate square roots for lho operators
        call precalc_sqrt_for_lho_ops(max(ns, nt, nb) + 10)
        ! allocate auxiliary arrays for F(E)
        call alloc_aux_arrays_for_f(ns, nt, nb)

        print '(A)', repeat('#', 79)

        deallocate(model_type)

    end subroutine init_ham_calc

    ! deallocate auxiliary arrays used for calculation (E-H)|psi>
    subroutine clean_ham_calc()

        print '(A)', 'clean_ham_calc: deallocating auxiliary arrays...'
        current_total_energy = -1000.0_rp
        call dealloc_all_f_energy_terms()
        call dealloc_aux_arrays_for_f()

    end subroutine clean_ham_calc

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
    subroutine get_initial_state(ele_in, symmetry, psi)
        real(rp), intent(in) :: ele_in
        character(*), intent(in) :: symmetry
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: vib_in(:,:,:,:)

        allocate(vib_in(0:size(psi,1)-1,0:size(psi,2)-1,0:size(psi,3)-1,-2:2))

        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        if (symmetry == 'all') then
            call vde_in_all_states(ele_in, vib_in, psi, vde_parameters)
        else
            call vde_in_one_e_sym(ele_in, symmetry, vib_in, psi, vde_parameters)
        end if

        deallocate(vib_in)

    end subroutine get_initial_state

    ! -------------------------------------------------------------------------
    ! Full operator E - H(E) = E - H0 - Hd - F(E)
    ! -------------------------------------------------------------------------
    ! return (E-H)|psi>
    ! if herm_conjg = False, then return (E-H)|psi>
    ! if herm_conjg = True, then return (E-H)^T*|psi> (apply hermitian conjugate
    !  of (E-H))
    ! herm_conjg - optional, default is False
    subroutine full_op(psi_in, psi, tot_energy, herm_conjg)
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
        diff = abs(current_total_energy - tot_energy)
        if (diff > eps) then
            print '(A G0.8)', 'full_op: calculating energy terms &
                &for E = ', tot_energy

            call precalc_h0_energies(tot_energy, ns_size, nt_size, nb_size)
            call precalc_all_f_energy_terms(tot_energy, ns_size, nt_size, & 
                & nb_size, vde_parameters)
            current_total_energy = tot_energy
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
    ! #########################################################################

end module hamiltonian2

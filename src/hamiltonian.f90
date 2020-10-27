module hamiltonian

    ! =========================================================================
    ! Hamiltonian H = H0 + Hd + F(E)
    ! =========================================================================

    use envir
    use basis
    use lho_operators, only: precalc_sqrt_for_lho_ops
    use model
    use h0_and_hd
    use fpotential_opt
    implicit none

    ! total energy being calculated - if changed, energy terms of (E-H0) 
    !  and F(E) are calculated
    real(rp), save, private :: current_total_energy = -1000.0_rp
    ! parameters of resonant energy
    type(THdParams), save, private :: hd_parameters
    ! parameters of continuum coupling
    type(TVdeParams), save, private :: vde_parameters

    contains

    ! initialize hamiltonian calculation
    subroutine init_ham_calc()
        integer :: n

        print '(A)', repeat('-', 80)
        print '(A)', 'Initializing calculation of Hamiltonian'
        print '(A)', repeat('-', 80)

        print '(A)', 'init_ham_parameters: initiating parameters &
            &of resonant energy...'
        call init_hd_params(hd_parameters)

        print '(A)', 'init_ham_parameters: initiating parameters &
            &of continuum coupling...'
        call init_vde_params(vde_parameters)

        n = max(ns_size, nt_size, nb_size)
        call precalc_sqrt_for_lho_ops(n + 10)
        print '(A)', repeat('#', 80)

    end subroutine init_ham_calc

    ! -------------------------------------------------------------------------
    ! Full operator E - H(E) = E - H0 - Hd - F(E)
    ! -------------------------------------------------------------------------
    ! return (E-H)|psi>
    ! if herm_conjg = False, then return (E-H)|psi>
    ! if herm_conjg = True, then return (E-H)^T*|psi> (apply hermitian conjugate
    !  of (E-H))
    ! herm_conjg - optional, default is False
    subroutine full_op(psi_in, psi, tot_energy, herm_conjg)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:,:)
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

            call precalc_h0_energies(tot_energy)
            call precalc_all_f_energy_terms(tot_energy, vde_parameters)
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

end module hamiltonian

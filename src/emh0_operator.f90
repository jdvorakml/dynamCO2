module emh0_operator

    ! =========================================================================
    ! Neutral Hamiltonian H0 and operator E - H0
    ! =========================================================================
    ! define class for operator E-H0 - calculation of |psi> = (E-H0)|psi_in>
    ! matrix E-H0
    ! __E-H0___|__Pi+__|__Sigma__|__Pi-__
    ! ___Pi+___|  E-h0      0       0
    ! __Sigma__|   0       E-h0     0 
    ! ___Pi-___|   0        0      E-h0 
    !
    !  where h0|vib> = Ev|vib>
    !        h0|ns,nt,nb,lb> = E0(ns,nt,nb)|ns,nt,nb,lb>
    !
    ! how to run |psi> = (E-H0)|psi_in>
    !   initiate instance of TOperatorEmH0 using 
    !      type(TOperatorEmH0) :: emh0
    !      call emh0%init(ns, nt, nb) 
    !   for given total energy E = tot_energy precalculate energies
    !      call emh0%precalc_energies(tot_energy)
    !   apply operator to a vector psi_in to get vector psi
    !      call emh0%apply_op(psi_in, psi)
    ! #########################################################################

    use envir
    use basis
    use model_params, only: neutral_energy
    use lho_operators, only: lval
    use psi_operators

    implicit none

    private 
    public :: TOperatorEmH0

    ! -------------------------------------------------------------------------
    ! E - H0 operator class
    ! -------------------------------------------------------------------------
    type :: TOperatorEmH0
        ! basis size
        integer, private :: ns
        integer, private :: nt
        integer, private :: nb
        ! vibrational frequencies
        real(rp), private :: omg_sym
        real(rp), private :: omg_bend
        real(rp), private :: omg_asym
        type(TBasisMask), private :: basis_mask
        ! store precalculated energies E - E0(ns,nt,nb)
        real(rp), allocatable, private :: aux_energies(:,:,:)

        contains
            procedure, pass :: init => init_emh0
            procedure, pass :: precalc_energies
            procedure, pass :: apply_op => apply_op_emh0
            final :: destructor_TOperatorEmH0

    end type TOperatorEmH0
    ! #########################################################################

    contains

    ! initialize instance of TOperatorH0
    ! ns = number of symmetric stretch basis states
    ! nt = number of asymmetric stretch basis states
    ! nb = number of bending basis states
    ! omegas = [omg_sym, omg_bend, omg_asym] - vib freqs
    subroutine init_emh0(self, ns, nt, nb, omegas, basis_mask)
        class(TOperatorEmH0), intent(inout) :: self
        integer, intent(in) :: ns, nt, nb
        real(rp), intent(in) :: omegas(3)
        type(TBasisMask), optional, intent(in) :: basis_mask

        self%ns = ns
        self%nt = nt
        self%nb = nb
        self%omg_sym = omegas(1)
        self%omg_bend = omegas(2)
        self%omg_asym = omegas(3)

        if (present(basis_mask)) then
            self%basis_mask = basis_mask
        else
            self%basis_mask%use_mask = .false.
        end if

    end subroutine init_emh0


    subroutine destructor_TOperatorEmH0(self)
        type(TOperatorEmH0), intent(inout) :: self

        print '(A)', 'TOperatorEmH0: deallocating auxiliary energies...'
        if (allocated(self%aux_energies)) deallocate(self%aux_energies)

    end subroutine destructor_TOperatorEmH0

    ! precalculate array of energies E - E0(ns,nt,nb) for given total energy E
    subroutine precalc_energies(self, tot_energy)
        class(TOperatorEmH0), intent(inout) :: self
        real(rp), intent(in) :: tot_energy
        real(rp) :: en
        integer :: is, it, ib

        if (allocated(self%aux_energies)) deallocate(self%aux_energies)
        allocate(self%aux_energies(0:self%ns-1, 0:self%nt-1, 0:self%nb-1))

        do ib = 0, self%nb - 1
            do it = 0, self%nt - 1
                do is = 0, self%ns - 1
                    en = neutral_energy(is, it, ib, self%omg_sym, &
                        & self%omg_bend, self%omg_asym) 
                    self%aux_energies(is,it,ib) = tot_energy - en
                end do
            end do
        end do

    end subroutine precalc_energies

    ! apply operator (E - H0) to a vector, i.e return |psi> = (E-H0)|psi_in>
    subroutine apply_op_emh0(self, psi_in, psi)
        class(TOperatorEmH0), intent(in) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        if (ns /= self%ns) then
            stop 'TOperatorEmH0%apply_op: Bad ns size! STOP'
        end if
        if (nt /= self%nt) then
            stop 'TOperatorEmH0%apply_op: Bad nt size! STOP'
        end if
        if (nb /= self%nb) then
            stop 'TOperatorEmH0%apply_op: Bad nb size! STOP'
        end if

        psi = (0.0_rp, 0.0_rp)
        
        if (self%basis_mask%use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, self%basis_mask%nt_for_ib(ib) - 1
                            do is = 0, self%basis_mask%ns_for_it_ib(it,ib) - 1
                                psi(is,it,ib,lb,d) = self%aux_energies(is,it,ib) &
                                    & * psi_in(is,it,ib,lb,d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi(is,it,ib,lb,d) = self%aux_energies(is,it,ib) &
                                    & * psi_in(is,it,ib,lb,d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine apply_op_emh0

end module emh0_operator

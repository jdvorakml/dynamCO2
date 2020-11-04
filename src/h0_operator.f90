module h0_operator

    use envir
    use model_params, only: neutral_energy
    use lho_operators, only: lval
    use psi_operators

    implicit none

    private 
    public :: TOperatorH0

    type :: TOperatorH0
        integer, private :: ns
        integer, private :: nt
        integer, private :: nb
        ! store precalculated energies E - E(ns,nt,nb) for (E-H0) operator
        real(rp), allocatable, private :: aux_energies(:,:,:)

        contains
        procedure, pass :: precalc_energies
        procedure, pass :: apply_op => apply_op_emh0
        final :: destructor_TOperatorH0

    end type TOperatorH0


    interface TOperatorH0
        module procedure constructor_TOperatorH0
    end interface


    contains


    function constructor_TOperatorH0(ns, nt, nb) result(self)
        type(TOperatorH0) :: self
        integer, intent(in) :: ns, nt, nb

        self%ns = ns
        self%nt = nt
        self%nb = nb

    end function constructor_TOperatorH0


    subroutine destructor_TOperatorH0(self)
        type(TOperatorH0) :: self

        if (allocated(self%aux_energies)) deallocate(self%aux_energies)

    end subroutine destructor_TOperatorH0

    ! -------------------------------------------------------------------------
    ! Neutral Hamiltonian H0
    ! -------------------------------------------------------------------------
    ! precalculate array of energies E - E0(ns,nt,nb) for given total energy E
    subroutine precalc_energies(self, tot_energy)
        class(TOperatorH0), intent(inout) :: self
        real(rp), intent(in) :: tot_energy
        integer :: is, it, ib

        if (allocated(self%aux_energies)) deallocate(self%aux_energies)
        allocate(self%aux_energies(0:self%ns-1, 0:self%nt-1, 0:self%nb-1))

        do ib = 0, self%nb - 1
            do it = 0, self%nt - 1
                do is = 0, self%ns - 1
                    self%aux_energies(is,it,ib) = tot_energy &
                        & - neutral_energy(is, it, ib)
                end do
            end do
        end do

    end subroutine precalc_energies

    ! (E - H0) operator
    subroutine apply_op_emh0(self, psi_in, psi)
        class(TOperatorH0), intent(in) :: self
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi = (0.0_rp, 0.0_rp)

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

    end subroutine apply_op_emh0
    ! #########################################################################

end module h0_operator

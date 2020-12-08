module emh0_operator_x_repr

    ! =========================================================================
    ! Neutral Hamiltonian H0 and operator E - H0 in x representation
    ! =========================================================================

    use envir
    use basis
    use model_params
    use lho_operators, only: lval
    
    implicit none
    real(rp), private :: omg_sym, omg_bend, omg_asym

    contains

    subroutine init_emh0_x_repr(omg_s, omg_b, omg_t)
        real(rp), intent(in) :: omg_s, omg_b, omg_t

        omg_sym = omg_s
        omg_bend = omg_b
        omg_asym = omg_t

    end subroutine init_emh0_x_repr

    ! return <x|E-H0|psi>
    subroutine emh0_op_x_repr(psi, tot_energy, s, t, rho, phi, f)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        complex(rp), intent(out) :: f(3)
        complex(rp) :: c
        real(rp) :: ele, en
        integer :: ns, nt, nb, d, ib, j, lb, it, is

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        
        f = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            c = psi(is, it, ib, lb, d)
                            en = neutral_energy(is, it, ib, omg_sym, &
                                & omg_bend, omg_asym)
                            ele = tot_energy - en
                            f(d) = f(d) + ele * c * vib_basis_fn_x_repr(is, &
                                & it, ib, lb, s, t, rho, phi)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine emh0_op_x_repr

end module emh0_operator_x_repr

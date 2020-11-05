module wf_tools

    use envir
    use lho_operators, only: lval
    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Norm and dot product
    ! -------------------------------------------------------------------------
    ! Euclidean norm of full wave function vector psi 
    ! |\sum_i conjg(psi_i) * psi_i||, where i is multiindex i = (ns,nt,nb,lb,d)
    real(rp) function psi_norm(psi)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        complex(rp) :: suma, hlp
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        suma = 0.0_rp
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            hlp = psi(is,it,ib,lb,d)
                            suma = suma + conjg(hlp) * hlp
                        end do
                    end do
                end do
            end do
        end do
    
        psi_norm = sqrt(real(suma))

    end function psi_norm

    ! dot product of two psi vectors 
    ! <psi1|psi2> = \sum_i psi1_i^* * psi2_i = psi1^T* psi2, where ^* is 
    !  complex conjugate and ^T* is Hermitian conjugate
    complex(rp) function psi_dot_product(psi1, psi2)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-2:,:)
        complex(rp) :: suma
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi1, 1)
        nt = size(psi1, 2)
        nb = size(psi1, 3)

        suma = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            suma = suma + conjg(psi1(is,it,ib,lb,d)) & 
                                & * psi2(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do
    
        psi_dot_product = suma

    end function psi_dot_product

    ! symmetric dot product of two psi vectors 
    ! [psi1, psi2] = \sum_i psi1_i * psi2_i - no complex conjugate
    complex(rp) function psi_sym_product(psi1, psi2)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-2:,:)
        complex(rp) :: suma
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi1, 1)
        nt = size(psi1, 2)
        nb = size(psi1, 3)

        suma = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            suma = suma + psi1(is,it,ib,lb,d) & 
                                & * psi2(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do
    
        psi_sym_product = suma

    end function psi_sym_product
    ! #########################################################################


    subroutine save_wf_to_file(psi, tot_energy, filename)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        real(rp) :: tot_energy
        character(*), intent(in) :: filename
        complex(rp) :: hlp
        integer :: ns, nt, nb, lb_max, nd, id, is, it, ib, lb, d, j

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        lb_max = ubound(psi, 4)
        nd = size(psi, 5)

        open(newunit=id, file=filename)
        write(id, '(5(I0, X))') ns, nt, nb, lb_max, nd
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            hlp = psi(is, it, ib, lb, d)
                            write(id, '(E22.14, E22.14)') real(hlp), aimag(hlp)
                        end do
                    end do
                end do
            end do
        end do
 
        close(id)

    end subroutine save_wf_to_file

end module wf_tools

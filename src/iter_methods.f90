module iter_methods

    use envir
    use basis
    use hamiltonian
    implicit none

    contains

    real(rp) function psi_norm(psi)
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp) :: suma, hlp
        integer :: is, it, ib, lb, j, d

        suma = 0.0_rp
        do d = 1, 3
            do ib = 0, nb_size - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt_size - 1
                        do is = 0, ns_size - 1
                            hlp = psi(is,it,ib,lb,d)
                            suma = suma + conjg(hlp) * hlp
                        end do
                    end do
                end do
            end do
        end do
    
        psi_norm = sqrt(real(suma))

    end function psi_norm


    complex(rp) function psi_sym_product(psi1, psi2)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-lb_max:,:)
        complex(rp) :: suma
        integer :: is, it, ib, lb, j, d

        suma = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb_size - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt_size - 1
                        do is = 0, ns_size - 1
                            suma = suma + psi1(is,it,ib,lb,d) & 
                                & * psi2(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do
    
        psi_sym_product = suma

    end function psi_sym_product


    subroutine cocg_solve(psi_b, psi, tot_energy, tol, niter_max, info)
        complex(rp), intent(in) :: psi_b(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(inout) :: psi(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: tot_energy
        real(rp), optional, intent(in) :: tol
        integer, optional, intent(in) :: niter_max
        logical, optional, intent(in) :: info
        real(rp) :: tolerance, b_norm, r_norm, error
        integer :: nmax_iter, niter
        logical :: print_info
        complex(rp), allocatable :: r(:,:,:,:,:), p(:,:,:,:,:), q(:,:,:,:,:)
        complex(rp) :: alpha, beta, kappa, lambda

        allocate(r, mold=psi)
        allocate(p, mold=psi)
        allocate(q, mold=psi)

        if (present(tol)) then
            tolerance = tol
        else
            tolerance = 1.0e-6_rp
        end if

        if (present(niter_max)) then
            nmax_iter = niter_max
        else
            nmax_iter = 1000 * 10
        end if

        if (present(info)) then
            print_info = info
        else
            print_info = .false.
        end if

        niter = 0
        b_norm = psi_norm(psi_b)

        ! A|x0>
        call full_op(psi, r, tot_energy)
        r = psi_b - r
        p = r
        kappa = psi_sym_product(r, r)
        r_norm = psi_norm(r)
        error = r_norm / b_norm

        do while (error > tolerance)
           if (niter > nmax_iter) then
                print '(A)', 'cocg_solve: Maximum number of &
                    &iterations exceeded!'
                exit
            end if

            if (print_info) then
                print '(A,I0,A,G0.8)', 'cocg_solve: niter = ', niter, &
                    & ', error estimate = ', error
            end if

            call full_op(p, q, tot_energy)
            lambda = psi_sym_product(q, p)
            alpha = kappa / lambda
            !print *, 'lambda = ', lambda
            !print *, 'alpha = ', alpha
            psi = psi + alpha * p
            r = r - alpha * q
            beta = kappa
            kappa = psi_sym_product(r, r)
            beta = kappa / beta
            !print *, 'kappa = ', kappa
            !print *, 'beta = ', beta
            p = r + beta * p

            r_norm = psi_norm(r)
            error = r_norm / b_norm
            niter = niter + 1

        end do

        deallocate(r, p, q)

    end subroutine cocg_solve


end module iter_methods

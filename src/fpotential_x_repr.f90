module fpotential_x_repr

    use envir
    use general
    use basis
    use lho
    use h0_and_hd
    use fpotential
    implicit none

    contains

    complex(rp) function f_pp_0_x_repr(psi_in, tot_energy, s, t, rho, phi, &
            & params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy, s, t, rho, phi
        type(TVdeParams), intent(in) :: params
        complex(rp) :: f, g, chi, suma
        real(rp), allocatable :: fce(:)
        real(rp) :: ele, alp1, alp2, b1, b2, smin, smax, z, h, s0, &
            & integral
        integer :: is, it, ib, lb, j, js, nsmax, i

        s0 = 1.0_rp
        smax = 7.0_rp
        smin = -smax
        nsmax = 1000
        allocate(fce(nsmax))

        alp1 = params%vpp0%alp
        alp2 = alp1
        b1 = params%vpp0%b
        b2 = b1

        g = (0.0_rp, 0.0_rp)
        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        chi = vib_basis_fn_x_repr(is, it, ib, lb, s, t, &
                            & rho, phi)
                        ele = tot_energy - neutral_energy(is, it, ib)
                        f = f_epart(ele, alp1, alp2, b1, b2)

                        suma = (0.0_rp, 0.0_rp)
                        do js = 0, ns_size - 1
                            
                            do i = 1, nsmax
                               z = smin + (i - 1) * (smax - smin) / (nsmax - 1)
                               fce(i) = lho_basis_fn(is, z, s0) &
                                   & * params%vpp0%a%eval(z) &
                                   & * lho_basis_fn(js, z, s0)
                            end do
                            h = (smax - smin) / (nsmax - 1)
                            integral = integrate_trap(fce, h)
                            suma = suma + psi_in(js,it,ib,lb) * integral
                        end do

                        g = g + chi * f * suma
                    end do
                end do
            end do
        end do

        f_pp_0_x_repr = params%vpp0%a%eval(s) * g

        deallocate(fce)

    end function f_pp_0_x_repr


end module fpotential_x_repr

module basis

    ! =========================================================================
    ! Basis
    ! =========================================================================

    use envir
    use general
    use lho
    implicit none

 !   ! -------------------------------------------------------------------------
<<<<<<< HEAD
 !   ! Basis size - move to hamiltonian module
=======
 !   ! Basis size
>>>>>>> 62db2d8dc1f10d5b43440be80cf7510d53f641fd
 !   ! -------------------------------------------------------------------------
 !   ! nd_size - number of discrete states
 !   ! ns_size - number of symmetric stretch vibrational states
 !   ! nt_size - number of asymmetric stretch vibrational states
 !   ! nb_size - number of bending vibrational states with angular momentum
 !   !  l in interval -lb_max, -lb_max + 2, ..., lb_max
 !   integer, save, protected :: nd_size = 3
 !   integer, save, protected :: ns_size = 10
 !   integer, save, protected :: nt_size = 4
 !   integer, save, protected :: nb_size = 5
 !   integer, save, protected :: lb_max = 2
 !   ! #########################################################################

    contains

 !   ! set basis size
 !   subroutine init_basis_size(ns, nt, nb)
 !       integer, intent(in) :: ns, nt, nb

 !       ns_size = ns
 !       nt_size = nt
 !       nb_size = nb

 !       print '(A)', repeat('-', 80)
 !       print '(A)', 'Setting basis size'
 !       print '(A)', repeat('-', 80)
 !       print '(A, I0)', 'nd_size = ', nd_size
 !       print '(A, I0)', 'ns_size = ', ns_size
 !       print '(A, I0)', 'nt_size = ', nt_size
 !       print '(A, I0)', 'nb_size = ', nb_size
 !       print '(A, I0)', 'lb_max = ', lb_max
 !       print '(A)', repeat('#', 80)

 !   end subroutine init_basis_size


    ! vibrational basis wave function in x represantation
    ! |v> = |ns>|nt>|nb,lb>
    ! in x repr. <x|v> = <xs|ns><xt|nt><r,phi|nb,lb> = 
    !  = psi_ns(x) * psi_nt(xt) * psi_nblb(r, phi), where psi_n are states 
    !  of LHO and psi_nl states of 2D LHO
    complex(rp) function vib_basis_fn_x_repr(ns, nt, nb, lb, xs, xt, r, phi, &
            & s0, t0, r0)
        integer, intent(in) :: ns, nt, nb, lb
        real(rp), intent(in) :: xs, xt, r, phi
        real(rp), optional, intent(in) :: s0, t0, r0
        real(rp) :: s00, t00, r00
        complex(rp) :: f

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        f = (1.0_rp, 0.0_rp)
        f = f * lho_basis_fn(ns, xs, s00)
        f = f * lho_basis_fn(nt, xt, t00)
        f = f * lho2d_basis_fn(nb, lb, r, phi, r00)

        vib_basis_fn_x_repr = f

    end function vib_basis_fn_x_repr


    ! return wave function given by expansion coefficients into
    !  vibrational basis functions
    ! Psi(xs,xt,r,phi) = \sum_ns\sum_nt\sum_nb\sum_lb coef(ns,nt,nb,lb) * 
    !  * psi_ns(xs) * psi_nt(xt) * psi_nblb(r,phi)
    complex(rp) function vib_fn_expansion_x_repr(coefs, xs, xt, r, phi, &
            & s0, t0, r0)
        complex(rp), intent(in) :: coefs(0:,0:,0:,-2:)
        real(rp), intent(in) :: xs, xt, r, phi
        real(rp), optional, intent(in) :: s0, t0, r0
        complex(rp) :: f, c
        real(rp) :: s00, t00, r00
        integer :: ns, nb, nt, is, it, ib, lb, j

        ns = size(coefs, 1)
        nt = size(coefs, 2)
        nb = size(coefs, 3)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if
       
        f = (0.0_rp, 0.0_rp)
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        !print *, is, it, ib, lb!, coefs(is, it, ib, lb)
                        c = coefs(is, it, ib, lb)
                        f = f + c * vib_basis_fn_x_repr(is, it, ib, lb, xs, &
                            & xt, r, phi, s00, t00, r00)
                    end do
                end do
            end do
        end do

        vib_fn_expansion_x_repr = f

    end function vib_fn_expansion_x_repr


end module basis

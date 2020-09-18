module basis

    ! =========================================================================
    ! Basis
    ! =========================================================================

    use envir
    use lho
    implicit none

    ! -------------------------------------------------------------------------
    ! Basis size
    ! -------------------------------------------------------------------------
    ! nd_size - number of discrete states
    ! ns_size - number of symmetric stretch vibrational states
    ! nt_size - number of asymmetric stretch vibrational states
    ! nb_size - number of bending vibrational states with angular momentum
    !  l in interval -lb_max, -lb_max + 2, ..., lb_max
    integer, save, protected :: Nd_size = 3
    integer, save, protected :: Ns_size = 10
    integer, save, protected :: Nt_size = 4
    integer, save, protected :: Nb_size = 5
    integer, save, protected :: Lb_max = 2
    ! #########################################################################

    contains

    ! set basis size
    subroutine init_basis_size(nd, ns, nt, nb, lb)
        integer, intent(in) :: nd, ns, nt, nb, lb

        Nd_size = nd
        Ns_size = ns
        Nt_size = nt
        Nb_size = nb
        Lb_max = lb

        print '(A)', repeat('=', 80)
        print '(A)', 'Setting basis size...'
        print '(A)', repeat('=', 80)
        print '(A, I0)', 'nd_size = ', Nd_size
        print '(A, I0)', 'ns_size = ', Ns_size
        print '(A, I0)', 'nt_size = ', Nt_size
        print '(A, I0)', 'nb_size = ', Nb_size
        print '(A, I0)', 'lb_max = ', Lb_max
        print '(A)', repeat('#', 80)

    end subroutine init_basis_size

    ! for n = 0 return 0
    ! for n odd return 1
    ! for n even return 2
    integer function lval(n)
        integer, intent(in) :: n

        if (n > 0) then
            lval = 2 - mod(n,2)
        else
            lval = 0
        end if

    end function lval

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
        complex(rp), intent(in) :: coefs(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: xs, xt, r, phi
        real(rp), optional, intent(in) :: s0, t0, r0
        complex(rp) :: f, c
        real(rp) :: s00, t00, r00
        integer :: is, it, ib, lb, j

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
        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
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

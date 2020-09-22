module psi_operators

    ! =========================================================================
    ! Coordinate operators acting on full wave function
    ! =========================================================================
    ! Full wave function is given by
    ! |Psi> = \sum_d\sum_ns\sum_nt\sum_nb\sum_lb psi(ns,nt,nb,lb,d) *
    !  * |ns>|nt>|nb,lb>|d>, where
    !     ns = 0,...,ns_size - 1 - symmetric stretch,
    !     nt = 0,...,nt_size - 1 - asymmetric stretch,
    !     nb = 0,...,nb_size - 1, lb = -lb_max,...,lb_max - bending,
    !     d = 1, 2, 3 - discrete states
    !
    ! Coefficients are stored in five-dimensional array
    !  psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,1:3).
    !
    ! Coordinate operators given by subroutines below act only on vibrational
    !  part of the wave function, but full five-dimensional arrays for in 
    !  and out coefficients are passed to the subroutines. Additional input 
    !  parameter d is passed to determine the discrete state that the operator
    !  acts on.
    ! #########################################################################

    use envir
    use basis
    use lho_operators

    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Symmetric stretch coordinate operators - s, polynomial(s)
    ! -------------------------------------------------------------------------
    ! coordinate operator s of symmetric stretch
    ! if s0 is given, then acting by operator xs = x0 * s (xs in bohrs)
    subroutine s_on_psi(d, psi, psi_out, s0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pa(0:ns_size-1), pa2(0:ns_size-1)
        real(rp) :: s00
        integer :: it, ib, lb, j

        psi_out = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    pa = psi(:,it,ib,lb,d)
                    call operator_q(pa, pa2, s00)
                    psi_out(:,it,ib,lb,d) =  pa2(:)
                end do
            end do
        end do

    end subroutine s_on_psi


    subroutine s_on_psi2(d, psi, psi_out, s0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pp
        real(rp) :: fc
        integer :: is, it, ib, lb, j, n

        psi_out = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            fc = s0 / sqrt(2.0_rp)
        else
            fc = 1.0_rp / sqrt(2.0_rp)
        end if

        n = ns_size
        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    psi_out(0,it,ib,lb,d) = fc * psi(1,it,ib,lb,d)
                    psi_out(n-1,it,ib,lb,d) = sqrt(1.0_rp*(n-1)) * fc &
                        & * psi(n-2,it,ib,lb,d)
                    do is = 1, n - 2
                        pp = (0.0_rp, 0.0_rp)
                        pp = pp + sqrt(1.0_rp*(is+1)) * psi(is+1,it,ib,lb,d)
                        pp = pp + sqrt(1.0_rp*is) * psi(is-1,it,ib,lb,d)
                        psi_out(is,it,ib,lb,d) =  fc * pp
                    end do 
                end do
            end do
        end do

    end subroutine s_on_psi2

    ! operator p(s) given by polynomial in symmetric stretch coordinate 
    ! p(s) = poly_coefs(1) + poly_coefs(2) * s + poly_coefs(3) * s^2 + ...
    ! if s0 is given, then acting by polynomial in xs = x0 * s (xs in bohrs)
    subroutine spoly_on_psi(d, psi, psi_out, poly_coefs, s0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), intent(in) :: poly_coefs(:)
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pa(0:ns_size-1), pa2(0:ns_size-1), phi(0:ns_size-1)
        real(rp) :: s00
        integer :: it, ib, lb, j, npoly, i

        psi_out = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        npoly = size(poly_coefs)

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    pa = psi(:,it,ib,lb,d)
                    phi = poly_coefs(1) * pa
                    do i = 2, npoly
                        call operator_q(pa, pa2, s00)
                        phi = phi + poly_coefs(i) * pa2
                        pa = pa2
                    end do
                    psi_out(:,it,ib,lb,d) =  phi(:)
                end do
            end do
        end do

    end subroutine spoly_on_psi
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Asymmetric stretch coordinate operators - t, t^2, t^4
    ! -------------------------------------------------------------------------
    ! coordinate operator t of asymmetric stretch
    ! if t0 is given, then acting by operator xt = t0 * t (xt in bohrs)
    subroutine t_on_psi(d, psi, psi_out, t0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:nt_size-1), pa2(0:nt_size-1)
        real(rp) :: t00
        integer :: is, ib, lb, j

        psi_out = (0.0_rp, 0.0_rp)

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do is = 0, ns_size - 1
                    pa = psi(is,:,ib,lb,d)
                    call operator_q(pa, pa2, t00)
                    psi_out(is,:,ib,lb,d) =  pa2(:)
                end do
            end do
        end do

    end subroutine t_on_psi

    ! coordinate operator t^2 of asymmetric stretch
    ! if t0 is given, then acting by operator xt^2 = (t0 * t)^2 (xt in bohrs)
    subroutine t2_on_psi(d, psi, psi_out, t0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:nt_size-1), pa2(0:nt_size-1)
        real(rp) :: t00
        integer :: is, ib, lb, j

        psi_out = (0.0_rp, 0.0_rp)

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do is = 0, ns_size - 1
                    pa = psi(is,:,ib,lb,d)
                    call operator_q2(pa, pa2, t00)
                    psi_out(is,:,ib,lb,d) =  pa2(:)
                end do
            end do
        end do

    end subroutine t2_on_psi

    ! coordinate operator t^4 of asymmetric stretch
    ! if t0 is given, then acting by operator xt^4 = (t0 * t)^4 (xt in bohrs)
    subroutine t4_on_psi(d, psi, psi_out, t0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:nt_size-1), pa2(0:nt_size-1)
        real(rp) :: t00
        integer :: is, ib, lb, j

        psi_out = (0.0_rp, 0.0_rp)

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do is = 0, ns_size - 1
                    pa = psi(is,:,ib,lb,d)
                    call operator_q4(pa, pa2, t00)
                    psi_out(is,:,ib,lb,d) =  pa2(:)
                end do
            end do
        end do

    end subroutine t4_on_psi

    ! #########################################################################
    ! -------------------------------------------------------------------------
    ! Bending coordinate operators - Q+, Q-, Q+^2, Q-^2, rho^2, rho^4
    ! -------------------------------------------------------------------------
    ! coordinate operator Q+ = rho * exp(i*phi) of bending
    ! if r0 is given, then acting by operator r+ = r0 * Q+ (r+ in bohrs)
    subroutine Qp_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_Qp(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine Qp_on_psi

    ! coordinate operator Q- = rho * exp(-i*phi) of bending
    ! if r0 is given, then acting by operator r- = r0 * Q- (r- in bohrs)
    subroutine Qm_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_Qm(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine Qm_on_psi

    ! coordinate operator Q+^2 = rho^2 * exp(2*i*phi) of bending
    ! if r0 is given, then acting by operator r+^2 = (r0 * Q+)^2 (r+ in bohrs)
    subroutine Qp2_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_Qp2(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine Qp2_on_psi

    ! coordinate operator Q-^2 = rho^2 * exp(-2*i*phi) of bending
    ! if r0 is given, then acting by operator r-^2 = (r0 * Q-)^2 (r- in bohrs)
    subroutine Qm2_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_Qm2(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine Qm2_on_psi

    ! coordinate operator rho^2 = Q+Q- of bending
    ! if r0 is given, then acting by operator r^2 = (r0 * rho)^2 (r in bohrs)
    subroutine rho2_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_rho2(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine rho2_on_psi

    ! coordinate operator rho^4 = (Q+Q-)^2 of bending
    ! if r0 is given, then acting by operator r^4 = (r0 * rho)^4 (r in bohrs)
    subroutine rho4_on_psi(d, psi, psi_out, r0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:nb_size-1,-lb_max:lb_max), &
           & pa2(0:nb_size-1,-lb_max:lb_max)
        real(rp) :: r00
        integer :: is, it

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt_size - 1
            do is = 0, ns_size -1
                pa = psi(is,it,:,:,d)
                call operator_rho4(pa, pa2, r00)
                psi_out(is,it,:,:,d) = pa2(:,:)
            end do
        end do

    end subroutine rho4_on_psi
    ! #########################################################################

end module psi_operators

module psi_operators

    ! =========================================================================
    ! Coordinate operators acting on full wave function
    ! =========================================================================

    use envir
    use basis
    use lho_operators

    implicit none

    contains

    ! -------------------------------------------------------------------------
    ! Symmetric stretch coordinate operators - s, polynomial(s)
    ! -------------------------------------------------------------------------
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

    
    subroutine t4_on_psi(d, psi, psi_out, t0)
        integer, intent(in) :: d
        complex(rp), intent(in) :: psi(0:,0:,0:,-lb_max:,:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-lb_max:,:)
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:nt_size-1), pa2(0:nt_size-1)
        real(rp) :: t00, time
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

end module psi_operators

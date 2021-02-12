module psi_operators

    ! =========================================================================
    ! Coordinate operators acting on vibrational wave function
    ! =========================================================================
    ! Full wave function is given by
    ! |Psi> = \sum_d\sum_ns\sum_nt\sum_nb\sum_lb psi(ns,nt,nb,lb,d) *
    !  * |ns>|nt>|nb,lb>|d>, where
    !     ns = 0,...,ns_size - 1 - symmetric stretch,
    !     nt = 0,...,nt_size - 1 - asymmetric stretch,
    !     nb = 0,...,nb_size - 1, lb = -2,...,2 - bending,
    !     d = 1, 2, 3 - discrete states
    !
    ! Coefficients are stored in five-dimensional array
    !  psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-2:2,1:3),
    !  i.e. 1st index - symmetric stretch (ns)
    !       2nd index - asymmetric stretch (nt)
    !       3rd and 4th indices - bending (nb,lb)
    !       5th index - discrete state (d)
    !
    ! Coordinate operators given by subroutines below act only on vibrational
    !  part of the wave function, i.e. on 
    !  vib_psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-2:2).
    !
    ! The following operators are implemented:
    ! 1) symmetric stretch - coordinate s
    !     operators: s, polynomial(s)
    ! 2) asymmetric stretch - coordinate t
    !     operators: t, t^2, t^4
    ! 3) bending - coordinates Q+, Q-, rho^2 = Q+Q- = Q-Q+
    !     operators: Q+, Q-, Q+^2, Q-^2, rho^2, rho^4 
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
    subroutine s_on_psi(psi, psi_out, s0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pa(0:size(psi,1)-1), pa2(0:size(psi,1)-1)
        real(rp) :: s00
        integer :: it, ib, lb, j, nt, nb

        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    pa = psi(:,it,ib,lb)
                    call operator_q(pa, pa2, s00)
                    psi_out(:,it,ib,lb) =  pa2(:)
                end do
            end do
        end do

    end subroutine s_on_psi


    ! operator p(s) given by polynomial in symmetric stretch coordinate 
    ! p(s) = poly_coefs(1) + poly_coefs(2) * s + poly_coefs(3) * s^2 + ...
    ! if s0 is given, then acting by polynomial in xs = x0 * s (xs in bohrs)
    subroutine spoly_on_psi(psi, psi_out, poly_coefs, basis_mask, s0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        real(rp), intent(in) :: poly_coefs(:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pa(0:size(psi,1)-1), pa2(0:size(psi,1)-1), &
            & phi(0:size(psi,1)-1)
        real(rp) :: s00
        integer :: ns, nt, nb, it, ib, lb, j, npoly, i, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
    
        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        npoly = size(poly_coefs)
   
        if (use_mask) then
            phi = (0.0_rp, 0.0_rp)
            pa = (0.0_rp, 0.0_rp)
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, basis_mask%nt_for_ib(ib) - 1
                        n = basis_mask%ns_for_it_ib(it, ib)
                        pa(0:n-1) = psi(0:n-1,it,ib,lb)
                        phi(0:n-1) = poly_coefs(1) * pa(0:n-1)
                        do i = 2, npoly
                            call operator_q(pa(0:n-1), pa2(0:n-1), s00)
                            phi(0:n-1) = phi(0:n-1) &
                                & + poly_coefs(i) * pa2(0:n-1)
                            pa(0:n-1) = pa2(0:n-1)
                        end do
                        psi_out(0:n-1,it,ib,lb) =  phi(0:n-1)
                    end do
                end do
            end do

        else
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        pa = psi(:,it,ib,lb)
                        phi = poly_coefs(1) * pa
                        do i = 2, npoly
                            call operator_q(pa, pa2, s00)
                            phi = phi + poly_coefs(i) * pa2
                            pa = pa2
                        end do
                        psi_out(:,it,ib,lb) =  phi(:)
                    end do
                end do
            end do
        end if

    end subroutine spoly_on_psi

    ! restricted operator p(s) given by polynomial in symmetric stretch
    !  coordinate, basis in symmetric and asymmetric stretch is restricted
    !  to states (nsmin, ..., nsmax) and (ntmin, ..., ntmax) where nsmin, 
    !  ntmin are not necessary 0
    ! p(s) = poly_coefs(1) + poly_coefs(2) * s + poly_coefs(3) * s^2 + ...
    ! if s0 is given, then acting by polynomial in xs = x0 * s (xs in bohrs)
    subroutine restricted_spoly_on_psi(nsmin, ntmin, nbmin, psi, psi_out, &
            & poly_coefs, basis_mask, s0)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi(nsmin:,ntmin:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(nsmin:,ntmin:,nbmin:,-2:)
        real(rp), intent(in) :: poly_coefs(:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: s0
        complex(rp) :: pa(nsmin:nsmin+size(psi,1)-1)
        complex(rp) :: pa2(nsmin:nsmin+size(psi,1)-1)
        complex(rp) :: phi(nsmin:nsmin+size(psi,1)-1)
        real(rp) :: s00
        integer :: nt, nb, it, ib, lb, j, npoly, i, ntmax, nbmax
        logical :: use_mask

        nt = size(psi, 2)
        nb = size(psi, 3)
        ntmax = ntmin + nt - 1
        nbmax = nbmin + nb - 1
    
        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        npoly = size(poly_coefs)
   
        do ib = nbmin, nbmax
            j = lval(ib)
            do lb = -j, j, 2
                do it = ntmin, ntmax
                    pa = psi(:,it,ib,lb)
                    phi = poly_coefs(1) * pa
                    do i = 2, npoly
                        call restricted_operator_q(nsmin, pa, pa2, s00)
                        phi = phi + poly_coefs(i) * pa2
                        pa = pa2
                    end do
                    psi_out(:,it,ib,lb) =  phi(:)
                end do
            end do
        end do

    end subroutine restricted_spoly_on_psi
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Asymmetric stretch coordinate operators - t, t^2, t^4
    ! -------------------------------------------------------------------------
    ! coordinate operator t of asymmetric stretch
    ! if t0 is given, then acting by operator xt = t0 * t (xt in bohrs)
    subroutine t_on_psi(psi, psi_out, basis_mask, t0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:size(psi,2)-1), pa2(0:size(psi,2)-1)
        real(rp) :: t00
        integer :: ns, nt, nb, is, ib, lb, j, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        ! if basis size in asymmetric stretch is 1, just return 0
        if (nt == 1) then 
            psi_out = (0.0_rp, 0.0_rp)
            return
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do is = 0, basis_mask%ns_for_ib(ib) - 1
                        n = basis_mask%nt_for_is_ib(is, ib)
                        pa(0:n-1) = psi(is,0:n-1,ib,lb)
                        call operator_q(pa(0:n-1), pa2(0:n-1), t00)
                        psi_out(is,0:n-1,ib,lb) = pa2(0:n-1)
                    end do
                end do
            end do

        else
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do is = 0, ns - 1
                        pa = psi(is,:,ib,lb)
                        call operator_q(pa, pa2, t00)
                        psi_out(is,:,ib,lb) =  pa2(:)
                    end do
                end do
            end do
        end if

    end subroutine t_on_psi

    ! restricted coordinate operator t of asymmetric stretch
    !  basis in symmetric and asymmetric stretch is restricted
    !  to states (nsmin, ..., nsmax) and (ntmin, ..., ntmax) where nsmin, 
    !  ntmin are not necessary 0
    ! if t0 is given, then acting by operator xt = t0 * t (xt in bohrs)
    subroutine restricted_t_on_psi(nsmin, ntmin, nbmin, psi, psi_out, basis_mask, t0)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi(nsmin:,ntmin:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(nsmin:,ntmin:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(ntmin:ntmin+size(psi,2)-1)
        complex(rp) :: pa2(ntmin:ntmin+size(psi,2)-1)
        real(rp) :: t00
        integer :: ns, nt, nb, is, ib, lb, j, nsmax, nbmax
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        nsmax = nsmin + ns - 1
        nbmax = nbmin + nb - 1

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        ! if basis size in asymmetric stretch is 1, just return 0
        if (nt == 1) then 
            psi_out = (0.0_rp, 0.0_rp)
            return
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        do ib = nbmin, nbmax
            j = lval(ib)
            do lb = -j, j, 2
                do is = nsmin, nsmax
                    pa = psi(is,:,ib,lb)
                    call restricted_operator_q(ntmin, pa, pa2, t00)
                    psi_out(is,:,ib,lb) =  pa2(:)
                end do
            end do
        end do

    end subroutine restricted_t_on_psi

    ! coordinate operator t^2 of asymmetric stretch
    ! if t0 is given, then acting by operator xt^2 = (t0 * t)^2 (xt in bohrs)
    subroutine t2_on_psi(psi, psi_out, basis_mask, t0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:size(psi,2)-1), pa2(0:size(psi,2)-1)
        real(rp) :: t00
        integer :: ns, nt, nb, is, ib, lb, j, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        ! if basis size in asymmetric stretch is 1, just return 0
        if (nt == 1) then 
            psi_out = (0.0_rp, 0.0_rp)
            return
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do is = 0, basis_mask%ns_for_ib(ib) - 1
                        n = basis_mask%nt_for_is_ib(is, ib)
                        pa(0:n-1) = psi(is,0:n-1,ib,lb)
                        call operator_q2(pa(0:n-1), pa2(0:n-1), t00)
                        psi_out(is,0:n-1,ib,lb) = pa2(0:n-1)
                    end do
                end do
            end do

        else
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do is = 0, ns - 1
                        pa = psi(is,:,ib,lb)
                        call operator_q2(pa, pa2, t00)
                        psi_out(is,:,ib,lb) =  pa2(:)
                    end do
                end do
            end do
        end if

    end subroutine t2_on_psi

    ! restricted coordinate operator t^2 of asymmetric stretch
    !  basis in symmetric and asymmetric stretch is restricted
    !  to states (nsmin, ..., nsmax) and (ntmin, ..., ntmax) where nsmin, 
    !  ntmin are not necessary 0
    ! if t0 is given, then acting by operator xt = t0 * t (xt in bohrs)
    subroutine restricted_t2_on_psi(nsmin, ntmin, nbmin, psi, psi_out, basis_mask, t0)
        integer, intent(in) :: nsmin, ntmin, nbmin
        complex(rp), intent(in) :: psi(nsmin:,ntmin:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(nsmin:,ntmin:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(ntmin:ntmin+size(psi,2)-1)
        complex(rp) :: pa2(ntmin:ntmin+size(psi,2)-1)
        real(rp) :: t00
        integer :: ns, nt, nb, is, ib, lb, j, nsmax, nbmax
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        nsmax = nsmin + ns - 1
        nbmax = nbmin + nb - 1

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
      !  psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
      !  psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
      !  psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
      !  psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
      !  psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
      !  psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        ! if basis size in asymmetric stretch is 1, just return 0
        if (nt == 1) then 
            psi_out = (0.0_rp, 0.0_rp)
            return
        end if

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        do ib = nbmin, nbmax
            j = lval(ib)
            do lb = -j, j, 2
                do is = nsmin, nsmax
                    pa = psi(is,:,ib,lb)
                    call restricted_operator_q2(ntmin, pa, pa2, t00)
                    psi_out(is,:,ib,lb) =  pa2(:)
                end do
            end do
        end do

    end subroutine restricted_t2_on_psi



    ! coordinate operator t^4 of asymmetric stretch
    ! if t0 is given, then acting by operator xt^4 = (t0 * t)^4 (xt in bohrs)
    subroutine t4_on_psi(psi, psi_out, t0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        real(rp), optional, intent(in) :: t0
        complex(rp) :: pa(0:size(psi,2)-1), pa2(0:size(psi,2)-1)
        real(rp) :: t00
        integer :: ns, nb, is, ib, lb, j

        ns = size(psi, 1)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (present(t0)) then
            t00 = t0
        else
            t00 = 1.0_rp
        end if

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do is = 0, ns - 1
                    pa = psi(is,:,ib,lb)
                    call operator_q4(pa, pa2, t00)
                    psi_out(is,:,ib,lb) =  pa2(:)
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
    subroutine Qp_on_psi(psi, psi_out, basis_mask, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qp(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call operator_Qp(pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine Qp_on_psi

    ! coordinate operator Q+ = rho * exp(i*phi) of bending
    ! if r0 is given, then acting by operator r+ = r0 * Q+ (r+ in bohrs)
    subroutine restricted_Qp_on_psi(nbmin, psi, psi_out, basis_mask, r0)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(nbmin:nbmin+size(psi,3)-1,-2:2), &
            & pa2(nbmin:nbmin+size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qp(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call restricted_operator_Qp(nbmin, pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine restricted_Qp_on_psi

    ! coordinate operator Q- = rho * exp(-i*phi) of bending
    ! if r0 is given, then acting by operator r- = r0 * Q- (r- in bohrs)
    subroutine Qm_on_psi(psi, psi_out, basis_mask, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qm(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call operator_Qm(pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine Qm_on_psi

    ! coordinate operator Q- = rho * exp(-i*phi) of bending
    ! if r0 is given, then acting by operator r- = r0 * Q- (r- in bohrs)
    subroutine restricted_Qm_on_psi(nbmin, psi, psi_out, basis_mask, r0)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(nbmin:nbmin+size(psi,3)-1,-2:2), &
            & pa2(nbmin:nbmin+size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qm(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call restricted_operator_Qm(nbmin, pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine restricted_Qm_on_psi

    ! coordinate operator Q+^2 = rho^2 * exp(2*i*phi) of bending
    ! if r0 is given, then acting by operator r+^2 = (r0 * Q+)^2 (r+ in bohrs)
    subroutine Qp2_on_psi(psi, psi_out, basis_mask, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qp2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call operator_Qp2(pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine Qp2_on_psi

    ! coordinate operator Q+^2 = rho^2 * exp(2*i*phi) of bending
    ! if r0 is given, then acting by operator r+^2 = (r0 * Q+)^2 (r+ in bohrs)
    subroutine restricted_Qp2_on_psi(nbmin, psi, psi_out, basis_mask, r0)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(nbmin:nbmin+size(psi,3)-1,-2:2), &
            & pa2(nbmin:nbmin+size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qp2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call restricted_operator_Qp2(nbmin, pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine restricted_Qp2_on_psi

    ! coordinate operator Q-^2 = rho^2 * exp(-2*i*phi) of bending
    ! if r0 is given, then acting by operator r-^2 = (r0 * Q-)^2 (r- in bohrs)
    subroutine Qm2_on_psi(psi, psi_out, basis_mask, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qm2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call operator_Qm2(pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if


    end subroutine Qm2_on_psi

    ! coordinate operator Q-^2 = rho^2 * exp(-2*i*phi) of bending
    ! if r0 is given, then acting by operator r-^2 = (r0 * Q-)^2 (r- in bohrs)
    subroutine restricted_Qm2_on_psi(nbmin, psi, psi_out, basis_mask, r0)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(nbmin:nbmin+size(psi,3)-1,-2:2), &
            & pa2(nbmin:nbmin+size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_Qm2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call restricted_operator_Qm2(nbmin, pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if


    end subroutine restricted_Qm2_on_psi

    ! coordinate operator rho^2 = Q+Q- of bending
    ! if r0 is given, then acting by operator r^2 = (r0 * rho)^2 (r in bohrs)
    subroutine rho2_on_psi(psi, psi_out, basis_mask, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        !psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
        psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
        psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_rho2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    call operator_rho2(pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine rho2_on_psi

    ! coordinate operator rho^2 = Q+Q- of bending
    ! if r0 is given, then acting by operator r^2 = (r0 * rho)^2 (r in bohrs)
    subroutine restricted_rho2_on_psi(nbmin, psi, psi_out, basis_mask, r0)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi(0:,0:,nbmin:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,nbmin:,-2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(nbmin:nbmin+size(psi,3)-1,-2:2), &
            & pa2(nbmin:nbmin+size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, nb, is, it, n
        logical :: use_mask

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        psi_out = (0.0_rp, 0.0_rp)
        ! only initiate elements that are not set
       ! psi_out(:,:,0,:) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,2::2,-1) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,0) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,2) = (0.0_rp, 0.0_rp)
       ! psi_out(:,:,1::2,-2) = (0.0_rp, 0.0_rp)

        if (nb == 1) return

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do it = 0, nt - 1
                do is = 0, basis_mask%ns_for_it(it) - 1
                    n = basis_mask%nb_for_is_it(is, it)
                    pa(0:n-1,:) = psi(is,it,0:n-1,:)
                    call operator_rho2(pa(0:n-1,:), pa2(0:n-1,:), r00)
                    psi_out(is,it,0:n-1,:) = pa2(0:n-1,:)
                end do
            end do

        else
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pa = psi(is,it,:,:)
                    !call operator_rho2(pa, pa2, r00)
                    call restricted_operator_rho2(nbmin, pa, pa2, r00)
                    psi_out(is,it,:,:) = pa2(:,:)
                end do
            end do
        end if

    end subroutine restricted_rho2_on_psi

    ! coordinate operator rho^4 = (Q+Q-)^2 of bending
    ! if r0 is given, then acting by operator r^4 = (r0 * rho)^4 (r in bohrs)
    subroutine rho4_on_psi(psi, psi_out, r0)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:)
        complex(rp), intent(out) :: psi_out(0:,0:,0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pa(0:size(psi,3)-1,-2:2), pa2(0:size(psi,3)-1,-2:2)
        real(rp) :: r00
        integer :: ns, nt, is, it

        ns = size(psi, 1)
        nt = size(psi, 2)

        psi_out = (0.0_rp, 0.0_rp)

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        do it = 0, nt - 1
            do is = 0, ns - 1
                pa = psi(is,it,:,:)
                call operator_rho4(pa, pa2, r00)
                psi_out(is,it,:,:) = pa2(:,:)
            end do
        end do

    end subroutine rho4_on_psi
    ! #########################################################################

end module psi_operators

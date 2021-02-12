module lho_operators

    ! =========================================================================
    ! Coordinate operators - LHO and 2D LHO
    ! =========================================================================
    ! to use operators q and q^2, it is necessary to precalculate square roots
    !  call precalc_sqrt_for_lho_ops(n)

    use envir
    implicit none

    ! arrays to store precalculated square roots for q and q^2 operators
    real(rp), allocatable, save, protected :: sqrt_for_lho_q_op(:)
    real(rp), allocatable, save, protected :: sqrt_for_lho_q2_op(:)

    contains

    ! precalculate square roots
    subroutine precalc_sqrt_for_lho_ops(nmax)
        integer, intent(in) :: nmax
        integer :: i, n

        n = 0
        if (allocated(sqrt_for_lho_q_op)) then 
            n = size(sqrt_for_lho_q_op)
            if (nmax > n) deallocate(sqrt_for_lho_q_op)
        end if

        if (allocated(sqrt_for_lho_q2_op)) then
            n = size(sqrt_for_lho_q2_op)
            if (nmax > n) deallocate(sqrt_for_lho_q2_op)
        end if

        if (nmax <= n) then
            !print '(A)', 'precalc_sqrt_for_lho_ops: square roots already&
            !    & calculated...'
            return
        end if

        if (.not. allocated(sqrt_for_lho_q_op)) then
            allocate(sqrt_for_lho_q_op(nmax))
        end if

        if (.not. allocated(sqrt_for_lho_q2_op)) then
            allocate(sqrt_for_lho_q2_op(0:nmax-1))
        end if

        print '(A, I0, A)', 'precalc_sqrt_for_lho_ops: calculating square &
            &roots up to n = ', nmax, '...'

        ! for q operator
        do i = 1, nmax
            sqrt_for_lho_q_op(i) = sqrt(1.0_rp * i)
        end do

        ! for q^2 operator
        do i = 0, nmax - 1
            sqrt_for_lho_q2_op(i) = sqrt(1.0_rp * (i+1) * (i+2))
        end do

    end subroutine precalc_sqrt_for_lho_ops

    ! -------------------------------------------------------------------------
    ! LHO operators - q, q^2, q^4
    ! -------------------------------------------------------------------------
    ! subroutines below return the vector of expansion coefficients psi(:) 
    ! which is the result of acting of operator O on initial vector phi(:)
    ! |phi> = \sum_n phi(n) |n>, |psi> = O|phi>
    ! psi(n) = <n|psi> = <n|O|phi> = \sum_m <n|O|m> phi(m)
    !
    ! coordinate operator q
    ! if x0 is given, then acting by operator x = x0 * q (x in bohrs)
    subroutine operator_q(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: fc, x00
        integer :: i, n

        !psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 / sqrt2
        n = size(phi)

        if (n == 1) then 
            psi = (0.0_rp, 0.0_rp)
            return
        end if

        psi(0) = fc * phi(1)
        !psi(n-1) = sqrt(1.0_rp*(n-1)) * fc * phi(n-2)
        psi(n-1) = sqrt_for_lho_q_op(n-1) * fc * phi(n-2)
        do i = 1, n - 2
            !pp = sqrt(1.0_rp*(i+1)) * phi(i+1) + sqrt(1.0_rp*i) * phi(i-1)
            pp = sqrt_for_lho_q_op(i+1) * phi(i+1) & 
                & + sqrt_for_lho_q_op(i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine operator_q

    ! coordinate operator q acting on states with n in (nmin, ..., nmax)
    ! if x0 is given, then acting by operator x = x0 * q (x in bohrs)
    subroutine restricted_operator_q(nmin, phi, psi, x0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:)
        complex(rp), intent(out) :: psi(nmin:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: fc, x00
        integer :: i, n, nmax

        !psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 / sqrt2
        n = size(phi)
        nmax = nmin + n - 1

        if (n == 1) then 
            psi = (0.0_rp, 0.0_rp)
            return
        end if

        psi(nmin) = sqrt_for_lho_q_op(nmin+1) * fc * phi(nmin+1)
        psi(nmax) = sqrt_for_lho_q_op(nmax) * fc * phi(nmax-1)
        do i = nmin + 1, nmax - 1
            pp = sqrt_for_lho_q_op(i+1) * phi(i+1) & 
                & + sqrt_for_lho_q_op(i) * phi(i-1)
            psi(i) =  fc * pp
        end do 

    end subroutine restricted_operator_q

    ! coordinate operator q^2
    ! if x0 is given, then acting by operator x^2 = (x0 * q)^2 (x in bohrs)
    subroutine operator_q2(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: x00, fc
        integer :: i, n

        !psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = 0.5_rp * x00 * x00
        n = size(phi)

        if (n == 1) then 
            psi(0) = fc * phi(0)
            return
        end if

        if (n == 2) then 
            psi(0) = fc * phi(0)
            psi(1) = 3.0_rp * fc * phi(1)
            return
        end if

        if (n == 3) then 
            psi(0) = fc * phi(0)
            psi(1) = 3.0_rp * fc * phi(1)
            pp = sqrt2 * phi(0) + 5.0_rp * phi(2)
            psi(2) = fc * pp
            return
        end if

        pp = phi(0) + sqrt2 * phi(2)
        psi(0) = fc * pp
        pp = 3.0_rp * phi(1) + sqrt(6.0_rp) * phi(3)
        psi(1) = fc * pp

        !pp = sqrt(1.0_rp*(n-2)*(n-3)) * phi(n-4) &
        !    & + (2.0_rp*(n-2)+1) * phi(n-2)
        pp = sqrt_for_lho_q2_op(n-4) * phi(n-4) &
            & + (2.0_rp*(n-2)+1) * phi(n-2)
         psi(n-2) = fc * pp
        !pp = sqrt(1.0_rp*(n-1)*(n-2)) * phi(n-3) &
        !    & + (2.0_rp*(n-1)+1) * phi(n-1)
        pp = sqrt_for_lho_q2_op(n-3) * phi(n-3) &
            & + (2.0_rp*(n-1)+1) * phi(n-1)
        psi(n-1) = fc * pp

        do i = 2, n - 3
            !pp = sqrt(1.0_rp*i*(i-1)) * phi(i-2) + (2.0_rp*i+1) * phi(i) &
            !    & + sqrt(1.0_rp*(i+1)*(i+2)) * phi(i+2)
            pp = sqrt_for_lho_q2_op(i-2) * phi(i-2) + (2.0_rp*i+1) * phi(i) &
                & + sqrt_for_lho_q2_op(i) * phi(i+2)
            psi(i) = fc * pp
        end do

    end subroutine operator_q2

    ! coordinate operator q^2 acting on states with n in (nmin, ..., nmax)
    ! if x0 is given, then acting by operator x^2 = (x0 * q)^2 (x in bohrs)
    subroutine restricted_operator_q2(nmin, phi, psi, x0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:)
        complex(rp), intent(out) :: psi(nmin:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: x00, fc
        integer :: i, n, nmax

        !psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = 0.5_rp * x00 * x00
        n = size(phi)
        nmax = nmin + n - 1

        if (n == 1) then 
            psi(nmin) = fc * phi(nmin)
            return
        end if

        if (n == 2) then 
            psi(nmin) = fc * phi(nmin)
            psi(nmin+1) = 3.0_rp * fc * phi(nmin+1)
            return
        end if

        if (n == 3) then 
            psi(nmin) = fc * phi(nmin)
            psi(nmin+1) = 3.0_rp * fc * phi(nmin+1)
            pp = sqrt2 * phi(nmin) + 5.0_rp * phi(nmin+2)
            psi(nmin+2) = fc * pp
            return
        end if

        pp = (2.0_rp*nmin + 1) * phi(nmin) + &
            & sqrt_for_lho_q2_op(nmin) * phi(nmin+2)
        psi(nmin) = fc * pp
        pp = (2.0_rp*(nmin+1) + 1) * phi(nmin+1) + &
            & sqrt_for_lho_q2_op(nmin+1) * phi(nmin+3)
        psi(nmin+1) = fc * pp

        pp = sqrt_for_lho_q2_op(nmax-3) * phi(nmax-3) &
            & + (2.0_rp*(nmax-1)+1) * phi(nmax-1)
        psi(nmax-1) = fc * pp
        pp = sqrt_for_lho_q2_op(nmax-2) * phi(nmax-2) &
            & + (2.0_rp*(nmax)+1) * phi(nmax)
        psi(nmax) = fc * pp

        do i = nmin + 2, nmax - 2
            pp = sqrt_for_lho_q2_op(i-2) * phi(i-2) + (2.0_rp*i+1) * phi(i) &
                & + sqrt_for_lho_q2_op(i) * phi(i+2)
            psi(i) = fc * pp
        end do

    end subroutine restricted_operator_q2


    ! coordinate operator q^4
    ! if x0 is given, then acting by operator x^4 = (x0 * q)^4 (x in bohrs)
    subroutine operator_q4(phi, psi, x0)
        complex(rp), intent(in) :: phi(0:)
        complex(rp), intent(out) :: psi(0:)
        real(rp), optional, intent(in) :: x0
        complex(rp) :: pp
        real(rp) :: x00, fc
        integer :: i, n

        psi = (0.0_rp, 0.0_rp)

        if (present(x0)) then
            x00 = x0
        else
            x00 = 1.0_rp
        end if

        fc = x00 * x00
        fc = 0.25_rp * fc * fc
        n = size(phi)

        pp = 3.0_rp * phi(0) + 6.0_rp * sqrt(2.0_rp) * phi(2) &
            & + sqrt(24.0_rp) * phi(4)
        psi(0) = fc * pp
        pp = 15.0_rp * phi(1) + 10.0_rp * sqrt(6.0_rp) * phi(3) &
            & + sqrt(120.0_rp) * phi(5)
        psi(1) = fc * pp
        pp = 6.0_rp * sqrt(2.0_rp) * phi(0) + 39.0_rp * phi(2) &
            & + 14.0_rp * sqrt(12.0_rp) * phi(4) + sqrt(360.0_rp) * phi(6)
        psi(2) = fc * pp
        pp = 10.0_rp * sqrt(6.0_rp) * phi(1) + 75.0_rp * phi(3) &
            & + 18.0_rp * sqrt(20.0_rp) * phi(5) + sqrt(840.0_rp) * phi(7)
        psi(3) = fc * pp

        pp = sqrt(1.0_rp*(n-4)*(n-5)*(n-6)*(n-7)) * phi(n-8) &
            & + (4.0_rp*(n-4)-2) * sqrt(1.0_rp*(n-4)*(n-5)) * phi(n-6) &
            & + (6.0_rp*(n-4)*(n-4) + 6*(n-4) + 3) * phi(n-4) &
            & + (4.0_rp*(n-4)+6) * sqrt(1.0_rp*(n-3)*(n-2)) * phi(n-2)
        psi(n-4) = fc * pp
        pp = sqrt(1.0_rp*(n-3)*(n-4)*(n-5)*(n-6)) * phi(n-7) &
            & + (4.0_rp*(n-3)-2) * sqrt(1.0_rp*(n-3)*(n-4)) * phi(n-5) &
            & + (6.0_rp*(n-3)*(n-3) + 6*(n-3) + 3) * phi(n-3) &
            & + (4.0_rp*(n-3)+6) * sqrt(1.0_rp*(n-2)*(n-1)) * phi(n-1)
        psi(n-3) = fc * pp
        pp = sqrt(1.0_rp*(n-2)*(n-3)*(n-4)*(n-5)) * phi(n-6) &
            & + (4.0_rp*(n-2)-2) * sqrt(1.0_rp*(n-2)*(n-3)) * phi(n-4) &
            & + (6.0_rp*(n-2)*(n-2) + 6*(n-2) + 3) * phi(n-2)
        psi(n-2) = fc * pp
        pp = sqrt(1.0_rp*(n-1)*(n-2)*(n-3)*(n-4)) * phi(n-5) &
            & + (4.0_rp*(n-1)-2) * sqrt(1.0_rp*(n-1)*(n-2)) * phi(n-3) &
            & + (6.0_rp*(n-1)*(n-1) + 6*(n-1) + 3) * phi(n-1)
        psi(n-1) = fc * pp

        do i = 4, n - 5
            pp = sqrt(1.0_rp*i*(i-1)*(i-2)*(i-3)) * phi(i-4) &
                & + (4.0_rp*i-2) * sqrt(1.0_rp*i*(i-1)) * phi(i-2) &
                & + (6.0_rp*i*i + 6*i + 3) * phi(i) &
                & + (4.0_rp*i+6) * sqrt(1.0_rp*(i+1)*(i+2)) * phi(i+2) &
                & + sqrt(1.0_rp*(i+1)*(i+2)*(i+3)*(i+4)) * phi(i+4)
            psi(i) = fc * pp
        end do

    end subroutine operator_q4
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! 2D LHO operators - Q+, Q-, Q+^2, Q-^2, rho^2, rho^4
    ! -------------------------------------------------------------------------
    ! subroutines below return the vector of expansion coefficients psi(:,:) 
    ! which is the result of acting of operator O on initial vector phi(:,:)
    ! |phi> = \sum_n\sum_l phi(n,l) |n,l>, values of l are restricted to 
    !  be abs(l) <= 2, i.e. for n even, l = -2, 0, 2, for n odd, l = -1, 1
    !  (for n = 0, l = 0) 
    ! |psi> = O|phi>
    ! psi(n,l) = <n,l|psi> = <n,l|O|phi> = \sum_m\sum_k <n,l|O|m,k> phi(m,k)
    !
    ! auxiliary function
    ! for n = 0 return 0
    ! for n odd return 1
    ! for n even return 2
    ! that is for given n, the following values of l are valid
    !  l = -lval(n), lval(n), 2
    ! i.e.  n = 0, l =0
    !       n even (>0), l = -2, 0, 2
    !       n odd, l = -1, 1
    integer function lval(n)
        integer, intent(in) :: n

        if (n > 0) then
            lval = 2 - mod(n,2)
        else
            lval = 0
        end if

    end function lval

    ! auxiliary signum functions 
    ! return (-1) for j > 0
    ! return (+1) for j <= 0
    real(rp) function sgn_pg(j)
        integer, intent(in) :: j

        if (j > 0) then
            sgn_pg = 1.0_rp
        else
            sgn_pg = -1.0_rp
        end if

    end function sgn_pg

    ! return (-1) for j >= 0
    ! return (+1) for j < 0
    real(rp) function sgn_pge(j)
        integer, intent(in) :: j

        if (j >= 0) then
            sgn_pge = 1.0_rp
        else
            sgn_pge = -1.0_rp
        end if

    end function sgn_pge

    ! coordinate operator Q+ = rho * exp(i*theta)
    ! if r0 is given, then acting by operator r+ = r0 * Q+
    !  (r+ in bohrs)
    subroutine operator_Qp(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: r00, fc
        integer :: n, lb, i

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)

        if (n == 1) return

        fc = r00 / sqrt2

        ! possible values of l = -2, -1, 0, 1, 2
        ! (0,0)
        psi(0,0) = r00 * phi(1,-1)

        ! (n,-2) - already zero
     
        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = 0, 2
        ! nmax odd do l = -1, 1
        i = lval(n-1)
        do lb = -mod(n-1,2), i, 2
            pp = sgn_pg(lb) * sqrt(1.0_rp*(n-1+lb)) * phi(n-2,lb-1)
            psi(n-1,lb) = fc * pp
        end do

        do i = 1, n - 2
            do lb = -mod(i,2), lval(i), 2
                pp = -sqrt(1.0_rp*(i-lb+2)) * phi(i+1,lb-1) &
                    & + sqrt(1.0_rp*(i+lb)) * phi(i-1,lb-1)
                psi(i,lb) = fc * sgn_pg(lb) * pp
            end do
        end do

    end subroutine operator_Qp

    ! coordinate operator Q+ = rho * exp(i*theta) acting on 
    !  states with n in (nmin,...,nmax)
    ! if r0 is given, then acting by operator r+ = r0 * Q+
    !  (r+ in bohrs)
    subroutine restricted_operator_Qp(nmin, phi, psi, r0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:,-2:)
        complex(rp), intent(out) :: psi(nmin:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: r00, fc
        integer :: n, lb, i, nmax

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)
        nmax = nmin + n - 1

        if (n == 1) return

        fc = r00 / sqrt2

        ! possible values of l = -2, -1, 0, 1, 2
        ! (nmin, l)
        ! nmin even do l = 0, 2
        ! nmin odd do l = -1, 1
        i = lval(nmin)
        do lb = -mod(nmin,2), i, 2
            pp = -sgn_pg(lb) * sqrt(1.0_rp*(nmin-lb+2)) * phi(nmin+1,lb-1)
            psi(nmin,lb) = fc * pp
        end do

        ! (n,-2) - already zero
     
        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = 0, 2
        ! nmax odd do l = -1, 1
        i = lval(nmax)
        do lb = -mod(nmax,2), i, 2
            pp = sgn_pg(lb) * sqrt(1.0_rp*(nmax+lb)) * phi(nmax-1,lb-1)
            psi(nmax,lb) = fc * pp
        end do

        do i = nmin + 1, nmax - 1
            do lb = -mod(i,2), lval(i), 2
                pp = -sqrt(1.0_rp*(i-lb+2)) * phi(i+1,lb-1) &
                    & + sqrt(1.0_rp*(i+lb)) * phi(i-1,lb-1)
                psi(i,lb) = fc * sgn_pg(lb) * pp
            end do
        end do

    end subroutine restricted_operator_Qp

    ! coordinate operator Q- = rho * exp(-i*theta)
    ! if r0 is given, then acting by operator r- = r0 * Q-
    !  (r- in bohrs)
    subroutine operator_Qm(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: r00, fc
        integer :: n, lb, i

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)

        if (n == 1) return

        fc = r00 / sqrt2

        ! possible values of l = -2, -1, 0, 1, 2
        ! (0,0)
        psi(0,0) = r00 * phi(1,1)
        ! (n,2) can be non zero only if there are states with l=3
        ! (n,2) - already zero
     
        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = -2, 0
        ! nmax odd do l = -1, 1
        i = lval(n-1)
        do lb = -i, mod(n-1,2), 2
            pp = -sgn_pge(lb) * sqrt(1.0_rp*(n-1-lb)) * phi(n-2,lb+1)
            psi(n-1,lb) = fc * pp
        end do

        do i = 1, n - 2
            do lb = -lval(i), mod(i,2), 2
                pp = sqrt(1.0_rp*(i+lb+2)) * phi(i+1,lb+1) &
                    & - sqrt(1.0_rp*(i-lb)) * phi(i-1,lb+1)
                psi(i,lb) = fc * sgn_pge(lb) * pp
            end do
        end do

    end subroutine operator_Qm

    ! coordinate operator Q- = rho * exp(-i*theta) acting on 
    !  states with n in (nmin,...,nmax)
    ! if r0 is given, then acting by operator r- = r0 * Q-
    !  (r- in bohrs)
    subroutine restricted_operator_Qm(nmin, phi, psi, r0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:,-2:)
        complex(rp), intent(out) :: psi(nmin:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: r00, fc
        integer :: n, lb, i, nmax

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)
        nmax = nmin + n - 1

        if (n == 1) return

        fc = r00 / sqrt2

        ! possible values of l = -2, -1, 0, 1, 2
        ! (nmin, l)
        ! nmin even do l = -2, 0
        ! nmin odd do l = -1, 1
        i = lval(nmin)
        do lb = -i, mod(nmin,2), 2
            pp = sgn_pge(lb) * sqrt(1.0_rp*(nmin+lb+2)) * phi(nmin+1,lb+1)
            psi(nmin,lb) = fc * pp
        end do

        ! (n,2) can be non zero only if there are states with l=3
        ! (n,2) - already zero
     
        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = -2, 0
        ! nmax odd do l = -1, 1
        i = lval(nmax)
        do lb = -i, mod(nmax,2), 2
            pp = -sgn_pge(lb) * sqrt(1.0_rp*(nmax-lb)) * phi(nmax-1,lb+1)
            psi(nmax,lb) = fc * pp
        end do

        do i = nmin + 1, nmax - 1
            do lb = -lval(i), mod(i,2), 2
                pp = sqrt(1.0_rp*(i+lb+2)) * phi(i+1,lb+1) &
                    & - sqrt(1.0_rp*(i-lb)) * phi(i-1,lb+1)
                psi(i,lb) = fc * sgn_pge(lb) * pp
            end do
        end do

    end subroutine restricted_operator_Qm


    ! coordinate operator Q+^2 = rho^2 * exp(2*i*theta)
    ! if r0 is given, then acting by operator r+^2 = (r0 * Q+)^2
    !  (r+ in bohrs)
    subroutine operator_Qp2(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)

        if (n == 1) return 
        if (n == 2) then
            psi(1,1) = r2 * 2.0_rp * phi(1,-1)
            return
        end if
        if (n == 3) then
            psi(0,0) = r2 * sqrt2 * phi(2,-2)
            psi(1,1) = r2 * 2.0_rp * phi(1,-1)
            pp = -2.0_rp * phi(2,0) + phi(0,0)
            psi(2,2) = sqrt2 * r2 * pp
            psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,-2)
            return
        end if
        if (n == 4) then
            psi(0,0) = r2 * sqrt2 * phi(2,-2)
            pp = -sqrt2 * phi(3,-1) + 2.0_rp * phi(1,-1)
            psi(1,1) = r2 * pp
            pp = -2.0_rp * phi(2,0) + phi(0,0)
            psi(2,2) = sqrt2 * r2 * pp
            psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,-2)
            pp = 4.0_rp * phi(3,-1) - sqrt2 * phi(1,-1)
            psi(3,1) = r2 * pp
            return
        end if

        fc = r2 * 0.5_rp

        ! possible values of l = -2, -1, 0, 1, 2
        ! (0,0)
        psi(0,0) = r2 * sqrt2 * phi(2,-2)
        ! results for l=-1, -2 have to be zero, because
        !  we constrain ourselves to |l|<=2, so for nonzero results
        !  with l=-1 and -2 we need states with l=-3 and -4, respectively
        ! (n,-2) - already zero
        ! (n,-1) - already zero

        ! (1,1)
        pp = -sqrt2 * phi(3,-1) + 2.0_rp * phi(1,-1)
        psi(1,1) = r2 * pp
        ! (2,0)
        pp = sqrt(6.0_rp) * phi(4,-2) - 2.0_rp * sqrt2 * phi(2,-2)
        psi(2,0) = r2 * pp
        ! (2,2)
        pp = phi(4,0) - 2.0_rp * phi(2,0) + phi(0,0)
        psi(2,2) = r2 * sqrt2 * pp

        ! (nmax-1,lb)
        ! nmax - 1 = n - 2
        ! nmax - 1 even do l = 0, 2
        ! nmax - 1 odd do l = 1
        i = lval(n-2)
        do lb = mod(n-2,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(n-2+lb)*(n-2-lb+2)) * phi(n-2,lb-2) &
                & + sqrt(1.0_rp*(n-2+lb)*(n-2+lb+2)) * phi(n-4,lb-2)
            psi(n-2,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = 0, 2
        ! nmax odd do l = 1
        i = lval(n-1)
        do lb = mod(n-1,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(n-1+lb)*(n-1-lb+2)) * phi(n-1,lb-2) &
                & + sqrt(1.0_rp*(n-1+lb)*(n-1+lb+2)) * phi(n-3,lb-2)
            psi(n-1,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

        do i = 3, n - 3
            do lb = mod(i,2), lval(i), 2
                pp = sqrt(1.0_rp*(i-lb+2)*(i-lb+4)) * phi(i+2,lb-2) &
                    & -2.0_rp * sqrt(1.0_rp*(i+lb)*(i-lb+2)) * phi(i,lb-2) &
                    & + sqrt(1.0_rp*(i+lb)*(i+lb-2)) * phi(i-2,lb-2)
                psi(i,lb) = fc * sgn_pge(lb-2) * sgn_pge(lb-1) * pp
            end do
        end do

    end subroutine operator_Qp2

    ! coordinate operator Q+^2 = rho^2 * exp(2*i*theta) acting on 
    !  states with n in (nmin,...,nmax)
    ! if r0 is given, then acting by operator r+^2 = (r0 * Q+)^2
    !  (r+ in bohrs)
    subroutine restricted_operator_Qp2(nmin, phi, psi, r0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:,-2:)
        complex(rp), intent(out) :: psi(nmin:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i, nmax

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)
        nmax = nmin + n - 1

       ! if (n == 1) return 
       ! if (n == 2) then
       !     psi(1,1) = r2 * 2.0_rp * phi(1,-1)
       !     return
       ! end if
       ! if (n == 3) then
       !     psi(0,0) = r2 * sqrt2 * phi(2,-2)
       !     psi(1,1) = r2 * 2.0_rp * phi(1,-1)
       !     pp = -2.0_rp * phi(2,0) + phi(0,0)
       !     psi(2,2) = sqrt2 * r2 * pp
       !     psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,-2)
       !     return
       ! end if
       ! if (n == 4) then
       !     psi(0,0) = r2 * sqrt2 * phi(2,-2)
       !     pp = -sqrt2 * phi(3,-1) + 2.0_rp * phi(1,-1)
       !     psi(1,1) = r2 * pp
       !     pp = -2.0_rp * phi(2,0) + phi(0,0)
       !     psi(2,2) = sqrt2 * r2 * pp
       !     psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,-2)
       !     pp = 4.0_rp * phi(3,-1) - sqrt2 * phi(1,-1)
       !     psi(3,1) = r2 * pp
       !     return
       ! end if

        fc = r2 * 0.5_rp

        ! possible values of l = -2, -1, 0, 1, 2
        ! (nmin,lb)
        ! nmin even do l = 0, 2
        ! nmin odd do l = 1
        i = lval(nmin)
        do lb = mod(nmin,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmin+lb)*(nmin-lb+2)) * phi(nmin, lb-2) &
                & + sqrt(1.0_rp*(nmin-lb+2)*(nmin-lb+4)) * phi(nmin+2,lb-2)
            psi(nmin,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

        ! (nmin+1,lb)
        ! nmin+1 even do l = 0, 2
        ! nmin+1 odd do l = 1
        i = lval(nmin+1)
        do lb = mod(nmin+1,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmin+1+lb)*(nmin+1-lb+2)) * phi(nmin+1, lb-2) &
                & + sqrt(1.0_rp*(nmin+1-lb+2)*(nmin+1-lb+4)) * phi(nmin+1+2,lb-2)
            psi(nmin+1,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

      !  ! (0,0)
      !  psi(0,0) = r2 * sqrt2 * phi(2,-2)
      !  ! results for l=-1, -2 have to be zero, because
      !  !  we constrain ourselves to |l|<=2, so for nonzero results
      !  !  with l=-1 and -2 we need states with l=-3 and -4, respectively
      !  ! (n,-2) - already zero
      !  ! (n,-1) - already zero

      !  ! (1,1)
      !  pp = -sqrt2 * phi(3,-1) + 2.0_rp * phi(1,-1)
      !  psi(1,1) = r2 * pp
      !  ! (2,0)
      !  pp = sqrt(6.0_rp) * phi(4,-2) - 2.0_rp * sqrt2 * phi(2,-2)
      !  psi(2,0) = r2 * pp
      !  ! (2,2)
      !  pp = phi(4,0) - 2.0_rp * phi(2,0) + phi(0,0)
      !  psi(2,2) = r2 * sqrt2 * pp

        ! (nmax-1,lb)
        ! nmax - 1 even do l = 0, 2
        ! nmax - 1 odd do l = 1
        i = lval(nmax-1)
        do lb = mod(nmax-1,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmax-1+lb)*(nmax-1-lb+2)) * phi(nmax-1,lb-2) &
                & + sqrt(1.0_rp*(nmax-1+lb)*(nmax-1+lb+2)) * phi(nmax-3,lb-2)
            psi(nmax-1,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

        ! (nmax,lb)
        ! nmax even do l = 0, 2
        ! nmax odd do l = 1
        i = lval(nmax)
        do lb = mod(nmax,2), i, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmax+lb)*(nmax-lb+2)) * phi(nmax,lb-2) &
                & + sqrt(1.0_rp*(nmax+lb)*(nmax+lb+2)) * phi(nmax-2,lb-2)
            psi(nmax,lb) = sgn_pge(lb-2) * sgn_pge(lb-1) * fc * pp
        end do

        do i = nmin + 2, nmax - 2
            do lb = mod(i,2), lval(i), 2
                pp = sqrt(1.0_rp*(i-lb+2)*(i-lb+4)) * phi(i+2,lb-2) &
                    & -2.0_rp * sqrt(1.0_rp*(i+lb)*(i-lb+2)) * phi(i,lb-2) &
                    & + sqrt(1.0_rp*(i+lb)*(i+lb-2)) * phi(i-2,lb-2)
                psi(i,lb) = fc * sgn_pge(lb-2) * sgn_pge(lb-1) * pp
            end do
        end do

    end subroutine restricted_operator_Qp2

    ! coordinate operator Q-^2 = rho^2 * exp(-2*i*theta)
    ! if r0 is given, then acting by operator r-^2 = (r0 * Q-)^2
    !  (r- in bohrs)
    subroutine operator_Qm2(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)

        if (n == 1) return 
        if (n == 2) then
            psi(1,-1) = r2 * 2.0_rp * phi(1,1)
            return
        end if
        if (n == 3) then
            psi(0,0) = r2 * sqrt2 * phi(2,2)
            psi(1,-1) = r2 * 2.0_rp * phi(1,1)
            pp = -2.0_rp * phi(2,0) + phi(0,0)
            psi(2,-2) = sqrt2 * r2 * pp
            psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,2)
            return
        end if
        if (n == 4) then
            psi(0,0) = r2 * sqrt2 * phi(2,2)
            pp = -sqrt2 * phi(3,1) + 2.0_rp * phi(1,1)
            psi(1,-1) = r2 * pp
            pp = -2.0_rp * phi(2,0) + phi(0,0)
            psi(2,-2) = sqrt2 * r2 * pp
            psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,2)
            pp = 4.0_rp * phi(3,1) - sqrt2 * phi(1,1)
            psi(3,-1) = r2 * pp
            return
        end if

        fc = r2 * 0.5_rp

        ! possible values of l = -2, -1, 0, 1, 2
        ! (0,0)
        psi(0,0) = r2 * sqrt2 * phi(2,2)
        ! results for l=1, 2 have to be zero, because
        !  we constrain ourselves to |l|<=2, so for nonzero results
        !  with l=1 and 2 we need states with l=3 and 4, respectively
        ! (n,2) - already zero
        ! (n,1) - already zero

        ! (1,-1)
        pp = -sqrt2 * phi(3,1) + 2.0_rp * phi(1,1)
        psi(1,-1) = r2 * pp
        ! (2,0)
        pp = sqrt(6.0_rp) * phi(4,2) - 2.0_rp * sqrt2 * phi(2,2)
        psi(2,0) = r2 * pp
        ! (2,-2)
        pp = phi(4,0) - 2.0_rp * phi(2,0) + phi(0,0)
        psi(2,-2) = r2 * sqrt2 * pp

        ! (nmax-1,lb)
        ! nmax = n - 2
        ! nmax - 1 even do l = -2, 0
        ! nmax -1 odd do l = -1
        i = lval(n-2)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(n-2-lb)*(n-2+lb+2)) * phi(n-2,lb+2) &
                & + sqrt(1.0_rp*(n-2-lb)*(n-2-lb-2)) * phi(n-4,lb+2)
            psi(n-2,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = -2, 0
        ! nmax odd do l = -1
        i = lval(n-1)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(n-1-lb)*(n-1+lb+2)) * phi(n-1,lb+2) &
                & + sqrt(1.0_rp*(n-1-lb)*(n-1-lb-2)) * phi(n-3,lb+2)
            psi(n-1,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        do i = 3, n - 3
            do lb = -lval(i), 0, 2
                pp = sqrt(1.0_rp*(i+lb+2)*(i+lb+4)) * phi(i+2,lb+2) &
                    & -2.0_rp * sqrt(1.0_rp*(i-lb)*(i+lb+2)) * phi(i,lb+2) &
                    & + sqrt(1.0_rp*(i-lb)*(i-lb-2)) * phi(i-2,lb+2)
                psi(i,lb) = fc * sgn_pg(lb+2) * sgn_pg(lb+1) * pp
            end do
        end do

    end subroutine operator_Qm2

    ! coordinate operator Q-^2 = rho^2 * exp(-2*i*theta) acting on 
    !  states with n in (nmin,...,nmax)
    ! if r0 is given, then acting by operator r-^2 = (r0 * Q-)^2
    !  (r- in bohrs)
    subroutine restricted_operator_Qm2(nmin, phi, psi, r0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:,-2:)
        complex(rp), intent(out) :: psi(nmin:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i, nmax

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if

        psi = (0.0_rp, 0.0_rp)
        n = size(phi,1)
        nmax = nmin + n - 1

        if (n == 1) return 
       ! if (n == 2) then
       !     psi(1,-1) = r2 * 2.0_rp * phi(1,1)
       !     return
       ! end if
       ! if (n == 3) then
       !     psi(0,0) = r2 * sqrt2 * phi(2,2)
       !     psi(1,-1) = r2 * 2.0_rp * phi(1,1)
       !     pp = -2.0_rp * phi(2,0) + phi(0,0)
       !     psi(2,-2) = sqrt2 * r2 * pp
       !     psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,2)
       !     return
       ! end if
       ! if (n == 4) then
       !     psi(0,0) = r2 * sqrt2 * phi(2,2)
       !     pp = -sqrt2 * phi(3,1) + 2.0_rp * phi(1,1)
       !     psi(1,-1) = r2 * pp
       !     pp = -2.0_rp * phi(2,0) + phi(0,0)
       !     psi(2,-2) = sqrt2 * r2 * pp
       !     psi(2,0) = -2.0_rp * sqrt2 * r2 * phi(2,2)
       !     pp = 4.0_rp * phi(3,1) - sqrt2 * phi(1,1)
       !     psi(3,-1) = r2 * pp
       !     return
       ! end if

        fc = r2 * 0.5_rp

        ! possible values of l = -2, -1, 0, 1, 2
     !   ! (0,0)
     !   psi(0,0) = r2 * sqrt2 * phi(2,2)
     !   ! results for l=1, 2 have to be zero, because
     !   !  we constrain ourselves to |l|<=2, so for nonzero results
     !   !  with l=1 and 2 we need states with l=3 and 4, respectively
     !   ! (n,2) - already zero
     !   ! (n,1) - already zero

     !   ! (1,-1)
     !   pp = -sqrt2 * phi(3,1) + 2.0_rp * phi(1,1)
     !   psi(1,-1) = r2 * pp
     !   ! (2,0)
     !   pp = sqrt(6.0_rp) * phi(4,2) - 2.0_rp * sqrt2 * phi(2,2)
     !   psi(2,0) = r2 * pp
     !   ! (2,-2)
     !   pp = phi(4,0) - 2.0_rp * phi(2,0) + phi(0,0)
     !   psi(2,-2) = r2 * sqrt2 * pp

        ! (nmin, lb)
        i = lval(nmin)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmin-lb)*(nmin+lb+2)) * phi(nmin,lb+2) &
                & + sqrt(1.0_rp*(nmin+lb+2)*(nmin+lb+4)) * phi(nmin+2,lb+2)
            psi(nmin,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        ! (nmin+1, lb)
        i = lval(nmin+1)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmin+1-lb)*(nmin+1+lb+2)) * phi(nmin+1,lb+2) &
                & + sqrt(1.0_rp*(nmin+1+lb+2)*(nmin+1+lb+4)) * phi(nmin+1+2,lb+2)
            psi(nmin+1,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        ! (nmax-1,lb)
        ! nmax = n - 2
        ! nmax - 1 even do l = -2, 0
        ! nmax -1 odd do l = -1
        i = lval(nmax-1)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmax-1-lb)*(nmax-1+lb+2)) * phi(nmax-1,lb+2) &
                & + sqrt(1.0_rp*(nmax-1-lb)*(nmax-1-lb-2)) * phi(nmax-3,lb+2)
            psi(nmax-1,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        ! (nmax,lb)
        ! nmax = n - 1
        ! nmax even do l = -2, 0
        ! nmax odd do l = -1
        i = lval(nmax)
        do lb = -i, 0, 2
            pp = -2.0_rp * sqrt(1.0_rp*(nmax-lb)*(nmax+lb+2)) * phi(nmax,lb+2) &
                & + sqrt(1.0_rp*(nmax-lb)*(nmax-lb-2)) * phi(nmax-2,lb+2)
            psi(nmax,lb) = sgn_pg(lb+2) * sgn_pg(lb+1) * fc * pp
        end do

        do i = nmin + 2, nmax - 2
            do lb = -lval(i), 0, 2
                pp = sqrt(1.0_rp*(i+lb+2)*(i+lb+4)) * phi(i+2,lb+2) &
                    & -2.0_rp * sqrt(1.0_rp*(i-lb)*(i+lb+2)) * phi(i,lb+2) &
                    & + sqrt(1.0_rp*(i-lb)*(i-lb-2)) * phi(i-2,lb+2)
                psi(i,lb) = fc * sgn_pg(lb+2) * sgn_pg(lb+1) * pp
            end do
        end do

    end subroutine restricted_operator_Qm2

    ! coordinate operator rho^2 = Q+Q- = Q-Q+
    ! if r0 is given, then acting by operator r^2 = r0^2 * rho^2
    !  (r in bohrs)
    subroutine operator_rho2(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i, l2

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if
 
        psi = (0.0_rp, 0.0_rp)

        n = size(phi,1)

        if (n == 1) then
            psi(0,0) = r2 * phi(0,0)
            return
        end if
        if (n == 2) then
            psi(0,0) = r2 * phi(0,0)
            psi(1,1) = r2 * 2.0_rp * phi(1,1)
            psi(1,-1) = r2 * 2.0_rp * phi(1,-1)
            return
        end if
        if (n == 3) then
            psi(0,0) = r2 * phi(0,0)
            psi(1,1) = r2 * 2.0_rp * phi(1,1)
            psi(1,-1) = r2 * 2.0_rp * phi(1,-1)
            pp = 3.0_rp * phi(2,0) - phi(0,0)
            psi(2,0) = r2 * pp
            psi(2,2) = r2 * 3.0_rp * phi(2,2)
            psi(2,-2) = r2 * 3.0_rp * phi(2,-2)
            return
        end if

        fc = r2 * 0.5_rp

        ! (0,0)
        pp = phi(0,0) - phi(2,0)
        psi(0,0) = r2 * pp
        ! (1,l)
        pp = 2.0_rp * phi(1,-1) - sqrt2 * phi(3,-1)
        psi(1,-1) = r2 * pp
        pp = 2.0_rp * phi(1,1) - sqrt2 * phi(3,1)
        psi(1,1) = r2 * pp

        do lb = -2, 2
            l2 = lb * lb
            do i = 2 + mod(abs(lb),2), n - 3, 2
                pp = 2.0_rp * (i+1) * phi(i,lb) &
                    & - sqrt(1.0_rp*((i+2)*(i+2)-l2)) * phi(i+2,lb) &
                    & - sqrt(1.0_rp*(i*i-l2)) * phi(i-2,lb)
                psi(i,lb) = fc * pp
            end do
        end do

        ! (n-2,l)
        i = lval(n-2)
        do lb = -i, i, 2
            pp = 2.0_rp * (n-1) * phi(n-2,lb) &
                & - sqrt(1.0_rp*((n-2)*(n-2)-lb*lb)) * phi(n-4,lb)
            psi(n-2,lb) = fc * pp
        end do
        ! (n-1,l)
        i = lval(n-1)
        do lb = -i, i, 2
            pp = 2.0_rp * n * phi(n-1,lb) &
                & - sqrt(1.0_rp*((n-1)*(n-1)-lb*lb)) * phi(n-3,lb)
            psi(n-1,lb) = fc * pp
        end do

    end subroutine operator_rho2

    ! coordinate operator rho^2 = Q+Q- = Q-Q+ acting on 
    !  states with n in (nmin,...,nmax)
    ! if r0 is given, then acting by operator r^2 = r0^2 * rho^2
    !  (r in bohrs)
    subroutine restricted_operator_rho2(nmin, phi, psi, r0)
        integer, intent(in) :: nmin
        complex(rp), intent(in) :: phi(nmin:,-2:)
        complex(rp), intent(out) :: psi(nmin:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2
        integer :: n, lb, i, l2, nmax

        if (present(r0)) then
            r2 = r0 * r0
        else
            r2 = 1.0_rp
        end if
 
        psi = (0.0_rp, 0.0_rp)

        n = size(phi,1)
        nmax = nmin + n - 1

     !   if (n == 1) then
     !       psi(0,0) = r2 * phi(0,0)
     !       return
     !   end if
     !   if (n == 2) then
     !       psi(0,0) = r2 * phi(0,0)
     !       psi(1,1) = r2 * 2.0_rp * phi(1,1)
     !       psi(1,-1) = r2 * 2.0_rp * phi(1,-1)
     !       return
     !   end if
     !   if (n == 3) then
     !       psi(0,0) = r2 * phi(0,0)
     !       psi(1,1) = r2 * 2.0_rp * phi(1,1)
     !       psi(1,-1) = r2 * 2.0_rp * phi(1,-1)
     !       pp = 3.0_rp * phi(2,0) - phi(0,0)
     !       psi(2,0) = r2 * pp
     !       psi(2,2) = r2 * 3.0_rp * phi(2,2)
     !       psi(2,-2) = r2 * 3.0_rp * phi(2,-2)
     !       return
     !   end if

        fc = r2 * 0.5_rp

        ! (nmin, l)
        i = lval(nmin)
        do lb = -i, i, 2
            pp = 2.0_rp * (nmin + 1) * phi(nmin,lb) &
                & - sqrt(1.0_rp*(nmin+2)*(nmin+2)-lb*lb) * phi(nmin+2,lb)
            psi(nmin,lb) = fc * pp
        end do
            
        ! (nmin+1, l)
        i = lval(nmin+1)
        do lb = -i, i, 2
            pp = 2.0_rp * (nmin+1 + 1) * phi(nmin+1,lb) &
                & - sqrt(1.0_rp*(nmin+1+2)*(nmin+1+2)-lb*lb) * phi(nmin+1+2,lb)
            psi(nmin+1,lb) = fc * pp
        end do

      !  ! (0,0)
      !  pp = phi(0,0) - phi(2,0)
      !  psi(0,0) = r2 * pp
      !  ! (1,l)
      !  pp = 2.0_rp * phi(1,-1) - sqrt2 * phi(3,-1)
      !  psi(1,-1) = r2 * pp
      !  pp = 2.0_rp * phi(1,1) - sqrt2 * phi(3,1)
      !  psi(1,1) = r2 * pp

        do lb = -2, 2
            l2 = lb * lb
            do i = nmin + 2 + mod(abs(lb + mod(nmin, 2)), 2), nmax - 2, 2
                pp = 2.0_rp * (i+1) * phi(i,lb) &
                    & - sqrt(1.0_rp*((i+2)*(i+2)-l2)) * phi(i+2,lb) &
                    & - sqrt(1.0_rp*(i*i-l2)) * phi(i-2,lb)
                psi(i,lb) = fc * pp
            end do
        end do

        ! (n-2,l)
        i = lval(nmax-1)
        do lb = -i, i, 2
            pp = 2.0_rp * nmax * phi(nmax-1,lb) &
                & - sqrt(1.0_rp*((nmax-1)*(nmax-1)-lb*lb)) * phi(nmax-3,lb)
            psi(nmax-1,lb) = fc * pp
        end do
        ! (n-1,l)
        i = lval(nmax)
        do lb = -i, i, 2
            pp = 2.0_rp * (nmax + 1)  * phi(nmax,lb) &
                & - sqrt(1.0_rp*(nmax*nmax-lb*lb)) * phi(nmax-2,lb)
            psi(nmax,lb) = fc * pp
        end do

    end subroutine restricted_operator_rho2


    ! coordinate operator rho^4 = (Q+Q-)^2 = (Q-Q+)^2
    ! if r0 is given, then acting by operator r^4 = r0^4 * rho^4
    !  (r in bohrs)
    subroutine operator_rho4(phi, psi, r0)
        complex(rp), intent(in) :: phi(0:,-2:)
        complex(rp), intent(out) :: psi(0:,-2:)
        real(rp), optional, intent(in) :: r0
        complex(rp) :: pp
        real(rp) :: fc, r2, r4
        integer :: n, lb, i, l2

        psi = (0.0_rp, 0.0_rp)

        fc = 0.25_rp
        n = size(phi,1)

        ! (0,0)
        psi(0,0) = 2.0_rp * phi(0,0) - 4.0_rp * phi(2,0) + 2.0_rp * phi(4,0)
        ! (1,l)
        do lb = -1, 1, 2
            psi(1,lb) = 6.0_rp * phi(1,lb) - 6.0_rp * sqrt2 * phi(3,lb) &
                & + sqrt(12.0_rp) * phi(5,lb)
        end do
        ! (2,l)
        do lb = -2, 2, 2
            l2 = lb * lb
            psi(2,lb) = 0.5_rp * (28-l2) * phi(2,lb) &
                & - 4.0_rp * sqrt(16.0_rp-l2) * phi(4,lb) &
                & + fc * sqrt(16.0_rp-l2) * sqrt(36.0_rp-l2) * phi(6,lb)
        end do
        psi(2,0) = psi(2,0) - 4.0_rp * phi(0,0)

        ! (3,l)
        do lb = -1, 1, 2
            psi(3,lb) = 24.0_rp * phi(3,lb) - 6.0_rp * sqrt2 * phi(1,lb) &
                & - 10.0_rp * sqrt(6.0_rp) * phi(5,lb) &
                & + 2.0_rp * sqrt(18.0_rp) * phi(7,lb)
        end do

        do lb = -2, 2
            l2 = lb * lb
            do i = 4 + mod(abs(lb),2), n - 5, 2
                pp = 2.0_rp * (3.0_rp*i*i+6*i+4-l2) * phi(i,lb) &
                    & - 4.0_rp*i*sqrt(1.0_rp*(i*i-l2)) * phi(i-2,lb) &
                    & -4.0_rp*(i+2)*sqrt(1.0_rp*((i+2)*(i+2)-l2))*phi(i+2,lb) &
                    & + sqrt(1.0_rp*(i*i-l2)*((i-2)*(i-2)-l2)) * phi(i-4,lb) &
                    & + sqrt(1.0_rp*((i+2)*(i+2)-l2)*((i+4)*(i+4)-l2)) * phi(i+4,lb)
                psi(i,lb) = fc * pp
            end do
        end do

        ! (n-4,l)
        i = lval(n-4)
        do lb = -i, i, 2
            l2 = lb * lb
            pp = 2.0_rp * (3.0_rp*(n-4)*(n-4)+6*(n-4)+4-l2) * phi(n-4,lb) &
                & -4.0_rp * (n-4)*sqrt(1.0_rp*((n-4)*(n-4)-l2)) * phi(n-6,lb) &
                & + sqrt(1.0_rp*((n-4)*(n-4)-l2)*((n-6)*(n-6)-l2))*phi(n-8,lb)&
                & -4.0_rp * (n-2) * sqrt(1.0_rp*((n-2)*(n-2)-l2)) * phi(n-2,lb)
            psi(n-3,lb) = fc * pp
        end do


        ! (n-3,l)
        i = lval(n-3)
        do lb = -i, i, 2
            l2 = lb * lb
            pp = 2.0_rp * (3.0_rp*(n-3)*(n-3)+6*(n-3)+4-l2) * phi(n-3,lb) &
                & -4.0_rp * (n-3)*sqrt(1.0_rp*((n-3)*(n-3)-l2)) * phi(n-5,lb) &
                & + sqrt(1.0_rp*((n-3)*(n-3)-l2)*((n-5)*(n-5)-l2))*phi(n-7,lb)&
                & -4.0_rp * (n-1) * sqrt(1.0_rp*((n-1)*(n-1)-l2)) * phi(n-1,lb)
            psi(n-3,lb) = fc * pp
        end do

        ! (n-2,l)
        i = lval(n-2)
        do lb = -i, i, 2
            l2 = lb * lb
            pp = 2.0_rp * (3.0_rp*(n-2)*(n-2)+6*(n-2)+4-l2) * phi(n-2,lb) &
                & -4.0_rp * (n-2)*sqrt(1.0_rp*((n-2)*(n-2)-l2)) * phi(n-4,lb) &
                & + sqrt(1.0_rp*((n-2)*(n-2)-l2)*((n-4)*(n-4)-l2)) *phi(n-6,lb)
            psi(n-2,lb) = fc * pp
        end do

        ! (n-1,l)
        i = lval(n-1)
        do lb = -i, i, 2
            l2 = lb * lb
            pp = 2.0_rp * (3.0_rp*(n-1)*(n-1)+6*(n-1)+4-l2) * phi(n-1,lb) &
                & -4.0_rp * (n-1)*sqrt(1.0_rp*((n-1)*(n-1)-l2)) * phi(n-3,lb) &
                & + sqrt(1.0_rp*((n-1)*(n-1)-l2)*((n-3)*(n-3)-l2)) *phi(n-5,lb)
            psi(n-1,lb) = fc * pp
        end do

        if (present(r0)) then
            r2 = r0 * r0
            r4 = r2 * r2
            psi = r4 * psi
        end if

    end subroutine operator_rho4
    ! #########################################################################

end module lho_operators

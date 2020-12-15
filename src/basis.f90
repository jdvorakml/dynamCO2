module basis

    ! =========================================================================
    ! Basis
    ! =========================================================================

    use envir
    use lho
    use lho_operators, only: lval
    implicit none

 !   ! -------------------------------------------------------------------------
 !   ! Basis size - move to hamiltonian module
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

    ! derived type for basis reduction
    type TBasisMask
        logical :: use_mask = .true.
        ! logical mask mask(0:ns-1, 0:nt-1, 0:nb-1)
        ! if mask(is,it,ib) = True, then use the state (is,it.ib) in 
        !  calculations
        logical, allocatable :: mask(:,:,:) ! bounds (0:ns-1, 0:nt-1, 0:nb-1)
        ! number of asym states for bending state ib
        integer, allocatable :: nt_for_ib(:) ! bounds (0:nb-1)
        ! number of sym states for asym state it and bending state ib
        integer, allocatable :: ns_for_it_ib(:,:) ! bounds (0:nt-1, 0:nb-1)
        ! number of sym states for bending state ib
        integer, allocatable :: ns_for_ib(:) ! bounds (0:nb-1)
        ! number of asym states for sym state is and bending state ib
        integer, allocatable :: nt_for_is_ib(:,:) ! bounds (0:ns-1, 0:nb-1)
        ! number of sym states for asym state it
        integer, allocatable :: ns_for_it(:) ! bounds (0:nt-1)
        ! number of bending states for sym state is and asym state it
        integer, allocatable :: nb_for_is_it(:,:) ! bounds (0:ns-1, 0:nt-1)

        ! cycle optimization
        ! type(TBasisMask) :: basis
        ! do ib = 0, nb - 1        do ib = 0, nb - 1
        !  do it = 0, nt - 1   =>   do it = 0, basis%nt_for_ib(ib) - 1
        !   do is = 0, ns - 1        do is = 0, basis%ns_for_it_ib(it, ib) - 1
        !
        ! do ib = 0, nb - 1        do ib = 0, nb - 1
        !  do is = 0, ns - 1   =>   do is = 0, basis%ns_for_ib(ib) - 1
        !   do it = 0, nt - 1        do it = 0, basis%nt_for_is_ib(is, ib) - 1
        !
        ! do it = 0, nt - 1        do it = 0, nt - 1
        !  do is = 0, ns - 1   =>   do is = 0, basis%ns_for_it(it) - 1
        !   do ib = 0, nb - 1        do it = 0, basis%nb_for_is_it(is, it) - 1

        contains
            final :: destructor_TBasisMask

    end type TBasisMask


    contains

    ! initiate basis reduction
    subroutine init_basis_reduction(ns, nt, nb, basis_mask)
        integer, intent(in) :: ns, nt, nb
        type(TBasisMask), intent(out) :: basis_mask
        real(rp) :: hlp
        integer :: is, it, ib, n 

        print '(A)', 'init_basis_reduction: calculating basis mask...'
        allocate(basis_mask%mask(0:ns-1, 0:nt-1, 0:nb-1))
        allocate(basis_mask%nt_for_ib(0:nb-1))
        allocate(basis_mask%ns_for_it_ib(0:nt-1, 0:nb-1))
        allocate(basis_mask%ns_for_ib(0:nb-1))
        allocate(basis_mask%nt_for_is_ib(0:ns-1, 0:nb-1))
        allocate(basis_mask%ns_for_it(0:nt-1))
        allocate(basis_mask%nb_for_is_it(0:ns-1, 0:nt-1))

        basis_mask%mask = .false.

        ! calculate which states should be used
        ! plane equation
        ! is = -(ns - 1) / (nt - 1) * it - (ns - 1) / (nb - 1) * ib + ns - 1
        ! if nt == 1, then is = - (ns - 1) / (nb - 1) * ib + ns - 1
        ! if nb == 1, then is = - (ns - 1) / (nt - 1) * it + ns - 1
        if (nt == 1 .and. nb == 1) then
            do is = 0, ns - 1
                basis_mask%mask(is, 0, 0) = .true.
            end do

        else if (nt == 1) then
            do ib = 0, nb - 1
                do is = 0, ns - 1
                    hlp = -(ns - 1.0_rp) / (nb - 1) * ib + ns - 1
                    if (is < ceiling(hlp)) basis_mask%mask(is, 0, ib) = .true.
                end do
            end do

        else if (nb == 1) then
            do it = 0, nt - 1
                do is = 0, ns - 1
                    hlp = -(ns - 1.0_rp) / (nt - 1) * it + ns - 1
                    if (is < ceiling(hlp)) basis_mask%mask(is, it, 0) = .true.
                end do
            end do

        else
            n = 0
            do ib = 0, nb - 1
                do it = 0, nt - 1
                     hlp = -(ns - 1.0_rp) / (nt - 1) * it &
                        & - (ns - 1.0_rp) / (nb - 1) * ib + ns - 1
                     do is = 0, ns - 1
                        !if (is <= hlp) basis_mask%mask(is, it, ib) = .true.
                        if (is < ceiling(hlp)) then 
                            basis_mask%mask(is, it, ib) = .true.
                            n = n + 1
                        end if

                    end do
                end do
            end do
        end if

        ! calculate number of states for fixed index/indices
        is = 0
        do ib = 0, nb - 1
            n = 0
            do it = 0, nt - 1
                if (basis_mask%mask(is, it, ib)) n = n + 1
            end do
            basis_mask%nt_for_ib(ib) = n
        end do

        do ib = 0, nb - 1
            do it = 0, nt - 1
                n = 0
                do is = 0, ns - 1
                    if (basis_mask%mask(is, it, ib)) n = n + 1
                end do
                basis_mask%ns_for_it_ib(it, ib) = n
            end do
        end do


        it = 0
        do ib = 0, nb - 1
            n = 0
            do is = 0, ns - 1
                if (basis_mask%mask(is, it, ib)) n = n + 1
            end do
            basis_mask%ns_for_ib(ib) = n
        end do

        do ib = 0, nb - 1
            do is = 0, ns - 1
                n = 0
                do it = 0, nt - 1
                    if (basis_mask%mask(is, it, ib)) n = n + 1
                end do
                basis_mask%nt_for_is_ib(is, ib) = n
            end do
        end do

        ib = 0
        do it = 0, nt - 1
            n = 0
            do is = 0, ns - 1
                if (basis_mask%mask(is, it, ib)) n = n + 1
            end do
            basis_mask%ns_for_it(it) = n
        end do

        do it = 0, nt - 1
            do is = 0, ns - 1
                n = 0
                do ib = 0, nb - 1
                    if (basis_mask%mask(is, it, ib)) n = n + 1
                end do
                basis_mask%nb_for_is_it(is, it) = n
            end do
        end do

    end subroutine init_basis_reduction


    subroutine destructor_TBasisMask(self)
        type(TBasisMask), intent(inout) :: self

        if (allocated(self%mask)) deallocate(self%mask)
        if (allocated(self%nt_for_ib)) deallocate(self%nt_for_ib)
        if (allocated(self%ns_for_it_ib)) deallocate(self%ns_for_it_ib)
        if (allocated(self%ns_for_ib)) deallocate(self%ns_for_ib)
        if (allocated(self%nt_for_is_ib)) deallocate(self%nt_for_is_ib)
        if (allocated(self%ns_for_it)) deallocate(self%ns_for_it)
        if (allocated(self%nb_for_is_it)) deallocate(self%nb_for_is_it)

    end subroutine destructor_TBasisMask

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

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

    interface add_multiple_of_psi1_to_psi2
        module procedure :: add_multiple_of_psi1_to_psi2_real, &
            & add_multiple_of_psi1_to_psi2_cmplx
    end interface add_multiple_of_psi1_to_psi2

    interface restricted_add_multiple_of_psi1_to_psi2
        module procedure :: restricted_add_multiple_of_psi1_to_psi2_real, &
            & restricted_add_multiple_of_psi1_to_psi2_cmplx
    end interface restricted_add_multiple_of_psi1_to_psi2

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

    ! compute vib2(:,:,:,:) = vib2(:,:,:,:) + vib1(:,:,:,:) in optimized
    !  way, where vib1, vib2 are vibrational functions
    ! optimization - sum only over physical states in bending space (if nb = 0,
    !  then lb = 0+ if nb odd, then lb = -1, 1; if nb even > 0, then 
    !  lb = -2, 0, 2)
    ! in addition if basis_mask is used, then sum only over reduced basis 
    subroutine add_vib1_to_vib2(vib1, vib2, basis_mask)
        complex(rp), intent(in) :: vib1(0:, 0:, 0:, -2:)
        complex(rp), intent(inout) :: vib2(0:, 0:, 0:, -2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j
        logical :: use_mask

        ns = size(vib2, 1)
        nt = size(vib2, 2)
        nb = size(vib2, 3)

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, basis_mask%nt_for_ib(ib) - 1
                        do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                            vib2(is, it, ib, lb) = vib2(is, it, ib, lb) &
                                & + vib1(is, it, ib, lb)
                        end do
                    end do
                end do
            end do

        else
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            vib2(is, it, ib, lb) = vib2(is, it, ib, lb) &
                                & + vib1(is, it, ib, lb)
                        end do
                    end do
                end do
            end do
        end if

    end subroutine add_vib1_to_vib2


    subroutine restricted_add_vib1_to_vib2(nbmin, vib1, vib2, basis_mask)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: vib1(0:, 0:, nbmin:, -2:)
        complex(rp), intent(inout) :: vib2(0:, 0:, nbmin:, -2:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, nbmax
        logical :: use_mask

        ns = size(vib2, 1)
        nt = size(vib2, 2)
        nb = size(vib2, 3)
        nbmax = nbmin + nb - 1

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, basis_mask%nt_for_ib(ib) - 1
                        do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                            vib2(is, it, ib, lb) = vib2(is, it, ib, lb) &
                                & + vib1(is, it, ib, lb)
                        end do
                    end do
                end do
            end do

        else
            do ib = nbmin, nbmax
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            vib2(is, it, ib, lb) = vib2(is, it, ib, lb) &
                                & + vib1(is, it, ib, lb)
                        end do
                    end do
                end do
            end do
        end if

    end subroutine restricted_add_vib1_to_vib2

    ! compute psi2(:,:,:,:) = psi2(:,:,:,:) + psi1(:,:,:,:) in optimized
    !  way, where psi1, psi2 are full wave functions
    ! optimization - sum only over physical states in bending space (if nb = 0,
    !  then lb = 0+ if nb odd, then lb = -1, 1; if nb even > 0, then 
    !  lb = -2, 0, 2)
    ! in addition if basis_mask is used, then sum only over reduced basis 
    subroutine add_psi1_to_psi2(psi1, psi2, basis_mask)
        complex(rp), intent(in) :: psi1(0:, 0:, 0:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, 0:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine add_psi1_to_psi2


    subroutine restricted_add_psi1_to_psi2(nbmin, psi1, psi2, basis_mask)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: psi1(0:, 0:, nbmin:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, nbmin:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d, nbmax
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)
        nbmax = nbmin + nb - 1

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = nbmin, nbmax
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine restricted_add_psi1_to_psi2


    ! compute psi2(:,:,:,:) = psi2(:,:,:,:) + c * psi1(:,:,:,:) in optimized
    !  way, where psi1, psi2 are full wave functions and c is real number
    ! optimization - sum only over physical states in bending space (if nb = 0,
    !  then lb = 0+ if nb odd, then lb = -1, 1; if nb even > 0, then 
    !  lb = -2, 0, 2)
    ! in addition if basis_mask is used, then sum only over reduced basis 
    subroutine add_multiple_of_psi1_to_psi2_real(c, psi1, psi2, basis_mask)
        real(rp), intent(in) :: c
        complex(rp), intent(in) :: psi1(0:, 0:, 0:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, 0:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine add_multiple_of_psi1_to_psi2_real

    subroutine restricted_add_multiple_of_psi1_to_psi2_real(nbmin, c, psi1, &
            & psi2, basis_mask)
        integer, intent(in) :: nbmin
        real(rp), intent(in) :: c
        complex(rp), intent(in) :: psi1(0:, 0:, nbmin:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, nbmin:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d, nbmax
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)
        nbmax = nbmin + nb - 1

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = nbmin, nbmax
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine restricted_add_multiple_of_psi1_to_psi2_real

    ! compute psi2(:,:,:,:) = psi2(:,:,:,:) + c * psi1(:,:,:,:) in optimized
    !  way, where psi1, psi2 are full wave functions and c is complex number
    ! optimization - sum only over physical states in bending space (if nb = 0,
    !  then lb = 0+ if nb odd, then lb = -1, 1; if nb even > 0, then 
    !  lb = -2, 0, 2)
    ! in addition if basis_mask is used, then sum only over reduced basis 
    subroutine add_multiple_of_psi1_to_psi2_cmplx(c, psi1, psi2, basis_mask)
        complex(rp), intent(in) :: c
        complex(rp), intent(in) :: psi1(0:, 0:, 0:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, 0:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine add_multiple_of_psi1_to_psi2_cmplx

    subroutine restricted_add_multiple_of_psi1_to_psi2_cmplx(nbmin, c, psi1, psi2, &
            & basis_mask)
        integer, intent(in) :: nbmin
        complex(rp), intent(in) :: c
        complex(rp), intent(in) :: psi1(0:, 0:, nbmin:, -2:, 1:)
        complex(rp), intent(inout) :: psi2(0:, 0:, nbmin:, -2:, 1:)
        type(TBasisMask), optional, intent(in) :: basis_mask
        integer :: ns, nt, nb, is, it, ib, lb, j, d, nbmax
        logical :: use_mask

        ns = size(psi2, 1)
        nt = size(psi2, 2)
        nb = size(psi2, 3)
        nbmax = nbmin + nb - 1

        if (present(basis_mask)) then
            use_mask = basis_mask%use_mask
        else
            use_mask = .false.
        end if

        if (use_mask) then
            do d = 1, 3
                do ib = 0, nb - 1
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, basis_mask%nt_for_ib(ib) - 1
                            do is = 0, basis_mask%ns_for_it_ib(it,ib) - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do

        else
            do d = 1, 3
                do ib = nbmin, nbmax
                    j = lval(ib)
                    do lb = -j, j, 2
                        do it = 0, nt - 1
                            do is = 0, ns - 1
                                psi2(is, it, ib, lb, d) = &
                                    & psi2(is, it, ib, lb, d) &
                                    & + c * psi1(is, it, ib, lb, d)
                            end do
                        end do
                    end do
                end do
            end do
        end if

    end subroutine restricted_add_multiple_of_psi1_to_psi2_cmplx


    ! return number of bending states (n,l) for n=0,..., nmax
    !  for n = 0, l = 0
    !  for n even (>0), l = -2, 0, 2
    !  for n odd, l = -1, 1
    integer function get_number_of_bend_states(nmax)
        integer, intent(in) :: nmax
        integer :: s

        ! n = 0
        s = 1
        ! n odd
        s = s + nmax + mod(nmax, 2)
        ! n even >0
        s = s + 3 * (nmax - mod(nmax, 2)) / 2
        get_number_of_bend_states = s

    end function get_number_of_bend_states


    ! transform psi(0:nb-1, -2:2, 1:3) to one dim vector psi(i)
    subroutine transform_multi_dim_bend_psi_to_one_dim(psi_multi, psi_one)
        complex(rp), intent(in) :: psi_multi(0:, -2:,:)
        complex(rp), intent(out) :: psi_one(:)
        integer :: d, ib, j, lb, i, nb

        nb = size(psi_multi, 1)

        psi_one = (0.0_rp, 0.0_rp)

        i = 1
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do d = 1, 3
                    psi_one(i) = psi_multi(ib, lb, d)
                    i = i + 1
                end do
            end do
        end do

    end subroutine transform_multi_dim_bend_psi_to_one_dim

    ! transform one dim vector psi(i) to psi(0:nb-1, -2:2, 1:3) 
    subroutine transform_one_dim_bend_psi_to_multi_dim(psi_one, psi_multi)
        complex(rp), intent(in) :: psi_one(:)
        complex(rp), intent(out) :: psi_multi(0:, -2:,:)
        integer :: d, ib, j, lb, i, nb

        nb = size(psi_multi, 1)
    
        psi_multi = (0.0_rp, 0.0_rp)
        i = 1
        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do d = 1, 3
                    psi_multi(ib, lb, d) = psi_one(i)
                    i = i + 1
                end do
            end do
        end do

    end subroutine transform_one_dim_bend_psi_to_multi_dim
 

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
            & s0, t0, r0, cutoff)
        complex(rp), intent(in) :: coefs(0:,0:,0:,-2:)
        real(rp), intent(in) :: xs, xt, r, phi
        real(rp), optional, intent(in) :: s0, t0, r0, cutoff
        complex(rp) :: f, c
        real(rp) :: s00, t00, r00, eps
        integer :: ns, nb, nt, is, it, ib, lb, j

        if (present(cutoff)) then
            eps = cutoff
        else
            eps = 0.0d0
        end if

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
                        if (abs(c) < eps) cycle
                        f = f + c * vib_basis_fn_x_repr(is, it, ib, lb, xs, &
                            & xt, r, phi, s00, t00, r00)
                    end do
                end do
            end do
        end do

        vib_fn_expansion_x_repr = f

    end function vib_fn_expansion_x_repr

    complex(rp) function vib_fn_expansion_x_repr2(coefs, xs, xt, r, phi, &
            & ntlim, s0, t0, r0, cutoff)
        complex(rp), intent(in) :: coefs(0:,0:,0:,-2:)
        real(rp), intent(in) :: xs, xt, r, phi
        integer, intent(in) :: ntlim
        real(rp), optional, intent(in) :: s0, t0, r0, cutoff
        complex(rp) :: f, c
        real(rp) :: s00, t00, r00, eps
        integer :: ns, nb, nt, is, it, ib, lb, j

        if (present(cutoff)) then
            eps = cutoff
        else
            eps = 0.0d0
        end if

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
                do it = 0, ntlim - 1
                    do is = 0, ns - 1
                        !print *, is, it, ib, lb!, coefs(is, it, ib, lb)
                        c = coefs(is, it, ib, lb)
                        if (abs(c) < eps) cycle
                        f = f + c * vib_basis_fn_x_repr(is, it, ib, lb, xs, &
                            & xt, r, phi, s00, t00, r00)
                    end do
                end do
            end do
        end do

        vib_fn_expansion_x_repr2 = f

    end function vib_fn_expansion_x_repr2

    complex(rp) function vib_fn_expansion_x_repr3(coefs, xs, xt, r, phi, &
            & nslim, ntlim, nblim, s0, t0, r0, cutoff)
        complex(rp), intent(in) :: coefs(0:,0:,0:,-2:)
        real(rp), intent(in) :: xs, xt, r, phi
        integer, optional, intent(in) :: nslim, ntlim, nblim
        real(rp), optional, intent(in) :: s0, t0, r0, cutoff
        complex(rp) :: f, c
        real(rp) :: s00, t00, r00, eps
        integer :: ns, nb, nt, is, it, ib, lb, j, nslimit, ntlimit, nblimit

        if (present(cutoff)) then
            eps = cutoff
        else
            eps = 0.0d0
        end if

        ns = size(coefs, 1)
        nt = size(coefs, 2)
        nb = size(coefs, 3)

        if (present(nslim)) then
            nslimit = nslim
        else
            nslimit = ns
        end if

        if (present(ntlim)) then
            ntlimit = ntlim
        else
            ntlimit = nt
        end if

        if (present(nblim)) then
            nblimit = nblim
        else
            nblimit = nb
        end if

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
        do ib = 0, nblimit - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, ntlimit - 1
                    do is = 0, nslimit - 1
                        !print *, is, it, ib, lb!, coefs(is, it, ib, lb)
                        c = coefs(is, it, ib, lb)
                        if (abs(c) < eps) cycle
                        f = f + c * vib_basis_fn_x_repr(is, it, ib, lb, xs, &
                            & xt, r, phi, s00, t00, r00)
                    end do
                end do
            end do
        end do

        vib_fn_expansion_x_repr3 = f

    end function vib_fn_expansion_x_repr3


    complex(rp) function vib_basis_fn_x_repr_simplified(ns, nb, lb, xs, r, &
            & s0, r0)
        integer, intent(in) :: ns, nb, lb
        real(rp), intent(in) :: xs, r
        real(rp), optional, intent(in) :: s0, r0
        real(rp) :: s00, r00
        complex(rp) :: f

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if

        f = (1.0_rp, 0.0_rp)
        f = f * lho_basis_fn(ns, xs, s00)
        f = f * lho2d_basis_fn_radial(nb, lb, r, r00)

        vib_basis_fn_x_repr_simplified = f

    end function vib_basis_fn_x_repr_simplified


    complex(rp) function vib_fn_expansion_x_repr_simplified(coefs, xs, r, lb, &
            & s0, r0, cutoff)
        complex(rp), intent(in) :: coefs(0:,0:)
        real(rp), intent(in) :: xs, r 
        integer, intent(in) :: lb
        real(rp), optional, intent(in) :: s0, r0, cutoff
        complex(rp) :: f, c
        real(rp) :: s00, r00, eps
        integer :: ns, nb, is, ib

        if (present(cutoff)) then
            eps = cutoff
        else
            eps = 0.0d0
        end if

        ns = size(coefs, 1)
        nb = size(coefs, 2)

        if (present(s0)) then
            s00 = s0
        else
            s00 = 1.0_rp
        end if

        if (present(r0)) then
            r00 = r0
        else
            r00 = 1.0_rp
        end if
       
        f = (0.0_rp, 0.0_rp)
        do ib = 0, nb - 1
            do is = 0, ns - 1
                !print *, is, it, ib, lb!, coefs(is, it, ib, lb)
                c = coefs(is, ib)
                if (abs(c) < eps) cycle
                f = f + c * vib_basis_fn_x_repr_simplified(is, ib, lb, xs, &
                    & r, s00, r00)
            end do
        end do

        vib_fn_expansion_x_repr_simplified = f

    end function vib_fn_expansion_x_repr_simplified


end module basis

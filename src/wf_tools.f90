module wf_tools

    ! =========================================================================
    ! Wave function tools
    ! =========================================================================
    ! 
    ! #########################################################################
    use envir
    use model_params
    use lho_operators, only: lval
    implicit none

    ! derived type with boolean types to store which symmetry parts wf contains
    ! to get values 
    !  call analyze_psi_sym(psi, symmetries)
    ! where symmetries are type(TPsiSym)
    type :: TPsiSym
        logical :: p
        logical :: s
        logical :: pz
        contains
            procedure, pass :: print => print_TPsiSym
    end type TPsiSym

    contains

    subroutine print_TPsiSym(self)
        class(TPsiSym), intent(in) :: self

        print *,
        print '(A)', 'Wave function - symmetry components:'
        print '(A, L)', '    p symmetry: ', self%p
        print '(A, L)', '    s symmetry: ', self%s
        print '(A, L)', '    pz symmetry: ', self%pz
        print *

    end subroutine print_TPsiSym

    ! -------------------------------------------------------------------------
    ! Decompose wave function to parts with different symmetries
    ! -------------------------------------------------------------------------
    ! wave function can be decompose to symmetries given by electron wave - p+,
    !  s, p-, pz
    ! Psi = Psi_p+ + Psi_s + Psi_p- + Psi_pz = Psi_p + Psi_s + Psi_pz, where
    !  Psi_p = Psi_p+ + Psi_p-
    !
    ! extract from wave function psi_in the part psi_sym that has given
    ! symmetry sym = 'p+', 's', 'p-', 'pz', 'p' 
    !  p symmetry is sum of p+ and p- 
    subroutine extract_sym_part_of_wf(sym, psi_in, psi_sym)
        character(*), intent(in) :: sym
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: pp(:,:,:,:,:)

        select case (sym)
            case ('p+')
                call extract_pp_part_of_wf(psi_in, psi_sym)
            case ('s')
                call extract_s_part_of_wf(psi_in, psi_sym)
            case ('p-')
                call extract_pm_part_of_wf(psi_in, psi_sym)
            case ('pz')
                call extract_pz_part_of_wf(psi_in, psi_sym)
            case ('p') 
                allocate(pp, mold=psi_in)
                call extract_pp_part_of_wf(psi_in, pp)
                psi_sym = pp
                call extract_pm_part_of_wf(psi_in, pp)
                psi_sym = psi_sym + pp
                deallocate(pp)

            case default
                STOP 'extract_sym_part_of_wf: Uknown sym! STOP...'
        end select

    end subroutine extract_sym_part_of_wf

    ! extract wave function part that has symmetry of p+ partial wave, 
    !  i.e. Pi_u(+) symmetry
    subroutine extract_pp_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = 0
        d = 1
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = 1
        d = 2
        nt = 0
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 2
        d = 3
        nt = 0
        lb = 2
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pp_part_of_wf

    ! extract wave function part that has symmetry of s partial wave, 
    !  i.e. Sigma_g^+ symmetry
    subroutine extract_s_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = -1
        d = 1
        nt = 0
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = 0
        d = 2
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 1
        d = 3
        nt = 0
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_s_part_of_wf

    ! extract wave function part that has symmetry of p- partial wave, 
    !  i.e. Pi_u(-) symmetry
    subroutine extract_pm_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt even, lb = -2
        d = 1
        nt = 0
        lb = -2
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt even, lb = -1
        d = 2
        nt = 0
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt even, lb = 0
        d = 3
        nt = 0
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pm_part_of_wf

    ! extract wave function part that has symmetry of pz partial wave, 
    !  i.e. Sigma_u^+ symmetry
    subroutine extract_pz_part_of_wf(psi_in, psi_sym)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-2:,:)
        complex(rp), intent(out) :: psi_sym(0:,0:,0:,-2:,:)
        integer :: d, lb, nt, nb

        psi_sym = (0.0_rp, 0.0_rp)

        ! Pi+ discrete state - nt odd, lb = -1
        d = 1
        nt = 1
        lb = -1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Sigma discrete state - nt odd, lb = 0
        d = 2
        nt = 1
        lb = 0
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

        ! Pi- discrete state - nt odd, lb = 1
        d = 3
        nt = 1
        lb = 1
        nb = abs(lb)
        psi_sym(:, nt::2, nb::2, lb, d) = psi_in(:, nt::2, nb::2, lb, d)

    end subroutine extract_pz_part_of_wf

    ! return boolean value whether wave function psi contains symmetry sym,
    !  sym = 'p+', 's', 'p-', 'pz', 'p',
    ! p sym is sum of p+ and p-
    logical function is_sym_contained_in_psi(sym, psi)
        character(*), intent(in) :: sym
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        complex(rp), allocatable :: psi_sym(:,:,:,:,:)

        allocate(psi_sym, mold=psi)

        call extract_sym_part_of_wf(sym, psi, psi_sym)
        if (psi_norm(psi_sym) == 0.0_rp) then
            is_sym_contained_in_psi = .false.
        else
            is_sym_contained_in_psi = .true.
        end if

        deallocate(psi_sym)

    end function is_sym_contained_in_psi

    ! return symmetries that are contained in psi in derived type TPsiSym
    subroutine analyze_psi_sym(psi, symmetries)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        type(TPsiSym), intent(out) :: symmetries

        symmetries%p = is_sym_contained_in_psi('p', psi)
        symmetries%s = is_sym_contained_in_psi('s', psi)
        symmetries%pz = is_sym_contained_in_psi('pz', psi)

    end subroutine analyze_psi_sym
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Norm and dot product
    ! -------------------------------------------------------------------------
    ! Euclidean norm of full wave function vector psi 
    ! ||psi|| = \sum_i conjg(psi_i) * psi_i, where i is 
    !  multiindex i = (ns,nt,nb,lb,d)
    real(rp) function psi_norm(psi)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        complex(rp) :: suma, hlp
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

        suma = 0.0_rp
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            hlp = psi(is,it,ib,lb,d)
                            suma = suma + conjg(hlp) * hlp
                        end do
                    end do
                end do
            end do
        end do
    
        psi_norm = sqrt(real(suma))

    end function psi_norm

    ! dot product of two psi vectors 
    ! <psi1|psi2> = \sum_i psi1_i^* * psi2_i = psi1^T* psi2, where ^* is 
    !  complex conjugate and ^T* is Hermitian conjugate
    complex(rp) function psi_dot_product(psi1, psi2)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-2:,:)
        complex(rp) :: suma
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi1, 1)
        nt = size(psi1, 2)
        nb = size(psi1, 3)

        suma = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            suma = suma + conjg(psi1(is,it,ib,lb,d)) & 
                                & * psi2(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do
    
        psi_dot_product = suma

    end function psi_dot_product

    ! symmetric dot product of two psi vectors 
    ! [psi1, psi2] = \sum_i psi1_i * psi2_i - no complex conjugate
    complex(rp) function psi_sym_product(psi1, psi2)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-2:,:)
        complex(rp) :: suma
        integer :: ns, nt, nb, is, it, ib, lb, j, d

        ns = size(psi1, 1)
        nt = size(psi1, 2)
        nb = size(psi1, 3)

        suma = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            suma = suma + psi1(is,it,ib,lb,d) & 
                                & * psi2(is,it,ib,lb,d)
                        end do
                    end do
                end do
            end do
        end do
    
        psi_sym_product = suma

    end function psi_sym_product

    ! return norms for symmetry components of wave function psi
    ! syms - symmetries that are contained in psi
    ! psi = psi_p+ + psi_s + psi_pz
    ! return array with three elements
    !   1st element = ||psi_p+||, 2nd element = ||psi_s||,
    !     3rd element = ||psi_pz||
    function psi_norm_sep_sym(psi, syms) result(norms)
        real(rp) :: norms(3)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        type(TPsiSym), intent(in) :: syms
        complex(rp), allocatable :: psi_sym(:,:,:,:,:)

        allocate(psi_sym, mold=psi)

        norms = 0.0_rp
        if (syms%p) then
            call extract_sym_part_of_wf('p', psi, psi_sym)
            norms(1) = psi_norm(psi_sym)
        end if
        if (syms%s) then
            call extract_sym_part_of_wf('s', psi, psi_sym)
            norms(2) = psi_norm(psi_sym)
        end if
        if (syms%pz) then
            call extract_sym_part_of_wf('pz', psi, psi_sym)
            norms(3) = psi_norm(psi_sym)
        end if
 
        deallocate(psi_sym)

    end function psi_norm_sep_sym

    ! return dot products for symmetry components of wfs psi1 amd psi2
    ! syms - symmetries that are contained in psi1 or psi2
    ! psi1 = psi1_p+ + psi1_s + psi1_pz
    ! psi2 = psi2_p+ + psi2_s + psi2_pz
    ! return array with three elements
    !   1st element = <psi1_p+|psi2_p+>
    !   2nd element = <psi1_s|psi2_s>
    !   3rd element = <psi1_pz|psi2_pz>
    function psi_sym_product_sep_sym(psi1, psi2, syms) result(products)
        complex(rp) :: products(3)
        complex(rp), intent(in) :: psi1(0:,0:,0:,-2:,:)
        complex(rp), intent(in) :: psi2(0:,0:,0:,-2:,:)
        type(TPsiSym), intent(in) :: syms
        complex(rp), allocatable :: psi1_sym(:,:,:,:,:)
        complex(rp), allocatable :: psi2_sym(:,:,:,:,:)

        allocate(psi1_sym, mold=psi1)
        allocate(psi2_sym, mold=psi2)

        products = 0.0_rp
        if (syms%p) then
            call extract_sym_part_of_wf('p', psi1, psi1_sym)
            call extract_sym_part_of_wf('p', psi2, psi2_sym)
            products(1) = psi_sym_product(psi1_sym, psi2_sym)
        end if
        if (syms%s) then
            call extract_sym_part_of_wf('s', psi1, psi1_sym)
            call extract_sym_part_of_wf('s', psi2, psi2_sym)
            products(2) = psi_sym_product(psi1_sym, psi2_sym)
        end if
        if (syms%pz) then
            call extract_sym_part_of_wf('pz', psi1, psi1_sym)
            call extract_sym_part_of_wf('pz', psi2, psi2_sym)
            products(3) = psi_sym_product(psi1_sym, psi2_sym)
        end if

        deallocate(psi1_sym)
        deallocate(psi2_sym)

    end function psi_sym_product_sep_sym
     ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Save and load wave function
    ! -------------------------------------------------------------------------

    ! save wave function coefficients to file
    subroutine save_wf_to_file(psi, ele_in, filename)
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        real(rp), intent(in) :: ele_in
        character(*), intent(in) :: filename
        complex(rp) :: hlp
        real(rp) :: tot_energy
        integer :: ns, nt, nb, lb_max, nd, id, is, it, ib, lb, d, j

        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)
        lb_max = ubound(psi, 4)
        nd = size(psi, 5)

        tot_energy = ele_in + neutral_energy(0, 0, 0)

        print '(A, G0.6, A)', 'save_wf_to_file: Saving wave function for &
            &ele_in = ', ele_in * phys_h0, ' eV'
        print '(3A)', '                  to file "', filename, '"'

        open(newunit=id, file=filename)

        write(id,'(A)') '# Wave function coefficients'
        write(id,'(A)') '# |psi> = \sum psi(ns, nt, nb, lb, d)|ns>|nt>|nb,lb>|d>'
        write(id,'(A)') '# initial electron energy (in atomic units):'
        write(id, '(E24.16)') ele_in
        write(id,'(A)') '# total energy = initial electron energy + E0(vi=0)&
            & (in atomic units):'
        write(id, '(E24.16)') tot_energy

        write(id, '(A)') '# basis size ns, nt, nb, lb_max, nd:'
        write(id, '(5(I0, X))') ns, nt, nb, lb_max, nd
        write(id, '(A)') '# order of loops:'
        write(id,'(A)') '# d = 1, 3'
        write(id,'(A)') '# ib = 0, nb - 1'
        write(id,'(A)') '# lb: if ib = 0 then lb = 0'
        write(id,'(A)') '#     if ib odd then lb = -1, 1, 2'
        write(id,'(A)') '#     if ib even and >0 then lb = -2, 2, 2'
        write(id,'(A)') '# it = 0, nt - 1'
        write(id,'(A)') '# is = 0, ns - 1'
        write(id,'(A)') '#'
        write(id,'(A)') '# coefficients psi(is, it, ib, lb, d)'
        write(id,'(A)') '# real part, imaginary part'
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            hlp = psi(is, it, ib, lb, d)
                            write(id, '(E24.16, E24.16)') real(hlp), aimag(hlp)
                            !write(id, '(3(I0,X),I2,X,I0,E24.16, E24.16)') is, it, ib, lb, d, &
                            !    & real(hlp), aimag(hlp)
                        end do
                    end do
                end do
            end do
        end do
 
        close(id)

    end subroutine save_wf_to_file

    ! load wave function coefficients from file 
    subroutine load_wf_from_file(filename, ele_in, psi)
        character(*), intent(in) :: filename
        real(rp), intent(out) :: ele_in
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        real(rp) :: hlp1, hlp2
        integer :: ns, nt, nb, lb_max, nd, id, is, it, ib, lb, d, j
        character(500) :: c

        open(newunit=id, file=filename)
        read(id, *) c
        read(id, *) c
        read(id, *) c
        read(id, *) ele_in
        read(id, *) c
        read(id, *) hlp1
        read(id, *) c
        read(id, *) ns, nt, nb, lb_max, nd
        do j = 1, 11
            read(id, *) c
        end do

        print '(A, G0.6, A)', 'load_wf_from_file: Loading wave function from &
                &file "', filename, '"'
        print '(A, G0.6, A)', '                    with ele_in = ', &
            ele_in * phys_h0, ' eV'
        
        psi = (0.0_rp, 0.0_rp)
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            read(id, *) hlp1, hlp2
                            psi(is, it, ib, lb, d) = cmplx(hlp1, hlp2, kind=rp)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine load_wf_from_file
    ! #########################################################################

end module wf_tools

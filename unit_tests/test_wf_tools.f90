module test_wf_tools

    use envir
    use model_params
    use hamiltonian
    use vde
    use wf_tools
    use zofu

    complex(rp), allocatable, private :: psi(:,:,:,:,:), vib_in(:,:,:,:)
    complex(rp), allocatable, private :: psi2(:,:,:,:,:)
    complex(rp), allocatable, private :: psi3(:,:,:,:,:)
    complex(rp), allocatable, private :: psi4(:,:,:,:,:)
    complex(rp), allocatable, private :: psi_in(:,:,:,:,:)
    integer, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()
        integer :: is, it, ib, lb, pp, d

        call precalc_sqrt_for_lho_ops(max(ns, nt, nb) + 20)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(vib_in(0:ns-1,0:nt-1,0:nb-1,-2:2))
        psi = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi_in = (0.0_rp, 0.0_rp)

        allocate(psi2, mold=psi)
        psi2 = (0.0_rp, 0.0_rp)
        allocate(psi3, mold=psi)
        psi3 = (0.0_rp, 0.0_rp)
        allocate(psi4, mold=psi)
        psi4 = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, vib_in, psi_in, psi2)

    end subroutine teardown


    subroutine test_extract_pp_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, vde_params)

        call extract_pp_part_of_wf(psi_in, psi)

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call extract_pp_part_of_wf(psi_in, psi2, basis_mask)

        g = sum(conjg(psi - psi2) * (psi - psi2))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_pp_part_of_wf


    subroutine test_extract_s_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, vde_params)

        call extract_s_part_of_wf(psi_in, psi)

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call extract_s_part_of_wf(psi_in, psi2, basis_mask)

        g = sum(conjg(psi - psi2) * (psi - psi2))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_s_part_of_wf

    
    subroutine test_extract_pm_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, vde_params)

        call extract_pm_part_of_wf(psi_in, psi)

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call extract_pm_part_of_wf(psi_in, psi2, basis_mask)

        g = sum(conjg(psi - psi2) * (psi - psi2))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_pm_part_of_wf


    subroutine test_extract_pz_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, vde_params)

        call extract_pz_part_of_wf(psi_in, psi)

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        call extract_pz_part_of_wf(psi_in, psi2, basis_mask)

        g = sum(conjg(psi - psi2) * (psi - psi2))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_pz_part_of_wf


    subroutine test_extract_sym_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TVdeParams) :: vde_params
        type(TBasisMask) :: basis_mask
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, vde_params)
        
        psi = (0.0_rp, 0.0_rp)
        call extract_sym_part_of_wf('p+', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('s', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('p-', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('pz', psi_in, psi2)
        psi = psi + psi2

        g = sum(conjg(psi_in - psi) * (psi_in - psi))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

        ! use reduced basis
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        psi = (0.0_rp, 0.0_rp)
        call extract_sym_part_of_wf('p+', psi_in, psi2, basis_mask)
        psi = psi + psi2
        call extract_sym_part_of_wf('s', psi_in, psi2, basis_mask)
        psi = psi + psi2
        call extract_sym_part_of_wf('p-', psi_in, psi2, basis_mask)
        psi = psi + psi2
        call extract_sym_part_of_wf('pz', psi_in, psi2, basis_mask)
        psi = psi + psi2

        g = sum(conjg(psi_in - psi) * (psi_in - psi))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_sym_part_of_wf


    subroutine test_save_and_load_wf(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi2(:,:,:,:,:)
        type(TModel) :: params
        type(THamiltonian) :: ham
        integer :: ns, nb, nt, lb_max, nd
        real(rp) :: ele_in, tot_energy, ele_in2, norm, tol
        character(40) :: filename

        tol = 1.0e-14_rp
        ele_in = 1.0_rp / phys_h0
        ns = 30
        nt = 20
        nb = 60
        lb_max = 2
        nd = 3

        call get_model_parameters('model1', 'full', params)
        tot_energy = ele_in + neutral_energy(0, 0, 0, params%omg_sym, &
            & params%omg_bend, params%omg_asym)

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -lb_max:lb_max, nd))
        allocate(psi2(0:ns-1, 0:nt-1, 0:nb-1, -lb_max:lb_max, nd))

        call ham%init(ns, nt, nb, params)
        call ham%get_initial_state(ele_in, 'all', psi)

        print *, 'ele_in = ', ele_in

        filename = 'tmp_psi_file_generated_by_unit_test.dt'
        call save_wf_to_file(psi, ele_in, trim(filename))

        call load_wf_from_file(trim(filename), ele_in2, psi2)

        norm = psi_norm(psi - psi2)
        print *, 'norm = ', norm
        call test%assert(0.0_rp, norm, tol=tol)

        deallocate(psi)

    end subroutine test_save_and_load_wf

    
    subroutine test_psi_norm(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        real(rp) :: energy, tol, f, g
        type(TBasisMask) :: basis_mask

        energy = 0.1_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)
        call model%init(ns, nt, nb, params)
        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 'all', psi)
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        g = psi_norm(psi)
        f = psi_norm(psi, basis_mask)

        print *, 'norm full basis = ', g
        print *, 'norm reduced basis = ', f
        call test%assert(g, f, tol=tol)

    end subroutine test_psi_norm


    subroutine test_psi_dot_product(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        complex(rp) :: f, g
        real(rp) :: energy, tol
        type(TBasisMask) :: basis_mask

        energy = 0.1_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)
        call model%init(ns, nt, nb, params)
        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 'all', psi)
        call model%apply_op(psi, psi2, energy + 0.05_rp)
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        g = psi_dot_product(psi, psi2)
        f = psi_dot_product(psi, psi2, basis_mask)

        print *, 'dot product full basis = ', g
        print *, 'dot product reduced basis = ', f
        print *

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_psi_dot_product

    
    subroutine test_psi_sym_product(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        complex(rp) :: f, g
        real(rp) :: energy, tol
        type(TBasisMask) :: basis_mask

        energy = 0.1_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)
        call model%init(ns, nt, nb, params)
        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 'all', psi)
        call model%apply_op(psi, psi2, energy + 0.05_rp)
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        g = psi_sym_product(psi, psi2)
        f = psi_sym_product(psi, psi2, basis_mask)

        print *, 'sym product full basis = ', g
        print *, 'sym product reduced basis = ', f
        print *

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_psi_sym_product


    subroutine test_is_sym_contained_in_psi(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        logical :: bool
        integer :: i
        character(2) :: sym(5)

        call get_model_parameters('model1', 'full', params)
        call model%init(30, 20, 60, params)
        call model%get_initial_state(0.1_rp, 'all', psi)

        sym(1) = 'p+'
        sym(2) = 's'
        sym(3) = 'p-'
        sym(4) = 'pz'
        sym(5) = 'p'

        do i = 1, 5
            bool = is_sym_contained_in_psi(sym(i), psi)
            print *, sym(i), bool
            call test%assert(.true., bool)
        end do

        print *
        call model%get_initial_state(0.1_rp, 's', psi)
        do i = 1, 5
            bool = is_sym_contained_in_psi(sym(i), psi)
            print *, sym(i), bool
            if (sym(i) == 's') then
                call test%assert(.true., bool)
            else
                call test%assert(.false., bool)
            end if
        end do

        print *
        call model%get_initial_state(0.1_rp, 'p-', psi)
        do i = 1, 5
            bool = is_sym_contained_in_psi(sym(i), psi)
            print *, sym(i), bool
            if (sym(i) == 'p-' .or. sym(i) == 'p') then
                call test%assert(.true., bool)
            else
                call test%assert(.false., bool)
            end if
        end do

    end subroutine test_is_sym_contained_in_psi


    subroutine test_analyze_psi_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        real(rp) :: energy
        type(TPsiSym) :: syms

        energy = 0.1_rp

        call get_model_parameters('model1', 'full', params)

        call model%init(30, 20, 60, params)
        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 'p+', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy, 'pz', psi2)
        psi = psi + psi2

        call analyze_psi_sym(psi, syms)
        call test%assert(.true., syms%p)
        call test%assert(.false., syms%s)
        call test%assert(.true., syms%pz)

        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 's', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy, 'pz', psi2)
        psi = psi + psi2

        call analyze_psi_sym(psi, syms)
        call test%assert(.false., syms%p)
        call test%assert(.true., syms%s)
        call test%assert(.true., syms%pz)

    end subroutine test_analyze_psi_sym

    
    subroutine test_psi_norm_sep_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        real(rp) :: energy, tol, norms1(3), norms2(3)
        type(TPsiSym) :: syms
        type(TBasisMask) :: basis_mask
        integer :: i

        energy = 0.1_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)

        call model%init(ns, nt, nb, params)
        norms1 = 0.0_rp
        psi = (0.0_rp, 0.0_rp)
        call model%get_initial_state(energy, 'p+', psi2)
        norms1(1) = psi_norm(psi2)
        psi = psi + psi2
        call model%get_initial_state(energy, 'pz', psi2)
        psi = psi + psi2
        norms1(3) = psi_norm(psi2)

        call analyze_psi_sym(psi, syms)
        norms2 = psi_norm_sep_sym(psi, syms)

        print *, norms1
        print *, norms2

        do i = 1, 3
            call test%assert(norms1(i), norms2(i), tol=tol)
        end do

        ! use reduced basis
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        norms2 = psi_norm_sep_sym(psi, syms, basis_mask)

        print *, norms1
        print *, norms2

        do i = 1, 3
            call test%assert(norms1(i), norms2(i), tol=tol)
        end do


    end subroutine test_psi_norm_sep_sym


    subroutine test_psi_dot_product_sep_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        real(rp) :: energy, energy2, tol
        complex(rp) :: products1(3), products2(3)
        type(TPsiSym) :: syms
        type(TBasisMask) :: basis_mask
        integer :: i

        energy = 0.1_rp
        energy2 = 0.03_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)
        call model%init(30, 20, 60, params)
        products1 = (0.0_rp, 0.0_rp)
        psi = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        call model%get_initial_state(energy, 's', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy2, 's', psi4)
        psi3 = psi3 + psi4
        products1(2) = psi_dot_product(psi2, psi4)

        call model%get_initial_state(energy, 'pz', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy2, 'pz', psi4)
        psi3 = psi3 + psi4
        products1(3) = psi_dot_product(psi2, psi4)

        call analyze_psi_sym(psi, syms)
        products2 = psi_dot_product_sep_sym(psi, psi3, syms)

        call syms%print

        print *
        do i = 1, 3
            print *, products1(i)
            print *, products2(i)
            call test%assert(real(products1(i)), real(products2(i)), tol=tol)
            call test%assert(aimag(products1(i)), aimag(products2(i)), tol=tol)
        end do

        ! use reduced basis
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        products2 = psi_dot_product_sep_sym(psi, psi3, syms, basis_mask)

        print *
        do i = 1, 3
            print *, products1(i)
            print *, products2(i)
            call test%assert(real(products1(i)), real(products2(i)), tol=tol)
            call test%assert(aimag(products1(i)), aimag(products2(i)), tol=tol)
        end do

    end subroutine test_psi_dot_product_sep_sym


    subroutine test_psi_sym_product_sep_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(THamiltonian) :: model
        real(rp) :: energy, energy2, tol
        complex(rp) :: products1(3), products2(3)
        type(TPsiSym) :: syms
        type(TBasisMask) :: basis_mask
        integer :: i

        energy = 0.1_rp
        energy2 = 0.03_rp
        tol = 1e-14_rp

        call get_model_parameters('model1', 'full', params)
        call model%init(30, 20, 60, params)
        products1 = (0.0_rp, 0.0_rp)
        psi = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        call model%get_initial_state(energy, 's', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy2, 's', psi4)
        psi3 = psi3 + psi4
        products1(2) = psi_sym_product(psi2, psi4)

        call model%get_initial_state(energy, 'pz', psi2)
        psi = psi + psi2
        call model%get_initial_state(energy2, 'pz', psi4)
        psi3 = psi3 + psi4
        products1(3) = psi_sym_product(psi2, psi4)

        call analyze_psi_sym(psi, syms)
        products2 = psi_sym_product_sep_sym(psi, psi3, syms)

        call syms%print

        print *
        do i = 1, 3
            print *, products1(i)
            print *, products2(i)
            call test%assert(real(products1(i)), real(products2(i)), tol=tol)
            call test%assert(aimag(products1(i)), aimag(products2(i)), tol=tol)
        end do

        ! use reduced basis
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.
        products2 = psi_sym_product_sep_sym(psi, psi3, syms, basis_mask)

        print *
        do i = 1, 3
            print *, products1(i)
            print *, products2(i)
            call test%assert(real(products1(i)), real(products2(i)), tol=tol)
            call test%assert(aimag(products1(i)), aimag(products2(i)), tol=tol)
        end do


    end subroutine test_psi_sym_product_sep_sym




end module test_wf_tools

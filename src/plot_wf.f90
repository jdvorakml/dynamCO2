module plot_wf

    use envir
    use general, only: integrate_trap2D_cmplx
    use basis
    use lho_operators, only: precalc_sqrt_for_lho_ops
    use vde
    use wf_tools
    implicit none


    contains

    subroutine calc_vdePsi_on_sym_bend_grid(model, variant, &
            & s1_min, s1_max, ns1, s2_min, s2_max, ns2, wf_file, output_dir)
        character(len=*), intent(in) :: model, variant
        real(rp), intent(in) :: s1_min, s1_max, s2_min, s2_max
        integer, intent(in) :: ns1, ns2
        character(len=*), intent(in) :: wf_file, output_dir
        type(TAllParams) :: all_params
        type(TModel) :: model_params
        type(TVdeParams) :: vde_params
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi_pp(:,:,:,:,:)
        complex(rp), allocatable :: psi_s(:,:,:,:,:)
        complex(rp), allocatable :: psi_pm(:,:,:,:,:)
        complex(rp), allocatable :: psi_pz(:,:,:,:,:)
        complex(rp), allocatable :: vib(:,:,:,:)
        complex(rp), allocatable :: z(:,:)
        real(rp) :: ele_in, ele_out, cutoff, xs1, xs2, r1, r2
        character(2) :: e_syms(4), esym_out, esym_in
        character(300) :: filename_re, filename_im
        integer :: ns, nt, nb, i

        cutoff = 1.0e-14_rp

        ! load model parameters
        call load_model_parameters_from_config(trim(model), all_params, & 
            & path='/home/jdvor/projects/CO2/dynamics/dynamCO2/models')
        call all_params%get_params(trim(variant), model_params) 
        vde_params = model_params%vde_params

        xs1 = s1_min / all_params%x0_sym
        xs2 = s1_max / all_params%x0_sym
        r1 = s2_min / all_params%x0_bend
        r2 = s2_max / all_params%x0_bend

        call load_wf_basis_size_from_file(wf_file, ns, nt, nb)

        call precalc_sqrt_for_lho_ops(max(ns, nb, nt) + 10)

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        allocate(psi_pp, mold=psi)
        allocate(psi_s, mold=psi)
        allocate(psi_pm, mold=psi)
        allocate(psi_pz, mold=psi)
        allocate(vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(z(0:ns1-1, 0:ns2-1))

        call load_wf_from_file(wf_file, ele_in, psi)

        ! extract Pi_u(+), Sigma_g^+, Pi_u(-), and Sigma_u^+ parts from 
        ! the full wave function
        call extract_sym_part_of_wf('p+', psi, psi_pp)
        call extract_sym_part_of_wf('s', psi, psi_s)
        call extract_sym_part_of_wf('p-', psi, psi_pm)
        call extract_sym_part_of_wf('pz', psi, psi_pz)

        ! electron symmetries
        e_syms(1) = 'p+'
        e_syms(2) = 's'
        e_syms(3) = 'p-'
        e_syms(4) = 'pz'

        ele_out = 1.0_rp / phys_h0

        do i = 1, 4
            esym_out = e_syms(i)
            
            ! unrolled cycle over incoming electron esymmetries
            ! incoming electron = p+
            esym_in = 'p+'
            call vde_out_one_e_sym(ele_out, esym_out, psi_pp, &
                vib, vde_params)

            call get_filenames_for_vdePsi_on_sym_grid(ele_in, &
                esym_in, esym_out, output_dir, filename_re, filename_im)
            call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                & r1, r2, ns2, vib, z, cutoff) 
            call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

            ! incoming electron = s
            esym_in = 's'
            call vde_out_one_e_sym(ele_out, esym_out, psi_s, &
                vib, vde_params)

            call get_filenames_for_vdePsi_on_sym_grid(ele_in, &
                esym_in, esym_out, output_dir, filename_re, filename_im)
            call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                & r1, r2, ns2, vib, z, cutoff) 
            call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

            ! incoming electron = p-
            esym_in = 'p-'
            call vde_out_one_e_sym(ele_out, esym_out, psi_pm, &
                vib, vde_params)

            call get_filenames_for_vdePsi_on_sym_grid(ele_in, &
                esym_in, esym_out, output_dir, filename_re, filename_im)
            call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                & r1, r2, ns2, vib, z, cutoff) 
            call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

            ! incoming electron = pz
            esym_in = 'pz'
            call vde_out_one_e_sym(ele_out, esym_out, psi_pz, &
                vib, vde_params)

            call get_filenames_for_vdePsi_on_sym_grid(ele_in, &
                esym_in, esym_out, output_dir, filename_re, filename_im)
            call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                & r1, r2, ns2, vib, z, cutoff) 
            call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

        end do

        deallocate(psi)
        deallocate(psi_pp, psi_s, psi_pm, psi_pz, vib, z)


    end subroutine calc_vdePsi_on_sym_bend_grid


    subroutine calc_Psi_d_components_on_sym_bend_grid(model, variant, &
            & s1_min, s1_max, ns1, s2_min, s2_max, ns2, wf_file, output_dir)
        character(len=*), intent(in) :: model, variant
        real(rp), intent(in) :: s1_min, s1_max, s2_min, s2_max
        integer, intent(in) :: ns1, ns2
        character(len=*), intent(in) :: wf_file, output_dir
        type(TAllParams) :: all_params
        type(TModel) :: model_params
        type(TVdeParams) :: vde_params
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi2(:,:,:,:,:)
        complex(rp), allocatable :: vib(:,:,:,:)
        complex(rp), allocatable :: vib_in(:,:,:,:)
        complex(rp), allocatable :: z(:,:)
        real(rp) :: ele_in, cutoff, xs1, xs2, r1, r2
        character(2) :: e_syms(4), esym_in
        character(300) :: filename_re, filename_im
        integer :: ns, nt, nb, i, d

        cutoff = 1.0e-10_rp

        ! load model parameters
        call load_model_parameters_from_config(trim(model), all_params, & 
            & path='/home/jdvor/projects/CO2/dynamics/dynamCO2/models')
        call all_params%get_params(trim(variant), model_params) 
        vde_params = model_params%vde_params

        xs1 = s1_min / all_params%x0_sym
        xs2 = s1_max / all_params%x0_sym
        r1 = s2_min / all_params%x0_bend
        r2 = s2_max / all_params%x0_bend

        call load_wf_basis_size_from_file(wf_file, ns, nt, nb)
        call precalc_sqrt_for_lho_ops(max(ns, nb, nt) + 10)

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        allocate(psi2(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        allocate(vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(vib_in(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(z(0:ns1-1, 0:ns2-1))

        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        vib = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)
        z = (0.0_rp, 0.0_rp)

        call load_wf_from_file(wf_file, ele_in, psi)

        print *, 'ele_in = ', ele_in, ele_in * phys_h0

        ! electron symmetries
        e_syms(1) = 'p+'
        e_syms(2) = 's'
        e_syms(3) = 'p-'
        e_syms(4) = 'pz'

        do i = 1, 2
            do d = 1, 3
                esym_in = e_syms(i)

                call extract_sym_part_of_wf(esym_in, psi, psi2)
                vib(:,:,:,:) = psi2(:,:,:,:,d)
                call get_filenames_for_Psi_d_components_on_sym_grid(ele_in, &
                    esym_in, d, output_dir, filename_re, filename_im)
                call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                    & r1, r2, ns2, vib, z, cutoff) 
                call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

                psi2 = (0.0_rp, 0.0_rp)
                vib = (0.0_rp, 0.0_rp)

                ! initial wf Vde_in|v=0>
                call vde_in_one_e_sym(ele_in, esym_in, vib_in, psi2, vde_params)
                vib(:,:,:,:) = psi2(:,:,:,:,d)
                call get_filenames_for_PsiIn_d_components_on_sym_grid(ele_in, &
                    esym_in, d, output_dir, filename_re, filename_im)
                call eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, ns1, &
                    & r1, r2, ns2, vib, z, cutoff) 
                call save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)

                psi2 = (0.0_rp, 0.0_rp)
                vib = (0.0_rp, 0.0_rp)

            end do
        end do

        deallocate(psi, psi2)
        deallocate(vib, z)

    end subroutine calc_Psi_d_components_on_sym_bend_grid


    subroutine get_filenames_for_vdePsi_on_sym_grid(ele_in, esym_in, &
            & esym_out, output_dir, filename_re, filename_im)
        real(rp), intent(in) :: ele_in
        character(len=*), intent(in) :: esym_in, esym_out, output_dir
        character(len=300), intent(out) :: filename_re, filename_im
        character(len=300) :: fname, echar

        ! convert ele_in to string
        write(echar, '(F0.4)') ele_in * phys_h0
        ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
        ! e.g. ele_in = 0.536, then echar = '.536'
        ! add missing 0 
        if (echar(1:1) == '.') echar = '0' // trim(echar)
        if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
        if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

        fname = 'vdePsi.Ei_' // trim(echar) // 'eV.in_'
        fname = trim(fname) // trim(esym_in) // '.out_' // trim(esym_out)
        filename_re = join_paths(output_dir, trim(fname) // '.re.dt')
        filename_im = join_paths(output_dir, trim(fname) // '.im.dt')

    end subroutine get_filenames_for_vdePsi_on_sym_grid


    character(len=20) function get_discrete_state_label(d)
        integer, intent(in) :: d

        if (d == 1) then
            get_discrete_state_label = 'Pi+'
        else if (d ==2) then
            get_discrete_state_label = 'Sigma'
        else if (d ==3) then
            get_discrete_state_label = 'Pi-'
        else
            print '(A)', 'get_discrete_state_label: Bad input for d. STOP'
            stop
        end if

    end function get_discrete_state_label


    subroutine get_filenames_for_Psi_d_components_on_sym_grid(ele_in, esym_in,&
            & d, output_dir, filename_re, filename_im)
        real(rp), intent(in) :: ele_in
        integer, intent(in) :: d
        character(len=*), intent(in) :: esym_in, output_dir
        character(len=300), intent(out) :: filename_re, filename_im
        character(len=300) :: fname, echar, ds

        ! convert ele_in to string
        write(echar, '(F0.4)') ele_in * phys_h0
        ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
        ! e.g. ele_in = 0.536, then echar = '.536'
        ! add missing 0 
        if (echar(1:1) == '.') echar = '0' // trim(echar)
        if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
        if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

        ds = get_discrete_state_label(d)
        fname = 'Psi.Ei_' // trim(echar) // 'eV.in_'
        fname = trim(fname) // trim(esym_in) // '.discrete_' // trim(ds)
        filename_re = join_paths(output_dir, trim(fname) // '.re.dt')
        filename_im = join_paths(output_dir, trim(fname) // '.im.dt')

    end subroutine get_filenames_for_Psi_d_components_on_sym_grid


    subroutine get_filenames_for_PsiIn_d_components_on_sym_grid(ele_in, esym_in,&
            & d, output_dir, filename_re, filename_im)
        real(rp), intent(in) :: ele_in
        integer, intent(in) :: d
        character(len=*), intent(in) :: esym_in, output_dir
        character(len=300), intent(out) :: filename_re, filename_im
        character(len=300) :: fname, echar, ds

        ! convert ele_in to string
        write(echar, '(F0.4)') ele_in * phys_h0
        ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
        ! e.g. ele_in = 0.536, then echar = '.536'
        ! add missing 0 
        if (echar(1:1) == '.') echar = '0' // trim(echar)
        if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
        if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

        ds = get_discrete_state_label(d)
        fname = 'PsiIn.Ei_' // trim(echar) // 'eV.in_'
        fname = trim(fname) // trim(esym_in) // '.discrete_' // trim(ds)
        filename_re = join_paths(output_dir, trim(fname) // '.re.dt')
        filename_im = join_paths(output_dir, trim(fname) // '.im.dt')

    end subroutine get_filenames_for_PsiIn_d_components_on_sym_grid


    subroutine save_wf_evaluated_on_sym_bend_grid(z, filename_re, filename_im)
        complex(rp), intent(in) :: z(:,:)
        character(len=*), intent(in) :: filename_re, filename_im
        integer :: id1, id2, i, j

        open(newunit=id1, file=filename_re)
        open(newunit=id2, file=filename_im)

        print '(A)', 'Saving Psi to '
        print '(2A)', '  ', trim(filename_re)
        print '(2A)', '  ', trim(filename_im)

        do i = 1, size(z, 1)
            do j = 1, size(z,2)
                write(id1, '(*(E24.12E3))', advance='no') real(z(i,j))
                write(id2, '(*(E24.12E3))', advance='no') aimag(z(i,j))

            end do
            write(id1, *)
            write(id2, *)
        end do

        close(id1)
        close(id2)

    end subroutine save_wf_evaluated_on_sym_bend_grid


    subroutine eval_vib_fn_x_repr_on_sym_bend_grid(xs1, xs2, nxs, &
            & r1, r2, nr, coefs, z, cutoff) 
        real(rp), intent(in) :: xs1, xs2, r1, r2
        integer, intent(in) :: nxs, nr
        complex(rp), intent(in) :: coefs(0:,0:,0:,-2:)
        complex(rp), intent(out) :: z(0:nxs-1, 0:nr-1)
        real(rp), optional, intent(in) :: cutoff
        real(rp) :: xs, r, xt, phi, s0, t0, r0
        integer :: ixs, ir, nslim, ntlim, nblim

        nslim = size(coefs, 1)
        ntlim = size(coefs, 2) !5
        nblim = size(coefs, 3)
        xt = 0.0_rp
        phi = 0.0_rp
        s0 = 1.0_rp
        t0 = 1.0_rp
        r0 = 1.0_rp

        z = (0.0_rp, 0.0_rp)
        do ir = 0, nr - 1
            if (nr == 1) then
                r = r1
            else
                r = r1 + ir * (r2 - r1) / (nr - 1)
            end if
            do ixs = 0, nxs - 1
                if (nxs == 1) then
                    xs = xs1
                else
                    xs = xs1 + ixs * (xs2 - xs1) / (nxs - 1)
                end if
                z(ixs,ir) = vib_fn_expansion_x_repr3(coefs, xs, xt, r, phi, &
                    & nslim, ntlim, nblim, s0, t0, r0, cutoff)
            end do
        end do

    end subroutine eval_vib_fn_x_repr_on_sym_bend_grid


    subroutine calc_cs_for_one_polyad_from_trimmed_wf(s1_min, s1_max, ns1, &
            & s2_min, s2_max, ns2, wf_file)
        real(rp), intent(in) :: s1_min, s1_max, s2_min, s2_max
        integer, intent(in) :: ns1, ns2
        character(len=*), intent(in) :: wf_file
        character(len=300) :: model, variant, cfile
        type(TAllParams) :: all_params
        type(TModel) :: model_params
        type(TVdeParams) :: vde_params
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi_pp(:,:,:,:,:)
        complex(rp), allocatable :: vib(:,:,:,:)
        complex(rp), allocatable :: psi_vib(:,:), fermi_vib(:,:)
        complex(rp), allocatable :: psi_z(:,:), fermi_z(:,:)
        complex(rp) :: tmat
        real(rp), allocatable :: coefs(:,:), eloss(:)
        integer, allocatable :: nss(:), nbs(:)
        real(rp) :: ele_in, ele_out, xs1, xs2, r1, r2, cutoff, hs1, hs2, cs, &
            & energy_loss
        integer :: ns, nt, nb, np, lb, it, i, id

        cutoff = 1.0e-14

        ! for XIII polyad of Pi_u symmetry
        energy_loss = 2.755834 / phys_h0
        np = 13
        lb = 1
        it = 0

        ! load fermi polyad coefs
        allocate(coefs(np, np), eloss(np), fermi_vib(np+1, 2*(np+1)))
        allocate(nss(np), nbs(np))
        coefs = 0.0_rp
        eloss = 0.0_rp
        fermi_vib = (0.0_rp, 0.0_rp)

        cfile = '/home/jdvor/projects/CO2/results/figs/vib_wf/not_sorted/vib_states_Pi_u_nt0/polyad_XIII.dt'
        call load_expansion_coefs_for_one_Pi_u_polyad(cfile, np, nss, nbs,&
            & lb, coefs, eloss)
        print *, 'Fermi polyad coefs loaded...'

        model = 'model3'
        variant = 'full'
        ! load model parameters
        call load_model_parameters_from_config(trim(model), all_params, & 
            & path='/home/jdvor/projects/CO2/dynamics/dynamCO2/models')
        call all_params%get_params(trim(variant), model_params) 
        vde_params = model_params%vde_params

        ! grid
        hs1 = (s1_max - s1_min) / (ns1 - 1)
        hs2 = (s2_max - s2_min) / (ns2 - 1)

        xs1 = s1_min / all_params%x0_sym
        xs2 = s1_max / all_params%x0_sym
        r1 = s2_min / all_params%x0_bend
        r2 = s2_max / all_params%x0_bend

        allocate(psi_z(0:ns1-1, 0:ns2-1))
        allocate(fermi_z(0:ns1-1, 0:ns2-1))
        psi_z = (0.0_rp, 0.0_rp)
        fermi_z = (0.0_rp, 0.0_rp)

        ! load wf
        call load_wf_basis_size_from_file(wf_file, ns, nt, nb)
        call precalc_sqrt_for_lho_ops(max(ns, nb, nt) + 10)
        print *, 'ns = ', ns
        print *, 'nt = ', nt
        print *, 'nb = ', nb

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        allocate(psi_pp, mold=psi)
        allocate(vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(psi_vib(0:ns-1, 0:nb-1))

        psi = (0.0_rp, 0.0_rp)
        psi_pp = (0.0_rp, 0.0_rp)

        call load_wf_from_file(wf_file, ele_in, psi)
        ele_out = ele_in - energy_loss

        call extract_sym_part_of_wf('p+', psi, psi_pp)
        call vde_out_one_e_sym(ele_out, 's', psi_pp, vib, vde_params)

        psi_vib(0:ns-1,0:nb-1) = vib(0:ns-1,it,0:nb-1,lb)

        ! eval wf * r on grid
        call eval_vib_fn_x_repr_on_sym_bend_grid_simplified(lb, xs1, xs2, ns1, &
            & r1, r2, ns2, psi_vib, psi_z, cutoff=cutoff, multiply_by_r=.true.) 


        open(newunit=id, file='cs.dt')
        write(id, '(A, F0.4)') '# s1_min = ', s1_min
        write(id, '(A, F0.4)') '# s1_max = ', s1_max
        write(id, '(A, I0)') '# ns1 = ', ns1
        write(id, '(A, F0.4)') '# s2_min = ', s2_min
        write(id, '(A, F0.4)') '# s2_max = ', s2_max
        write(id, '(A, I0)') '# ns2 = ', ns2
        write(id, '(A)') '# eloss (eV),  integral cs (ang^2)'
        do i = 1, np
            ! get final Fermi state
            call get_fermi_vib_wf_Pi_u(i, np, coefs, nss, nbs, fermi_vib)
            ! eval it on grid
            call eval_vib_fn_x_repr_on_sym_bend_grid_simplified(lb, xs1, xs2, ns1, &
                & r1, r2, ns2, fermi_vib, fermi_z, cutoff=cutoff) 
            
            tmat = integrate_trap2D_cmplx(fermi_z * psi_z, hs1, hs2) / &
                & all_params%x0_sym / all_params%x0_bend
            print *, 'state i = ', i, 'tmat = ', tmat
            !print *, 'T = ', vib(nss(i), it, nbs(i), lb)
            cs = 2.0_rp * 2.0_rp * pi**3 / ele_in * phys_a0**2 * abs(tmat)**2
            print *, 'cs = ', cs
            print *
            write(id, *) eloss(i), cs !abs(tmat), abs(vib(nss(i), it, nbs(i), lb))

        end do
        close(id)

    end subroutine calc_cs_for_one_polyad_from_trimmed_wf

    
    subroutine eval_vib_fn_x_repr_on_sym_bend_grid_simplified(lb, xs1, xs2, nxs, &
            & r1, r2, nr, coefs, z, cutoff, multiply_by_r) 
        integer :: lb
        real(rp), intent(in) :: xs1, xs2, r1, r2
        integer, intent(in) :: nxs, nr
        complex(rp), intent(in) :: coefs(0:,0:)
        complex(rp), intent(out) :: z(0:nxs-1, 0:nr-1)
        real(rp), optional, intent(in) :: cutoff
        logical, optional, intent(in) :: multiply_by_r
        real(rp) :: xs, r, s0, r0
        integer :: ixs, ir
        logical :: mult_by_r

        if (present(multiply_by_r)) then
            mult_by_r = multiply_by_r
        else
            mult_by_r = .false.
        end if

        s0 = 1.0_rp
        r0 = 1.0_rp

        z = (0.0_rp, 0.0_rp)
        do ir = 0, nr - 1
            if (nr == 1) then
                r = r1
            else
                r = r1 + ir * (r2 - r1) / (nr - 1)
            end if
            do ixs = 0, nxs - 1
                if (nxs == 1) then
                    xs = xs1
                else
                    xs = xs1 + ixs * (xs2 - xs1) / (nxs - 1)
                end if
                if (mult_by_r) then
                    z(ixs,ir) = r * vib_fn_expansion_x_repr_simplified(coefs, xs, r, &
                        & lb, s0, r0, cutoff)
                else
                    z(ixs,ir) = vib_fn_expansion_x_repr_simplified(coefs, xs, r, &
                        & lb, s0, r0, cutoff)
                end if
            end do
        end do

    end subroutine eval_vib_fn_x_repr_on_sym_bend_grid_simplified


    subroutine load_expansion_coefs_for_one_Pi_u_polyad(filename, np, nss, nbs,&
            & lb, coefs, eloss)
        character(len=*), intent(in) :: filename
        integer, intent(in) :: np
        integer, intent(out) :: nss(np), nbs(np), lb
        real(rp), intent(out) :: coefs(np, np), eloss(np)
        integer :: id, i
        character(len=300) :: c

        eloss = 0.0_rp
        coefs = 0.0_rp
        nss = 0
        nbs = 0
        lb = 1

        open(newunit=id, file=filename)
        read(id, *) c
        do i = 1, np
            read(id, *) c
            read(id, *) eloss(i)
            read(id, *) coefs(:,i)
            nss(i) = i - 1
            nbs(i) = 2 * np + 1 - 2 * i
        end do
        close(id)

    end subroutine load_expansion_coefs_for_one_Pi_u_polyad


    subroutine get_fermi_vib_wf_Pi_u(ip, np, coefs, nss, nbs, vib)
        integer, intent(in) :: ip, np, nss(np), nbs(np)
        real(rp), intent(in) :: coefs(np, np)
        complex(rp), intent(out) :: vib(0:,0:) ! nt = 0
        integer :: i

        vib = (0.0_rp, 0.0_rp)
        do i = 1, np
            !print *, nss(i), nbs(i), coefs(i,ip)
            vib(nss(i), nbs(i)) = vib(nss(i), nbs(i)) + coefs(i,ip)
        end do
        !print *, 'ns = ', nss(ip), 'nb = ', nbs(ip)
        !vib(nss(ip), nbs(ip)) = 1.0_rp

    
    end subroutine get_fermi_vib_wf_Pi_u



end module plot_wf

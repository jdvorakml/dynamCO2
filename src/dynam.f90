module dynam

    ! =========================================================================
    ! Dynamics
    ! =========================================================================
    ! solve (E-H)|psi> = Vde|vib_in> for one initial electron energy and
    ! calculate T-matrix for every accessible final vibrational state
    ! #########################################################################

    use envir
    use basis
    use lho_operators, only: lval
    use model_params, only: neutral_energy
    use hamiltonian
    use iter_methods
    use vde, only: vde_out_one_e_sym
    use wf_tools

    implicit none

    ! settings with default values for dynamics
    type :: TDynamSettings
        ! output unit
        integer :: print_unit_id = stdout_unit
        ! model name
        character(80) :: model_name = 'model1'
        ! model variant
        character(80) :: model_variant = 'full'
         ! number of symmetric stretch basis functions
        integer :: ns = 30
        ! number of asymmetric stretch basis functions
        integer :: nt = 20
        ! number of bending basis functions
        integer :: nb = 60
        ! reduce basis
        logical :: reduce_basis = .false.
        ! symmetry of incoming electron
        ! options - 'p+', 's', 'p-', 'pz', 'p', 'all'
        character(3) :: sym = 'all'
        ! iterative method
        character(80) :: iter_method = 'cocg'
        ! use DirectBendInverse preconditioning
        logical :: use_dbi_prec= .false.
        ! stopping tolerance of iteration method
        ! stop when ||r||/||b|| < tol
        real(rp) :: tol = 1.0e-6_rp
        ! restart tolerance for some iterative methods
        real(rp) :: restart_tol = 1.0e-20_rp
        ! maximum number of iterations for iteration method
        integer :: niter_max = 200 * 1000
        ! print additional info about iteration process
        logical :: info = .true.
        ! save wave function to file
        logical :: save_wf = .true.
        ! name of directory where wave function is saved
        ! it has to exist!
        character(200) :: wf_dirname = '.'
        ! name of the wave function file
        ! if wf_filename = '-1', then create file name that contains
        !  initial electron energy and symmetry
        character(80) :: wf_filename = '-1'
        ! name of directory where T-matrix is saved
        character(200) :: tmat_dirname = '.'
        ! name of the T-matrix file
        ! if tmat_filename = '-1', then create file name that contains
        !  initial electron energy
        character(80) :: tmat_filename = '-1'
    end type TDynamSettings

    contains

    ! run whole calculation for one initial electron energy
    subroutine run_one_energy(ele_in, all_params, settings)
        real(rp), intent(in) :: ele_in
        type(TAllParams), intent(in) :: all_params
        type(TDynamSettings), intent(in) :: settings
        type(TModel) :: model_params
        type(TBasisMask) :: basis_mask
        complex(rp), allocatable :: wf(:,:,:,:,:)
        real(rp) :: time
        integer :: ns, nt, nb, stat, id

        time = tick()
        id = settings%print_unit_id
        write(id, '(A)') repeat('|', 79)
        write(id, '(A)') repeat('v', 79)
        write(id, '(2A, G0.6, A)') repeat(' ', 14), 'DYNAMICS for initial &
            &electron energy ', &
            & ele_in * phys_h0, ' eV'
        write(id, '(A)') repeat('^', 79)
        write(id, '(A)') repeat('|', 79)
        write(id, *) 
        
        write(id, '(A)') 'Dynamics settings:'
        write(id, '(A, I0)') 'ns = ', settings%ns
        write(id, '(A, I0)') 'nt = ', settings%nt
        write(id, '(A, I0)') 'nb = ', settings%nb
        write(id, '(A, L)') 'reduce basis = ', settings%reduce_basis
        write(id, '(2A)') 'model name = ', trim(settings%model_name)
        write(id, '(2A)') 'model variant = ', trim(settings%model_variant)
        write(id, '(2A)') 'symmetry = ', trim(settings%sym)
        write(id, '(2A)') 'iterative method = ', trim(settings%iter_method)
        write(id, '(A, L)') 'use DirectBendInverse preconditioning = ', &
            & settings%use_dbi_prec
        write(id, '(A, G0.6)') 'tol = ', settings%tol
        write(id, '(A, I0)') 'niter_max = ', settings%niter_max
        write(id, '(A, L)') 'info = ', settings%info
        write(id, '(A, L)') 'save_wf = ', settings%save_wf
        write(id, '(2A)') 'wf_dirname = ', trim(settings%wf_dirname)
        write(id, '(2A)') 'tmat_dirname = ', trim(settings%tmat_dirname)
        write(id, *)

        !call get_model_parameters(settings%model_name, &
        !    & settings%model_variant, model_params)

        call all_params%get_params(trim(settings%model_variant), model_params) 

        write(id, '(A)') repeat('-', 79)
        write(id, '(A)') 'Vibrational frequencies of neutral potential'
        write(id, '(A)') repeat('-', 79)
        write(id, '(A, G0.6, A)') 'omg_sym = ', &
            & model_params%omg_sym * phys_h0, ' eV'
        write(id, '(A, G0.6, A)') 'omg_bend = ', &
            & model_params%omg_bend * phys_h0, ' eV'
        write(id, '(A, G0.6, A)') 'omg_asym = ', &
            & model_params%omg_asym * phys_h0, ' eV'
        write(id, '(A)') repeat('#', 79)

        call print_hd_params(model_params%hd_params, id)
        call print_vde_params(model_params%vde_params, id)
        write(id, *)

        flush(id)

        ns = settings%ns
        nt = settings%nt
        nb = settings%nb
        
        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = settings%reduce_basis

        allocate(wf(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        wf = (0.0_rp, 0.0_rp)
        call dynamics(ele_in, wf, model_params, basis_mask, stat, settings)
        call tmatrix(ele_in, wf, model_params, stat, settings)

        deallocate(wf)

        write(id, *)
        write(id, '(A)') repeat('*', 79)
        write(id, '(2A, G0.6, A)') repeat(' ', 14), 'End of dynamics for initial &
            &electron energy ', &
            & ele_in * phys_h0, ' eV'
       
        write(id, '(2A, G0.6, A)') repeat(' ', 16), 'total time = ', tock(time), &
            & ' s'
        if (stat == 0) then
            write(id, '(2A)') repeat(' ', 16), 'result: converged'
        else
            write(id, '(2A)') repeat(' ', 16), 'result: NO CONVERGENCE'
        end if

        write(id, '(A)') repeat('*', 79)
        write(id, *)
        write(id, *)
        write(id, *)
        write(id, *)
        write(id, *)

    end subroutine run_one_energy


    ! solve dynamics for given initial electron energy ele_in
    ! return wave function |psi> = (E-H)^-1*Vde|vib_in>
    ! stat - output flag
    !  if stat = 0, then iteration process has converged
    !  if stat > 0, then iteration process has NOT converged
    subroutine dynamics(ele_in, psi, model_params, basis_mask, stat, settings)
        real(rp), intent(in) :: ele_in
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        type(TModel), intent(in) :: model_params
        type(TBasisMask), intent(in) :: basis_mask
        integer, intent(out) :: stat
        type(TDynamSettings), intent(in) :: settings
        complex(rp), allocatable :: psi_in(:,:,:,:,:)
        complex(rp), allocatable :: psi_in2(:,:,:,:,:)
        complex(rp), allocatable :: psi2(:,:,:,:,:)
        real(rp) :: tot_energy
        type(THamiltonian) :: model
        type(TDirectBendInversePrec) :: dbi_prec
        type(TIterSettings) :: iter_settings
        integer :: id, ns, nt, nb
        character(200) :: path, filename, echar

        id = settings%print_unit_id

        ! basis size
        ns = settings%ns
        nt = settings%nt
        nb = settings%nb

        ! E = ei + Ei
        tot_energy = ele_in + neutral_energy(0, 0, 0, model_params%omg_sym, &
            & model_params%omg_bend, model_params%omg_asym)

        psi = (0.0_rp, 0.0_rp)
        ! initiate (E-H) operator
        call model%init(ns, nt, nb, model_params, basis_mask, &
            & settings%print_unit_id)

        ! get the right hand side Vde|vib_in>
        allocate(psi_in, mold=psi)
        call model%get_initial_state(ele_in, trim(settings%sym), psi_in)

        ! find |psi> = (E-H)^-1 Vde|vib_in>
        iter_settings%print_unit_id = settings%print_unit_id
        iter_settings%tol = settings%tol
        iter_settings%niter_max = settings%niter_max
        iter_settings%info = settings%info
        iter_settings%restart_tol = settings%restart_tol

        ! solve linear system Ax = b
        if (settings%use_dbi_prec) then

            call dbi_prec%init(ns, nt, nb, model_params, &
                & print_unit_id=settings%print_unit_id)
            call dbi_prec%opt_evaluate_matrices(tot_energy)
            call dbi_prec%lu_decomp()

            if (trim(settings%iter_method) == 'cocg') then
                call cocg_solve_sep_sym_prec(model, psi_in, psi, dbi_prec, &
                    & tot_energy, stat, iter_settings)
            else if (trim(settings%iter_method) == 'bicgstab') then
                allocate(psi_in2, mold=psi)
                ! auxiliary vector w
                psi_in2 = psi_in
    
                call bicgstab_solve_sep_sym_prec(model, psi_in, psi, psi_in2, &
                    & dbi_prec, tot_energy, stat, iter_settings)
    
                deallocate(psi_in2)
             else
                stop 'dynamics: Unknown iteration method or DirectBendInverse&
                    & preconditioning is not implemented! STOP'
            end if

        else

            if (trim(settings%iter_method) == 'cocg') then
                call cocg_solve_sep_sym(model, psi_in, psi, tot_energy, stat, &
                    & iter_settings)
    
            else if (trim(settings%iter_method) == 'cocr') then
                call cocr_solve_sep_sym(model, psi_in, psi, tot_energy, stat, &
                    & iter_settings)
    
            else if (trim(settings%iter_method) == 'bicg') then
                allocate(psi_in2, mold=psi)
                allocate(psi2, mold=psi)
    
                ! BiCG simultaneoustly solves A^T* y = c
                ! c
                psi_in2 = psi_in
                ! y 
                psi2 = (0.0_rp, 0.0_rp)
    
                call bicg_solve_sep_sym(model, psi_in, psi, psi_in2, psi2, &
                    & tot_energy, stat, iter_settings)
    
                deallocate(psi_in2, psi2)
    
            else if (trim(settings%iter_method) == 'bicgstab') then
                allocate(psi_in2, mold=psi)
                ! auxiliary vector w
                psi_in2 = psi_in
    
                call bicgstab_solve_sep_sym(model, psi_in, psi, psi_in2, &
                    & tot_energy, stat, iter_settings)
    
                deallocate(psi_in2)
             else
                stop 'dynamics: Unknown iteration method! STOP'
            end if
        end if

        ! save wave function coefficients to file
        if (settings%save_wf) then

            ! generate filename which contains ele_in and sym
            if (settings%wf_filename == '-1') then

                ! convert ele_in to string
                write(echar, '(F0.4)') ele_in * phys_h0
                ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
                ! e.g. ele_in = 0.536, then echar = '.536'
                ! add missing 0 
                if (echar(1:1) == '.') echar = '0' // trim(echar)
                if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
                if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

                filename = 'wf.ei' // trim(echar) // &
                    & 'eV.sym_' // trim(settings%sym) // '.dt'
            else
                filename = trim(settings%wf_filename)
            end if

            ! if iter process does not converge, add info to filename
            if (stat /= 0) filename = trim(filename) // '_NO_CONVERGENCE'

            path = join_paths(settings%wf_dirname, filename)
            write(id, '(3A)') 'Saving wave function to "', &
                & trim(filename), '"'
            call save_wf_to_file(psi, ele_in, trim(path)) 
        end if

        deallocate(psi_in)

    end subroutine dynamics


    ! calculate T-matrix for all accessible final vibrational states
    ! and save the results to file
    ! T-matrix = <vib_f|Vde^*T|psi>
    ! ele_in - initial electron energy
    ! psi - solution of the Schrodinger equation, |psi> = (E-H)^-1*Vde|vib_in>
    ! stat - output flag of iteration process
    !  if stat = 0, then iteration process has converged
    !  if stat > 0, then iteration process has NOT converged
    subroutine tmatrix(ele_in, psi, model_params, stat, settings)
        real(rp), intent(in) :: ele_in
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        type(TModel), intent(in) :: model_params
        integer, intent(in) :: stat
        type(TDynamSettings), intent(in) :: settings
        type(TVdeParams) :: vde_params
        complex(rp), allocatable :: psi_pp(:,:,:,:,:)
        complex(rp), allocatable :: psi_s(:,:,:,:,:)
        complex(rp), allocatable :: psi_pm(:,:,:,:,:)
        complex(rp), allocatable :: psi_pz(:,:,:,:,:)
        complex(rp), allocatable :: vib(:,:,:,:)
        complex(rp) :: tmat(4, 4)
        real(rp) :: tot_energy, ele_out, eloss, time, omg_sym, omg_bend, &
            & omg_asym, en
        character(2) :: e_syms(4), sym_out
        character(200) :: path, filename, echar
        integer :: i, j, is, it, ib, lb, lv, ns_max, nt_max, nb_max, id, &
            & nstates, ns, nt, nb, lb_max, nd, tid

        time = tick()
        id = settings%print_unit_id
        write(id, *)
        write(id, '(A)') repeat('=', 79)
        write(id, '(A, G0.6, A)') 'T-matrix for initial electron energy ', &
            & ele_in * phys_h0, ' eV'
        write(id, '(A)') repeat('=', 79)


        omg_sym = model_params%omg_sym
        omg_bend = model_params%omg_bend
        omg_asym = model_params%omg_asym
        vde_params = model_params%vde_params

        ! E = ei + Ei
        tot_energy = ele_in + neutral_energy(0, 0, 0, omg_sym, &
            & omg_bend, omg_asym)

        tmat = (0.0_rp, 0.0_rp)

        ! basis size
        ns = size(psi, 1) 
        nt = size(psi, 2) 
        nb = size(psi, 3) 
        lb_max = 2
        nd = 3
        
        allocate(psi_pp, mold=psi)
        allocate(psi_s, mold=psi)
        allocate(psi_pm, mold=psi)
        allocate(psi_pz, mold=psi)
        allocate(vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))

        ! extract Pi_u(+), Sigma_g^+, Pi_u(-), and Sigma_u^+ parts from 
        ! the full wave function
        call extract_sym_part_of_wf('p+', psi, psi_pp)
        call extract_sym_part_of_wf('s', psi, psi_s)
        call extract_sym_part_of_wf('p-', psi, psi_pm)
        call extract_sym_part_of_wf('pz', psi, psi_pz)

        ! how many final vib states are accessible?
        ! max number of quanta that leads to ele_out > 0
        ns_max = int(ele_in / omg_sym)
        nt_max = int(ele_in / omg_asym)
        nb_max = int(ele_in / omg_bend)
        
        ns_max = min(ns_max, ns - 1)
        nt_max = min(nt_max, nt - 1)
        nb_max = min(nb_max, nb - 1)

        ! calculate number of possible final states (ele_out > 0)
        nstates = 0
        do ib = 0, nb_max
            lv = lval(ib)
            do lb = -lv, lv, 2
                do it = 0, nt_max
                    do is = 0, ns_max
                        en = neutral_energy(is, it, ib, omg_sym, omg_bend, &
                            & omg_asym)
                        ele_out = tot_energy - en
                        if (ele_out < 0.0_rp) cycle
                        nstates = nstates + 1
                    end do
                end do
            end do
        end do

        ! generate filename which contains ele_in
        if (settings%tmat_filename == '-1') then

            ! convert ele_in to string
            write(echar, '(F0.4)') ele_in * phys_h0
            ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
            ! e.g. ele_in = 0.536, then echar = '.536'
            ! add missing 0 
            if (echar(1:1) == '.') echar = '0' // trim(echar)
            if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
            if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

            filename = 'tmat.ei' // trim(echar) // &
                & 'eV.dt'
        else
            filename = trim(settings%tmat_filename)
        end if


        ! if iter process does not converge, add info to filename
        if (stat /= 0) filename = trim(filename) &
            & // '_NO_CONVERGENCE'

        path = join_paths(settings%tmat_dirname, filename)
        open(newunit=tid, file=trim(path))

        write(id, '(3A)') 'Saving Tmatrix to file "', trim(path), '"'

        write(tid, '(A)') '# T-matrix  of &
            &vibrational excitation of CO2'
        write(tid, '(A)') '# T-matrix T(ef, lf, mf, vf <-- ei, li, mi, vi) is&
            & 4x4 matrix'
        write(tid, '(A)') '#   - columns - partial wave of incoming electron - &
            &p+, s, p-, pz'
        write(tid, '(A)') '#   - rows - partial wave of outgoing electron - &
            &p+, s, p-, pz'
        write(tid, '(A)') '# initial vibrational state = ground state'
        write(tid, '(A)') '# final vibrational states - harmonic states'
        write(tid, '(A)') '# initial electron energy (in atomic units):'
        write(tid, '(E24.16)') ele_in
        write(tid, '(A)') '# basis size ns, nt, nb, lb_max, nd:'
        write(tid, '(5(I0,X))') ns, nt, nb, lb_max, nd
        write(tid, '(A)') '# number of final vibrational states:'
        write(tid, '(I0)') nstates
        write(tid, '(A)') '# data format:'
        write(tid, '(A)') '# final vibrational state (ns, nt, nb, lb)'
        write(tid, '(A)') '# electron energy loss = ei - ef = Ef - Ei&
            & (in atomic units)'
        write(tid, '(A)') '# T_p+<-p+  T_p+<-s  T_p+<-p-  T_p+<-pz'
        write(tid, '(A)') '# T_s<-p+   T_s<-s   T_s<-p-   T_s<-pz'
        write(tid, '(A)') '# T_p-<-p+  T_p-<-s  T_p-<-p-  T_p-<-pz'
        write(tid, '(A)') '# T_pz<-p+  T_pz<-s  T_pz<-p-  T_pz<-pz'
        write(tid, '(A)') '# '

        write(id, '(A, I0)') 'Number of accessible final vibrational &
            &states = ', nstates
        write(id, '(A)') 'Calculating T-matrix for final vibrational state &
            &vf = (ns, nt, nb, lb):'

        ! electron symmetries
        e_syms(1) = 'p+'
        e_syms(2) = 's'
        e_syms(3) = 'p-'
        e_syms(4) = 'pz'

        ! cycles over all accessible final vibrational states
        do ib = 0, nb_max
            lv = lval(ib)
            do lb = -lv, lv, 2
                do it = 0, nt_max
                    do is = 0, ns_max
                        en = neutral_energy(is, it, ib, omg_sym, omg_bend, &
                            & omg_asym)
                        ele_out = tot_energy - en
                        if (ele_out < 0.0_rp) cycle

                        eloss = ele_in - ele_out

                        write(id, '(A, 3(I0, X), I2)') '  (ns, nt, nb, lb) = ', &
                            & is, it, ib, lb

                        ! cycle over outgoing electron symmetries
                        ! <vf|Vde^T*|psi>
                        ! incoming symmetries - columns - index j
                        ! outgoing symmetries - rows - index i
                        do i = 1, 4
                            sym_out = e_syms(i)
                            
                            ! unrolled cycle over incoming electron symmetries
                            ! incoming electron = p+
                            j = 1
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pp, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! incoming electron = s
                            j = 2
                            call vde_out_one_e_sym(ele_out, sym_out, psi_s, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! incoming electron = p-
                            j = 3
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pm, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! incoming electron = pz
                            j = 4
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pz, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)
                        end do

                        write(tid, *)
                        write(tid, '(3(I0, X), I2, X)') is, it, ib, lb
                        write(tid, '(E24.16)') eloss
                        do i = 1, 4
                            do j = 1, 4
                                write(tid, '(2E18.10, 4X)', advance='no') &
                                    & tmat(i,j)
                            end do
                            write(tid, *)
                        end do

                    end do
                end do
            end do
        end do

        close(tid)
        deallocate(psi_pp, psi_s, psi_pm, psi_pz, vib)

        write(id, '(A, G0.6, A)') 'tmatrix: time = ', tock(time), ' s'
        write(id, '(A)') repeat('#', 79)

    end subroutine tmatrix

end module dynam

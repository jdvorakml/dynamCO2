module fermi_tmats

    ! =========================================================================
    ! Calculate T-matrices for Fermi-coupled final vibrational states
    ! =========================================================================
    ! 
    ! #########################################################################
    use envir
    use fermi_tmats_config
    use lho_operators
    use model_params
    use vde
    use wf_tools
    use omp_lib
    implicit none

    integer, private :: ns_max = 40, nb_max = 80, npolyads = 8
    integer, private :: nlines_to_skip = 3
    real(rp), parameter, private :: coef_threshold = 1.0e-12_rp

    type :: TPolyad
        character(len=:), allocatable :: vsym
        integer :: lb
        integer :: nt
        character(len=:), allocatable :: coefs_filename
        contains
        procedure, pass :: init => init_TPolyad
        procedure, pass :: print => print_TPolyad
    end type TPolyad

    type :: TPolyadData
        type(TPolyad) :: polyad
        real(rp), allocatable :: energies(:)
        real(rp), allocatable :: coef_matrix(:,:)
    end type TPolyadData

    contains

    subroutine init_TPolyad(self, vsym, lb, nt, filename)
        class(TPolyad), intent(out) :: self
        character(len=*), intent(in) :: vsym, filename
        integer, intent(in) :: lb, nt

        if (.not. allocated(self%vsym)) allocate(character(1) :: self%vsym)
        self%vsym = vsym
        self%lb = lb
        self%nt = nt
        if (.not. allocated(self%coefs_filename)) then
            allocate(character(1) :: self%coefs_filename)
        end if
        self%coefs_filename = filename

    end subroutine init_TPolyad


    subroutine print_TPolyad(self)
        class(TPolyad), intent(in) :: self

        print '(A, A)', 'vsym = ', self%vsym
        print '(A, I0)', 'lb = ', self%lb
        print '(A, I0)', 'nt = ', self%nt
        print '(A, A)', 'coefs_filename = ', self%coefs_filename

    end subroutine print_TPolyad


    subroutine set_number_of_polyads(model_variant)
        character(len=*), intent(in) :: model_variant

        if (trim(model_variant) == 'full') then
            npolyads = 8
        else if (trim(model_variant) == 'frozen_asym') then
            npolyads = 3
        end if
        print '(3A, I0)', 'set_number_of_polyads: for model_variant = "', &
            & trim(model_variant), '" setting number of polyads to ', npolyads

    end subroutine set_number_of_polyads


    ! return info about Fermi polyads
    subroutine get_polyads(model_variant, polyads)
        character(len=*), intent(in) :: model_variant
        type(TPolyad), intent(out) :: polyads(npolyads)

        if (trim(model_variant) == 'full') then
            call polyads(1)%init('Sigma_g_nt0', 0, 0, 'co2levels_l2=0_n3=0.txt')
            call polyads(2)%init('Sigma_g_nt2', 0, 2, 'co2levels_l2=0_n3=2.txt')
            call polyads(3)%init('Pi_u_nt0', 1, 0, 'co2levels_l2=1_n3=0.txt')
            call polyads(4)%init('Pi_u_nt2', 1, 2, 'co2levels_l2=1_n3=2.txt')
            call polyads(5)%init('Delta_g_nt0', 2, 0, 'co2levels_l2=2_n3=0.txt')
            call polyads(6)%init('Delta_g_nt2', 2, 2, 'co2levels_l2=2_n3=2.txt')
            call polyads(7)%init('Sigma_u_nt1', 0, 1, 'co2levels_l2=0_n3=1.txt')
            call polyads(8)%init('Pi_g_nt1', 1, 1, 'co2levels_l2=1_n3=1.txt')

        else if (trim(model_variant) == 'frozen_asym') then
            call polyads(1)%init('Sigma_g_nt0', 0, 0, 'co2levels_l2=0_n3=0.txt')
            call polyads(2)%init('Pi_u_nt0', 1, 0, 'co2levels_l2=1_n3=0.txt')
            call polyads(3)%init('Delta_g_nt0', 2, 0, 'co2levels_l2=2_n3=0.txt')
        else
            print '(A)', 'get_polyads: Uknown model_variant! STOP'
            stop
        end if

    end subroutine get_polyads

    ! get harmonic state from column index from data provided by Roman Curik
    subroutine get_harmonic_state(polyad, harmonic_index, ns, nt, nb, lb)
        type(TPolyad), intent(in) :: polyad
        integer, intent(in) :: harmonic_index
        integer, intent(out) :: ns, nt, nb, lb
        integer :: j

        nt = polyad%nt
        lb = polyad%lb

        j = 1
        do ns = 0, ns_max
            do nb = lb, nb_max, 2
                if (harmonic_index == j) return
                j = j + 1
            end do
        end do    

    end subroutine get_harmonic_state

    ! get number of harmonic states from data provided by Roman Curik
    integer function get_number_of_harm_states(polyad)
        type(TPolyad), intent(in) :: polyad
        integer :: j, ns, nb, lb

        lb = polyad%lb
        j = 0
        do ns = 0, ns_max
            do nb = lb, nb_max, 2
                j = j + 1
            end do
        end do    
        get_number_of_harm_states = j

    end function get_number_of_harm_states

    ! from coefficients coefs of polyad state expansion into hatmonic state
    !  construct the polyad state vib, i.e.
    !  |polyad_state> = \sum_n c_n * |n>, where |n> are harmonic states
    ! NOTE that our symmetric stretch is defined with -1 wrt the approach of
    !  Chedin79 
    ! thus, it is necessary to change sign of coefficients with odd quanta
    !  of symmetric stretch ns
    subroutine get_anharmonic_vib_wf(polyad, coefs, vib)
        type(TPolyad), intent(in) :: polyad
        real(rp), intent(in) :: coefs(:)
        complex(rp), intent(out) :: vib(0:,0:,0:,-2:)
        real(rp) :: c
        integer :: ns, nt, nb, lb, i, nhstates

        nhstates = size(coefs)

        vib = (0.0_rp, 0.0_rp)

        if (nhstates /= get_number_of_harm_states(polyad)) then
            print '(4A)', 'get_anharmonic_vib_state: Disagreement in number', &
                & ' of harmonic states for polyad = ', trim(polyad%vsym), &
                & '. STOP'
            stop
        end if

        do i = 1, nhstates
            if (abs(coefs(i)) > coef_threshold) then
                call get_harmonic_state(polyad, i, ns, nt, nb, lb)
                c = coefs(i)
                if (mod(ns, 2) == 1) c = -1.0_rp * c
                !print *, '  ', ns, nt, nb, lb, c
                vib(ns, nt, nb, lb) = vib(ns, nt, nb, lb) + c
            else
                cycle
            end if
        end do
            
    end subroutine get_anharmonic_vib_wf

    ! read number of fermi states (nfstates) and number of harmonic
    !  states (nhstates) from expansion coefficient file for given polyad
    ! skip nskips initial lines
    subroutine init_load_polyad_coefs_from_file(coef_dir, polyad, nskips, &
            & nfstates, nhstates)
        character(len=*), intent(in) :: coef_dir
        type(TPolyad), intent(in) :: polyad
        integer, intent(in) :: nskips
        integer, intent(out) :: nfstates, nhstates
        logical :: fexist
        character(len=:), allocatable :: filename
        integer :: id, io

        nhstates = get_number_of_harm_states(polyad)

        allocate(character(len=1) :: filename)
        filename = join_paths(trim(coef_dir), trim(polyad%coefs_filename))
        inquire(file=filename, exist=fexist)

        if (fexist) then
            open(newunit=id, file=filename)
            nfstates = 0
            do
                read(id, *, iostat=io)
                if (io /= 0) exit
                nfstates = nfstates + 1
            end do
            close(id)

            nfstates = nfstates - nskips

        else
            print '(5A)', 'init_load_polyad_coefs_from_file: file "', &
                & trim(filename), '" with expansion coefficients for polyad ',&
                & trim(polyad%vsym), ' does not exist! STOP'
            stop
        end if

    end subroutine init_load_polyad_coefs_from_file

    ! load fermi states energies and expansion coefficients from file
    ! NOTE that coef_matrix is matrix of size nhstates x nfstates, i.e.
    !  data are tranposed wrt the file
    subroutine load_polyad_coefs_from_file(coef_dir, polyad, nskips, en, &
            & coef_matrix)
        character(len=*), intent(in) :: coef_dir
        type(TPolyad), intent(in) :: polyad
        integer, intent(in) :: nskips
        real(rp), intent(out) :: en(:), coef_matrix(:,:)
        real(rp) :: hlp
        character(len=:), allocatable :: filename
        character(len=1000) :: c
        integer :: id, nfstates, nhstates, i, j

        nfstates = size(en)
        nhstates = size(coef_matrix, 1)

        allocate(character(len=1) :: filename)
        filename = join_paths(trim(coef_dir), trim(polyad%coefs_filename))

        open(newunit=id, file=filename)
        do i = 1, nskips
            read(id, *) c
        end do

        do i = 1, nfstates
            read(id,*) j, hlp, en(i), coef_matrix(:,i)
        end do
        close(id)

        en = en / phys_h0

    end subroutine load_polyad_coefs_from_file

    
    subroutine load_scattering_wf(dirname, ele_in, psi, skip, print_unit_id)
        character(len=*), intent(in) :: dirname
        real(rp), intent(inout) :: ele_in
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        logical, intent(out) :: skip
        integer, optional, intent(in) :: print_unit_id
        character(len=:), allocatable :: filename
        character(20) :: echar
        integer :: id
        logical :: fexist 

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        allocate(character(len=1) :: filename)
        psi = (0.0_rp, 0.0_rp)

        ! convert ele_in to string
        write(echar, '(F0.4)') ele_in * phys_h0
        ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
        ! e.g. ele_in = 0.536, then echar = '.536'
        ! add missing 0 
        if (echar(1:1) == '.') echar = '0' // trim(echar)
        if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
        if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

        filename = 'wf.ei' // trim(echar) // 'eV.sym_all.dt'
        filename = join_paths(dirname, filename)

        inquire(file=filename, exist=fexist)
        if (fexist) then
            skip = .false.
            call load_wf_from_file(filename, ele_in, psi, id)
        else
            skip = .true.
        end if

    end subroutine load_scattering_wf


    subroutine calc_fermi_tmatrices(config)
        type(TFermiTmatsConfig), intent(in) :: config
        type(TPolyad), allocatable :: polyads(:)
        type(TPolyadData), allocatable :: polyad_data(:)
        type(TAllParams) :: all_params
        type(TModel) :: model_params
        type(TVdeParams) :: vde_params
        real(rp) :: emin, emax, ele_in, elapsed_time
        integer :: i, ne, ns, nt, nb, nfstates, nhstates, &
            & nthreads, thread_id, j, id
        character(200) :: logfile, cthread

        elapsed_time = tick()
        
        ne = config%ele_in_n
        emin = config%ele_in_min / phys_h0
        emax = config%ele_in_max / phys_h0

        ns = config%ns
        nt = config%nt
        nb = config%nb
        call precalc_sqrt_for_lho_ops(max(ns, nt, nb) + 10)

        write(*, *)
        write(*, '(A)') repeat('=', 79)
        write(*, '(A, G0.6, A)') 'Calculating T-matrices to final ', &
            & 'Fermi-coupled vibrational states'
        write(*, '(A)') repeat('=', 79)
        print '(A,G0.6,A)', '  minimal electron energy = ', emin * phys_h0, &
            & ' eV'
        print '(A,G0.6,A)', '  maximum electron energy = ', emax * phys_h0, & 
            & ' eV'
        print '(A, I0)', '  number of electron energies = ', ne
        print *
        print '(2A)', 'model = ', trim(config%model_name)
        print '(2A)', 'model variant = ', trim(config%model_variant)
        print *
        write(*, '(A, I0)') 'ns = ', ns
        write(*, '(A, I0)') 'nt = ', nt
        write(*, '(A, I0)') 'nb = ', nb
        print *
        print '(2A)', 'output directory = ', trim(config%output_dir)


        ! load model parameters
        call load_model_parameters_from_config(config%model_name, &
            & all_params, path=config%model_dir_path)
        call all_params%get_params(trim(config%model_variant), model_params) 
        vde_params = model_params%vde_params

        ! load fermi states energies and coefs from files
        call set_number_of_polyads(config%model_variant)
        allocate(polyads(npolyads))
        allocate(polyad_data(npolyads))
        call get_polyads(config%model_variant, polyads)

        do i = 1, npolyads
            write(*, '(3A)') 'Loading energies and expansion coefficients ', &
                'for polyad ', trim(polyads(i)%vsym)
            write(*, '(5A)') '  from file "', trim(polyads(i)%coefs_filename),&
                & '" in directory "', trim(config%coefs_dir), '"'
            call init_load_polyad_coefs_from_file(trim(config%coefs_dir), &
                & polyads(i), nlines_to_skip, nfstates, nhstates)

            polyad_data(i)%polyad = polyads(i)
            if (allocated(polyad_data(i)%energies)) then
                deallocate(polyad_data(i)%energies)
            end if
            allocate(polyad_data(i)%energies(nfstates))
            if (allocated(polyad_data(i)%coef_matrix)) then
                deallocate(polyad_data(i)%coef_matrix)
            end if
            allocate(polyad_data(i)%coef_matrix(nhstates, nfstates))

            call load_polyad_coefs_from_file(trim(config%coefs_dir), &
                & polyads(i), nlines_to_skip, polyad_data(i)%energies, &
                & polyad_data(i)%coef_matrix)

        end do

        ! parallelization over initial electron energies
        thread_id = 0
        nthreads = 1
        j = 0
        !$omp parallel default(none) &
        !$omp & private(i, ele_in, cthread, logfile, id) &
        !$omp & firstprivate(emin, emax, ne, nthreads, thread_id) &
        !$omp & shared(config, j, vde_params, polyad_data)

        ! get number of threads
        !$ nthreads = omp_get_num_threads()
        ! get thread id
        !$ thread_id = omp_get_thread_num()

        !$omp single
        print '(A, I0)', 'NUMBER OF THREADS = ', nthreads
        print *
        print '(A)', 'Creating logfiles:'
        !$omp end single

        ! create logfiles for each thread
        write(cthread, '(I0)') thread_id
        logfile = 'ftmats_log_thread' // trim(cthread) // '.txt'
        !logfile = join_paths(trim(config%calc_dir), logfile)
        print '(2A)', '  ', trim(logfile)

        open(newunit=id, file=logfile)

        !$omp barrier
        !$omp single
        print *
        !$omp end single

        !$omp do schedule(dynamic, 1)
        ! loop over initial electron energies
        do i = 1, ne
            if (ne == 1) then
                ele_in = emin
            else
                ele_in = emin + (i - 1) * (emax - emin) / (ne - 1)
            end if

            print '(A, I0, A, I0, A, I0, A, G0.4, A)', 'THREAD ', thread_id, &
                & ': RUNNING [', i, '/', ne, '] ele_in = ', ele_in * phys_h0,&
                & ' eV'
            flush(stdout_unit)

            call calc_fermi_tmatrices_for_one_ein(ele_in, vde_params, &
                & polyad_data, config, id)

            j = j + 1
            print '(A, I0, A, I0, A)', 'CALCULATED [', j, '/', ne, ']'
            flush(stdout_unit)

        end do
        !$omp end do

        close(id)
        !$omp end parallel

        ! deallocate
        do i = 1, npolyads
            deallocate(polyad_data(i)%energies)
            deallocate(polyad_data(i)%coef_matrix)
        end do

        deallocate(polyads)
        deallocate(polyad_data)

        print *
        print '(A, G0.6, A)', 'TOTAL ELAPSED TIME = ', tock(elapsed_time), ' s'
        write(*, '(A)') repeat('#', 79)


    end subroutine calc_fermi_tmatrices



    subroutine calc_fermi_tmatrices_for_one_ein(ele_in, vde_params, &
            & polyad_data, config, print_unit_id)
        real(rp), intent(inout) :: ele_in
        type(TVdeParams), intent(in) :: vde_params
        type(TPolyadData), intent(in):: polyad_data(:)
        type(TFermiTmatsConfig), intent(in) :: config
        integer, optional, intent(in) :: print_unit_id
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi_pp(:,:,:,:,:)
        complex(rp), allocatable :: psi_s(:,:,:,:,:)
        complex(rp), allocatable :: psi_pm(:,:,:,:,:)
        complex(rp), allocatable :: psi_pz(:,:,:,:,:)
        complex(rp), allocatable :: scatt_vib(:,:,:,:)
        complex(rp), allocatable :: final_vib(:,:,:,:)
        complex(rp) :: tmat(4, 4)
        real(rp) :: ele_out, evf, elapsed_time
        integer :: i, ns, nt, nb, ip, tid, ivf, j, id
        character(200) :: path, filename, echar
        character(30) :: cvf, vf_label
        character(2) :: e_syms(4), sym_out
        logical :: skip_ein

        elapsed_time = tick()

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        ns = config%ns
        nt = config%nt
        nb = config%nb

        ! wfs
        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))
        allocate(psi_pp, mold=psi)
        allocate(psi_s, mold=psi)
        allocate(psi_pm, mold=psi)
        allocate(psi_pz, mold=psi)
        allocate(scatt_vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        allocate(final_vib(0:ns-1, 0:nt-1, 0:nb-1, -2:2))

        ! electron symmetries
        e_syms(1) = 'p+'
        e_syms(2) = 's'
        e_syms(3) = 'p-'
        e_syms(4) = 'pz'

        write(id,*)
        write(id, '(A)') repeat('-', 79)
        write(id, '(A, F0.4, A)') 'Initial electron energy = ', &
            & ele_in * phys_h0, ' eV'
        write(id, '(A)') repeat('-', 79)

        ! load scattering wave function from file
        call load_scattering_wf(trim(config%wf_dir), ele_in, psi, skip_ein, &
            & id)
        if (skip_ein) then
            write(id, '(A, F0.6, A)') 'Skipping initial electron energy ', &
                & ele_in * phys_h0, ' eV, no wf file'
            return
        end if

        ! extract Pi_u(+), Sigma_g^+, Pi_u(-), and Sigma_u^+ parts from 
        ! the full wave function
        call extract_sym_part_of_wf('p+', psi, psi_pp)
        call extract_sym_part_of_wf('s', psi, psi_s)
        call extract_sym_part_of_wf('p-', psi, psi_pm)
        call extract_sym_part_of_wf('pz', psi, psi_pz)

        ! generate filename which contains ele_in
        ! convert ele_in to string
        write(echar, '(F0.4)') ele_in * phys_h0
        ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
        ! e.g. ele_in = 0.536, then echar = '.536'
        ! add missing 0 
        if (echar(1:1) == '.') echar = '0' // trim(echar)
        if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
        if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

        filename = 'fermi_tmat.ei' // trim(echar) // &
            & 'eV.dt'

        path = join_paths(config%output_dir, filename)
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
        write(tid, '(2A)') '# final vibrational states - Fermi-coupled ', &
            & 'polyad states'
        write(tid, '(A)') '# initial electron energy (in atomic units):'
        write(tid, '(E24.16)') ele_in
        write(tid, '(A)') '# basis size ns, nt, nb, lb_max, nd:'
        write(tid, '(5(I0,X))') ns, nt, nb, 2, 3
        write(tid, '(A)') '# data format:'
        write(tid, '(A)') '# final vibrational state'
        write(tid, '(A)') '# electron energy loss = ei - ef = Ef - Ei&
            & (in atomic units)'
        write(tid, '(A)') '# T_p+<-p+  T_p+<-s  T_p+<-p-  T_p+<-pz'
        write(tid, '(A)') '# T_s<-p+   T_s<-s   T_s<-p-   T_s<-pz'
        write(tid, '(A)') '# T_p-<-p+  T_p-<-s  T_p-<-p-  T_p-<-pz'
        write(tid, '(A)') '# T_pz<-p+  T_pz<-s  T_pz<-p-  T_pz<-pz'
        write(tid, '(A)') '# '

        ! loop over Fermi polyads
        do ip = 1, npolyads

            write(id,*)
            write(id, '(2A)') 'Fermi polyad = ', &
                & trim(polyad_data(ip)%polyad%vsym)
            flush(id)

            ! loop over states in Fermi polyad
            do ivf = 1, size(polyad_data(ip)%energies)

                write(cvf, '(I0)') ivf
                vf_label = 'FR ' // trim(cvf) // ' ' // &
                    & trim(polyad_data(ip)%polyad%vsym)
                
                ! energy of final Fermi state
                evf = polyad_data(ip)%energies(ivf)

                ele_out = ele_in - evf
                if (ele_out < 0.0_rp) exit

                write(id, '(2A)') '  ', vf_label

                call get_anharmonic_vib_wf(polyad_data(ip)%polyad, &
                    & polyad_data(ip)%coef_matrix(:,ivf), final_vib)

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
                        scatt_vib, vde_params)
                    tmat(i,j) = vib_dot_product(final_vib, scatt_vib)

                    ! incoming electron = s
                    j = 2
                    call vde_out_one_e_sym(ele_out, sym_out, psi_s, &
                        scatt_vib, vde_params)
                    tmat(i,j) = vib_dot_product(final_vib, scatt_vib)

                    ! incoming electron = p-
                    j = 3
                    call vde_out_one_e_sym(ele_out, sym_out, psi_pm, &
                        scatt_vib, vde_params)
                    tmat(i,j) = vib_dot_product(final_vib, scatt_vib)

                    ! incoming electron = pz
                    j = 4
                    call vde_out_one_e_sym(ele_out, sym_out, psi_pz, &
                        scatt_vib, vde_params)
                    tmat(i,j) = vib_dot_product(final_vib, scatt_vib)
                end do

                write(tid, *)
                write(tid, '(A)') vf_label
                write(tid, '(E24.16)') evf
                do i = 1, 4
                    do j = 1, 4
                        write(tid, '(2E18.10, 4X)', advance='no') &
                            & tmat(i,j)
                    end do
                    write(tid, *)
                end do

            end do
        end do
        close(tid)
        
        deallocate(psi)
        deallocate(psi_pp, psi_s, psi_pm, psi_pz, scatt_vib, final_vib)

        print *
        write(id, '(A, G0.6, A)') 'ELAPSED TIME = ', tock(elapsed_time), ' s'
        write(id, '(A)') repeat('#', 79)


    end subroutine calc_fermi_tmatrices_for_one_ein


end module fermi_tmats

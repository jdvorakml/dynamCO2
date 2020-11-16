module dynam

    ! =========================================================================
    ! Dynamics
    ! =========================================================================

    use envir
    use lho_operators, only: lval
    use model_params, only: neutral_energy
    use hamiltonian
    use iter_methods
    use vde, only: vde_out_one_e_sym
    use wf_tools

    implicit none


    ! TODO use only one settings for dynamics and Tmat


    ! settings with default values for dynamics
    type :: TDynamSettings
        ! symmetry of incoming electron
        ! options - 'p+', 's', 'p-', 'pz', 'p', 'all'
        character(3) :: sym = 'all'
        ! stopping tolerance of iteration method
        ! stop when ||r||/||b|| < tol
        real(rp) :: tol = 1.0e-6_rp
        ! maximum number of iterations for iteration method
        integer :: niter_max = 200 * 1000
        ! print additional info about iteration process
        logical :: info = .true.
        ! save wave function coefficients to file
        logical :: save_psi = .true.
        ! name of directory where wf should be saved
        ! it has to exist!
        character(80) :: dirname = '.'
        ! name of the file with wf coefs
        ! if filename = '-1', then create filename which contains
        !  initial electron energy and symmetry
        character(80) :: filename = '-1'

        contains
            procedure, pass :: print => print_TDynamSettings
    end type TDynamSettings


    type :: TTmatSettings
        integer :: iter_stat = -1
        character(80) :: dirname = '.'
        character(80) :: filename = '-1'
    end type TTmatSettings

    contains

    subroutine print_TDynamSettings(self)
        class(TDynamSettings), intent(in) :: self

        print '(A)', 'Dynamics settings:'
        print '(2A)', '  symmetry = ', self%sym
        print '(A, G0.6)', '  tol = ', self%tol
        print '(A, I0)', '  niter_max = ', self%niter_max
        print '(A, L)', '  info = ', self%info
        print '(A, L)', '  save_psi = ', self%save_psi
        print '(2A)', '  dirname = ', self%dirname
        print '(2A)', '  filename = ', self%filename
        print *

    end subroutine print_TDynamSettings

    ! join paths a and b
    ! if path a does not end with /, then / is added
    function join_paths(a, b) result(ab)
        character(*), intent(in) :: a, b
        character(len(trim(a))+len(trim(b))+5) :: ab
        integer :: n

        n = len(trim(a))

        if (a(n:n) == '/') then
            ab = trim(a) // trim(b)
        else
            ab = trim(a) // '/' // trim(b)
        end if

    end function join_paths


    ! solve dynamics for given initial electron energy ele_in
    ! return wave function psi 
    subroutine dynamics(ele_in, psi, stat, settings)
        real(rp), intent(in) :: ele_in
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        integer, intent(out) :: stat
        type(TDynamSettings), intent(in) :: settings
        complex(rp), allocatable :: psi_in(:,:,:,:,:)
        real(rp) :: tot_energy, time
        type(THamiltonian) :: model
        integer :: ns, nt, nb
        character(200) :: path, filename, echar

        time = tick()

        print *
        print *
        print '(A)', repeat('=', 79)
        print '(A)', repeat('=', 79)
        print '(A, G0.6, A)', 'DYNAMICS for initial electron energy ', &
            & ele_in * phys_h0, ' eV'
        print '(A)', repeat('=', 79)
        print '(A)', repeat('=', 79)
        
        call settings%print

        ! basis size
        ns = size(psi, 1)
        nt = size(psi, 2)
        nb = size(psi, 3)

       ! E = ei + Ei
        tot_energy = ele_in + neutral_energy(0, 0, 0)

        psi = (0.0_rp, 0.0_rp)
        call model%init(ns, nt, nb)

        allocate(psi_in, mold=psi)
        call model%get_initial_state(ele_in, trim(settings%sym), psi_in)

        ! find |psi> = (E-H)^-1 Vde|vib_in>
        call cocg_solve_sep_sym(model, psi_in, psi, tot_energy, &
            & tol=settings%tol, niter_max=settings%niter_max, &
            & info=settings%info, stat=stat)

        ! save wave function coefficients to file
        if (settings%save_psi) then

            ! generate filename which contains ele_in and sym
            if (settings%filename == '-1') then

                ! convert ele_in to string
                write(echar, '(F0.6)') ele_in * phys_h0
                ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
                ! e.g. ele_in = 0.536, then echar = '.536'
                ! add missing 0 
                if (echar(1:1) == '.') echar = '0' // trim(echar)
                if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
                if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

                filename = 'wf.ei' // trim(echar) // &
                    & 'eV.sym_' // trim(settings%sym) // '.dt'
            else
                filename = trim(settings%filename)
            end if

            ! if iter process does not converge, add info to filename
            if (stat /= 0) filename = trim(filename) // '_NO_CONVERGENCE'

            path = join_paths(settings%dirname, filename)
            call save_wf_to_file(psi, ele_in, trim(path)) 
        end if

        deallocate(psi_in)

        print *
        print *
        print '(A)', repeat('#', 79)
        print '(A, G0.6, A)', 'End of dynamics for initial electron energy ', &
            & ele_in * phys_h0, ' eV'
       
        print '(A, G0.6, A)', '  time = ', tock(time), ' s'
        if (stat == 0) then
            print '(A)', ' result: converged'
        else
            print '(A)', '  result: NO CONVERGENCE'
        end if

        print '(A)', repeat('#', 79)

    end subroutine dynamics


    subroutine tmatrix(ele_in, psi, settings)
        real(rp), intent(in) :: ele_in
        complex(rp), intent(in) :: psi(0:,0:,0:,-2:,:)
        type(TTmatSettings), intent(in) :: settings
        complex(rp), allocatable :: psi_pp(:,:,:,:,:)
        complex(rp), allocatable :: psi_s(:,:,:,:,:)
        complex(rp), allocatable :: psi_pm(:,:,:,:,:)
        complex(rp), allocatable :: psi_pz(:,:,:,:,:)
        complex(rp), allocatable :: vib(:,:,:,:)
        complex(rp) :: tmat(4, 4)
        real(rp) :: tot_energy, ele_out, time
        type(TVdeParams) :: vde_params
        character(2) :: e_syms(4), sym_out
        character(200) :: path, filename, echar
        integer :: i, j, is, it, ib, lb, lv, ns_max, nt_max, nb_max, id, &
            & nstates, ns, nt, nb, lb_max, nd

        time = tick()
        print *
        print '(A)', repeat('=', 79)
        print '(A, G0.6, A)', 'TMATRIX for initial electron energy ', &
            & ele_in * phys_h0, ' eV'
        print '(A)', repeat('=', 79)
 
        tot_energy = ele_in + neutral_energy(0, 0, 0)

        tmat = (0.0_rp, 0.0_rp)
        call init_vde_params(vde_params)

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

        call extract_sym_part_of_wf('p+', psi, psi_pp)
        call extract_sym_part_of_wf('s', psi, psi_s)
        call extract_sym_part_of_wf('p-', psi, psi_pm)
        call extract_sym_part_of_wf('pz', psi, psi_pz)

        ! electron symmetries
        e_syms(1) = 'p+'
        e_syms(2) = 's'
        e_syms(3) = 'p-'
        e_syms(4) = 'pz'

        ! 
        ns_max = int(ele_in / OMG_SYM)
        nt_max = int(ele_in / OMG_ASYM)
        nb_max = int(ele_in / OMG_BEND)

        ! calculate number of possible final states (ele_out > 0)
        nstates = 0
        do ib = 0, nb_max
            lv = lval(ib)
            do lb = -lv, lv, 2
                do it = 0, nt_max
                    do is = 0, ns_max
                        ele_out = tot_energy - neutral_energy(is, it, ib)
                        if (ele_out < 0.0_rp) cycle
                        nstates = nstates + 1
                    end do
                end do
            end do
        end do


        ! generate filename which contains ele_in
        if (settings%filename == '-1') then

            ! convert ele_in to string
            write(echar, '(F0.6)') ele_in * phys_h0
            ! if ele_in < 1.0, leading zero is omitted with format F0.6, 
            ! e.g. ele_in = 0.536, then echar = '.536'
            ! add missing 0 
            if (echar(1:1) == '.') echar = '0' // trim(echar)
            if (echar(1:2) == '+.') echar = '+0.' // trim(echar(3:))
            if (echar(1:2) == '-.') echar = '-0.' // trim(echar(3:))

            filename = 'tmat.ei' // trim(echar) // &
                & 'eV.dt'
        else
            filename = trim(settings%filename)
        end if


        ! if iter process does not converge, add info to filename
        if (settings%iter_stat /= 0) filename = trim(filename) &
            & // '_NO_CONVERGENCE'

        path = join_paths(settings%dirname, filename)
        open(newunit=id, file=trim(path))

        print '(3A)', 'Saving Tmatrix to file "', trim(path), '"'

        write(id, '(A)') '# T-matrix  of &
            &vibrational excitation of CO2'
        write(id, '(A)') '# T-matrix T(ef, lf, mf, vf <-- ei, li, mi, vi) is&
            & 4x4 matrix'
        write(id, '(A)') '#   - columns - partial wave of incoming electron - &
            &p+, s, p-, pz'
        write(id, '(A)') '#   - rows - partial wave of outgoing electron - &
            &p+, s, p-, pz'
        write(id, '(A)') '# initial vibrational state = ground state'
        write(id, '(A)') '# final vibrational states - harmonic states'
        write(id, '(A)') '# initial electron energy (in atomic units):'
        write(id, '(E24.16)') ele_in
        write(id, '(A)') '# basis size ns, nt, nb, lb_max, nd:'
        write(id, '(5(I0,X))') ns, nt, nb, lb_max, nd
        write(id, '(A)') '# number of final vibrational states:'
        write(id, '(I0)') nstates
        write(id, '(A)') '# data format:'
        write(id, '(A)') '# final vibrational state (ns, nt, nb, lb)'
        write(id, '(A)') '# final electron energy (in atomic units)'
        write(id, '(A)') '# T_p+_p+  T_p+_s  T_p+_p-  T_p+_pz'
        write(id, '(A)') '# T_s_p+   T_s_s   T_s_p-   T_s_pz'
        write(id, '(A)') '# T_p-_p+  T_p-_s  T_p-_p-  T_p-_pz'
        write(id, '(A)') '# T_pz_p+  T_pz_s  T_pz_p-  T_pz_pz'
        write(id, '(A)') '# '

        print '(A)', 'Calculating T-matrix for final vibrational state &
            &vf = (ns, nt, nb, lb):'
        do ib = 0, nb_max
            lv = lval(ib)
            do lb = -lv, lv, 2
                do it = 0, nt_max
                    do is = 0, ns_max
                        ele_out = tot_energy - neutral_energy(is, it, ib)
                        if (ele_out < 0.0_rp) cycle

                        print '(A, 3(I0, X), I2)', '  (ns, nt, nb, lb) = ', &
                            & is, it, ib, lb

                        do i = 1, 4
                            sym_out = e_syms(i)
                            ! in symmetry = p+
                            j = 1
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pp, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! in symmetry = s
                            j = 2
                            call vde_out_one_e_sym(ele_out, sym_out, psi_s, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! in symmetry = p-
                            j = 3
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pm, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)

                            ! in symmetry = pz
                            j = 4
                            call vde_out_one_e_sym(ele_out, sym_out, psi_pz, &
                                vib, vde_params)
                            tmat(i,j) = vib(is, it, ib, lb)
                        end do

                        write(id, *)
                        write(id, '(3(I0, X), I2, X)') is, it, ib, lb
                        write(id, '(E24.16)') ele_out
                        do i = 1, 4
                            do j = 1, 4
                                write(id, '(2E18.10, 4X)', advance='no') &
                                    & tmat(i,j)
                            end do
                            write(id, *)
                        end do

                    end do
                end do
            end do
        end do

    !    time = tick()
    !    do ib = 0, nb_max
    !        lv = lval(ib)
    !        do lb = -lv, lv, 2
    !            do it = 0, nt_max
    !                do is = 0, ns_max
    !                    print *, is, it, ib, lb
    !                    tmat = (0.0_rp, 0.0_rp)
    !                    ele_out = tot_energy - neutral_energy(is, it, ib)
    !                    if (ele_out < 0.0_rp) cycle

    !                    do j = 1, 4
    !                        sym_in = e_syms(j)
    !                        call extract_sym_part_of_wf(sym_in, psi, pp)
    !                        ! cycle over 
    !                        do i = 1, 4
    !                            sym_out = e_syms(i)
    !                            call vde_out_one_e_sym(ele_out, sym_out, pp, &
    !                                vib, vde_params)

    !                            tmat(i,j) = vib(is, it, ib, lb)
    !                        end do
    !                    end do


    !                end do
    !            end do
    !        end do
    !    end do
    !    print *, 'TIME = ', tock(time)

        print '(A)', repeat('#', 79)
        print '(A, G0.6, A)', 'End of Tmatrix for initial electron energy ', &
            & ele_in * phys_h0, ' eV'
       
        print '(A, G0.6, A)', '  time = ', tock(time), ' s'
        print '(A)', repeat('#', 79)

 
        close(id)

        deallocate(psi_pp, psi_s, psi_pm, psi_pz, vib)

    end subroutine tmatrix





end module dynam

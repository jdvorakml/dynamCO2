module dynam

    ! =========================================================================
    ! Dynamics
    ! =========================================================================

    use envir
    use model_params, only: neutral_energy
    use hamiltonian
    use iter_methods
    use wf_tools

    implicit none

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
    subroutine dynamics(ele_in, psi, settings)
        real(rp), intent(in) :: ele_in
        complex(rp), intent(out) :: psi(0:,0:,0:,-2:,:)
        type(TDynamSettings), intent(in) :: settings
        complex(rp), allocatable :: psi_in(:,:,:,:,:)
        real(rp) :: tot_energy
        type(THamiltonian) :: model
        integer :: ns, nt, nb, stat
        character(200) :: path, filename, echar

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
        
        if (stat == 0) then
            print '(A)', ' result: converged'
        else
            print '(A)', '  result: NO CONVERGENCE'
        end if

        print '(A)', repeat('#', 79)

    end subroutine dynamics

end module dynam

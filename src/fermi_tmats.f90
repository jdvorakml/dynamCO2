module fermi_tmats

    ! =========================================================================
    ! Calculate T-matrices for Fermi-coupled final vibrational states
    ! =========================================================================
    ! 
    ! #########################################################################
    use envir
    use fermi_tmats_config
    implicit none

    integer, parameter, private :: ns_max = 40, nb_max = 80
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


    ! return info about Fermi polyads
    subroutine get_polyads(polyads)
        type(TPolyad), intent(out) :: polyads(8)

        call polyads(1)%init('Sigma_g_nt0', 0, 0, 'co2levels_l2=0_n3=0.txt')
        call polyads(2)%init('Sigma_g_nt2', 0, 2, 'co2levels_l2=0_n3=2.txt')
        call polyads(3)%init('Pi_u_nt0', 1, 0, 'co2levels_l2=1_n3=0.txt')
        call polyads(4)%init('Pi_u_nt2', 1, 2, 'co2levels_l2=1_n3=2.txt')
        call polyads(5)%init('Delta_g_nt0', 2, 0, 'co2levels_l2=2_n3=0.txt')
        call polyads(6)%init('Delta_g_nt2', 2, 2, 'co2levels_l2=2_n3=2.txt')
        call polyads(7)%init('Sigma_u_ntu', 0, 1, 'co2levels_l2=0_n3=1.txt')
        call polyads(8)%init('Pi_g_nt1', 1, 1, 'co2levels_l2=1_n3=1.txt')

    end subroutine get_polyads

    ! get harmonic state from column index from data provided by Roman Curik
    subroutine get_column_state(polyad, column_index, ns, nt, nb, lb)
        type(TPolyad), intent(in) :: polyad
        integer, intent(in) :: column_index
        integer, intent(out) :: ns, nt, nb, lb
        integer :: j

        nt = polyad%nt
        lb = polyad%lb

        j = 1
        do ns = 0, ns_max
            do nb = lb, nb_max, 2
                if (column_index == j) return
                j = j + 1
            end do
        end do    

    end subroutine get_column_state

    ! get number of columns from data provided by Roman Curik
    integer function get_number_of_columns(polyad)
        type(TPolyad), intent(in) :: polyad
        integer :: j, ns, nb, lb

        lb = polyad%lb

        j = 0
        do ns = 0, ns_max
            do nb = lb, nb_max, 2
                j = j + 1
            end do
        end do    
        get_number_of_columns = j

    end function get_number_of_columns

    ! from coefficients coefs of polyad state expansion into hatmonic state
    !  construct the polyad state vib, i.e.
    !  |polyad_state> = \sum_n c_n * |n>, where |n> are harmonic states
    subroutine get_anharmonic_vib_state(polyad, coefs, vib)
        type(TPolyad), intent(in) :: polyad
        real(rp), intent(in) :: coefs(:)
        complex(rp), intent(out) :: vib(0:,0:,0:,-2:)
        integer :: ns, nt, nb, lb, i, ncolumns

        ncolumns = size(coefs)

        vib = (0.0_rp, 0.0_rp)

        if (ncolumns /= get_number_of_columns(polyad)) then
            print '(4A)', 'get_anharmonic_vib_state: Disagreement in number', &
                & ' of columns for polyad = ', trim(polyad%vsym), '. STOP'
            stop
        end if

        do i = 1, ncolumns
            if (abs(coefs(i)) > coef_threshold) then
                call get_column_state(polyad, i, ns, nt, nb, lb)
                vib(ns, nt, nb, lb) = vib(ns, nt, nb, lb) + coefs(i)
            else
                cycle
            end if
        end do
            
    end subroutine get_anharmonic_vib_state


    subroutine load_polyad_coefs_from_file(filename, en, coef_mat)
        character(len=*), intent(in) :: filename


    
    subroutine calc_fermi_tmatrices(config)
        type(TFermiTmatsConfig), intent(in) :: config

    end subroutine calc_fermi_tmatrices




end module fermi_tmats

module test_fermi_tmats

    use envir
    use fermi_tmats
    use fermi_tmats_config
    use zofu
    implicit none


    contains

  !  subroutine test_s(test)
  !      class(unit_test_type), intent(inout) :: test
  !      type(TPolyad), allocatable :: polyads(:)
  !      integer :: i, ns, nt, nb, lb, p, nfstates, nhstates, nskips, npolyads
  !      type(TFermiTmatsConfig) :: config
  !      character(len=:), allocatable :: dirname
  !      real(rp), allocatable :: en(:), coef_matrix(:,:)

  !      allocate(character(len=1) :: dirname)

  !      call set_number_of_polyads('frozen_asym')
  !      npolyads = 3
  !      allocate(polyads(npolyads))
  !      call get_polyads('frozen_asym', polyads)

  !      do i = 1, npolyads
  !          call polyads(i)%print
  !          print *
  !      end do

  !      p = 2
  !      call polyads(p)%print
  !      i = get_number_of_harm_states(polyads(p))
  !      print *, i
  !      call get_harmonic_state(polyads(p), i, ns, nt, nb, lb)
  !      print *, ns, nt, nb, lb

  !      i = 1
  !      print *, i
  !      call get_harmonic_state(polyads(p), i, ns, nt, nb, lb)
  !      print *, ns, nt, nb, lb

  !      i = 4
  !      print *, i
  !      call get_harmonic_state(polyads(p), i, ns, nt, nb, lb)
  !      print *, ns, nt, nb, lb

  !      !call config%save_config()
  !      
  !      call config%load_config('fermi_config.dt')

  !      print *, trim(config%coefs_dir)
  !      print *, trim(config%wf_dir)
  !      print *, trim(config%output_dir)

  !      dirname = '/home/jdvor/projects/CO2/anharmonic_states_roman'

  !      nskips = 3
  !      call init_load_polyad_coefs_from_file(dirname, polyads(2), nskips, &
  !          & nfstates, nhstates)

  !      print *, 'nfstates = ', nfstates
  !      print *, 'nhstates = ', nhstates

  !      allocate(en(nfstates), coef_matrix(nhstates, nfstates))

  !      call load_polyad_coefs_from_file(dirname, polyads(2), nskips, en, &
  !          & coef_matrix)

  !      !do i = 1, nfstates
  !      !    print *, i, en(i) * phys_h0, coef_matrix(2,i)
  !      !end do

  !      call calc_fermi_tmatrices(config)

  !  end subroutine test_s

            

end module test_fermi_tmats

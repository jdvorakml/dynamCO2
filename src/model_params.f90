module model_params

    ! =========================================================================
    ! Model parameters 
    ! =========================================================================

    use envir
    use typedef
    use model_typedef

    implicit none
    integer, parameter :: max_line_length = 200
    ! default path to directory with model parameter config files
    ! e.g. for model1, parameters are stored in
    !  model_params_dir_path/model1/global_parameters_A.dt
    !  model_params_dir_path/model1/global_parameters_B.dt
    ! default path is overridden by path from run config
    character(len=max_line_length), private :: default_model_params_path = '../models'
    ! all parameters are in atomic units
    ! masses
    real(rp), parameter :: MASS_C = 21874.66_rp
    real(rp), parameter :: MASS_0 = 29156.95_rp
    real(rp), parameter :: TOTAL_MASS = 2.0_rp * MASS_0 + MASS_C
    real(rp), parameter :: REDUCED_MASS_1 = 0.5_rp * MASS_0
    real(rp), parameter :: REDUCED_MASS_2 = 2.0_rp * MASS_C * MASS_0/TOTAL_MASS
    ! convertion factors to dimensionless normal coordinates
    ! normal coordinates (in bohrs): S1, S2, S3
    ! dimensionless coordinates: s, rho, t
    ! symmetric stretch s = S1 / X0_SYM
    ! bending rho = S2 / X0_BEND
    ! asymmetric stretch t = S3 / X0_ASYM
    ! X0_SYM = 1.0_rp / sqrt(REDUCED_MASS_1 * OMG_SYM)
    ! X0_BEND = 1.0_rp / sqrt(REDUCED_MASS_2 * OMG_BEND)
    ! X0_ASYM = 1.0_rp / sqrt(REDUCED_MASS_2 * OMG_ASYM)
    ! OMG_SYM, OMG_BEND, and OMG_ASYM are vibrational frequencies
  
    contains

    ! energy of vibrational states of neutral potential
    ! E0(ns, nt, nb) = omg_s * (ns + 1/2) + omg_t * (nt + 1/2) +
    !                   + omg_b * (nb + 1)
    real(rp) function neutral_energy(ns, nt, nb, omg_sym, omg_bend, omg_asym)
        integer, intent(in) :: ns, nt, nb
        real(rp), intent(in) :: omg_sym, omg_bend, omg_asym
        real(rp) :: energy

        energy = omg_sym * (ns + 0.5_rp)
        energy = energy + omg_asym * (nt + 0.5_rp)
        energy = energy + omg_bend * (nb + 1.0_rp)
        neutral_energy = energy

    end function neutral_energy


    subroutine check_model_name(model_name)
        character(*), intent(in) :: model_name
        logical :: known_model

        known_model = .false.

        if (trim(model_name) == 'model1') then
            known_model = .true.
        else if (trim(model_name) == 'model2') then
            known_model = .true.
        else if (trim(model_name) == 'model3') then
            known_model = .true.
        else if (trim(model_name) == 'model3b') then
            known_model = .true.
        else if (trim(model_name) == 'model4b') then
            known_model = .true.
        else if (trim(model_name) == 'model5b') then
            known_model = .true.
        else if (trim(model_name) == 'model6b') then
            known_model = .true.
        end if

        if (.not. known_model) then
            print '(4A)', 'Model "', trim(model_name), '" is not ', &
                & 'known.'
            print '(2A)', 'Known models: model1, model2, model3, model3b, ', &
                & 'model4b, model5b, model6b.'
            stop
        end if

    end subroutine check_model_name

    ! return model parameters of of given model and its variant
    subroutine get_model_parameters(model_name, model_variant, model)
        character(*), intent(in) :: model_name, model_variant
        type(TModel), intent(out) :: model
        type(TAllParams) :: all_params

        call check_model_name(model_name)
        call load_model_parameters_from_config(trim(model_name), all_params)
        call all_params%get_params(trim(model_variant), model) 

        !if (trim(model_name) == 'model1') then
        !    call init_parameters_of_model1(all_params)
        !    call all_params%get_params(trim(model_variant), model) 

        !else if (trim(model_name) == 'model2') then
        !    call init_parameters_of_model2(all_params)
        !    call all_params%get_params(trim(model_variant), model) 

        !else if (trim(model_name) == 'model3') then
        !    call init_parameters_of_model3(all_params)
        !    call all_params%get_params(trim(model_variant), model) 

        !else
        !    STOP 'get_model_parameters: Uknown model name!!! STOP'
        !end if

    end subroutine get_model_parameters

    ! -------------------------------------------------------------------------
    ! Load config file
    ! -------------------------------------------------------------------------
    ! model parameters in configuration file are in format
    !   parameter_name = val1, val2, ...
    !
    ! count number of values 
    subroutine init_parse_one_config_line(line, length)
        character(len=*), intent(in) :: line
        integer, intent(out) :: length
        character(len=max_line_length) ppline
        integer :: loc

        ! count number of values based on number of commas
        length = 0
        loc = -1
        ppline = trim(line)
        do while (loc /= 0)
            loc = scan(ppline, ',')
            ppline = trim(ppline(loc+1:))
            length = length + 1
        end do
        
    end subroutine init_parse_one_config_line

    ! parse line in format
    !   varname = values(1), values(2), ..., values(length)
    ! number of values is calculated in subroutine above, so 
    !  array of appropriate size is given
    subroutine parse_one_config_line(line, varname, values)
        character(len=*), intent(in) :: line
        character(len=*), intent(out) :: varname
        real(rp), intent(out) :: values(:)
        character(len=:), allocatable :: ppline, sval
        real(rp) :: val
        integer :: loc, i, n

        n = size(values)

        allocate(character(1) :: ppline, sval)

        ppline = trim(line)
        loc = scan(ppline, '=')
        if (loc == 0) then
            varname = ''
            values = 0.0_rp
            return
        end if
    
        varname = ppline(1:loc-1)
        ppline = trim(adjustl(ppline(loc+1:)))
        do i = 1, n - 1
            loc = scan(ppline, ',')
            sval = trim(adjustl(ppline(1:loc-1)))
            ppline = trim(adjustl(ppline(loc+1:)))
            read(sval, *) val
            values(i) = val
        end do
        sval = trim(adjustl(ppline))
        read(sval, *) val
        values(n) = val

    end subroutine parse_one_config_line

    ! load parameters from global_params_A.dt and global_params_B.dt files
    subroutine load_model_parameters_from_config(model_name, all_params, path)
        character(len=*), intent(in) :: model_name
        type(TAllParams), intent(out) :: all_params
        character(len=max_line_length), optional, intent(in) :: path
        type(TPoly) :: ep2bA, ep2bB, ep4bA, ep4bB
        type(TVdeTerm) :: vpp2bA, vpp2bB
        character(:), allocatable :: dirname, filename
        character(len=20) :: varname
        character(len=max_line_length) :: dir_path, line
        real(rp), allocatable :: values(:)
        real(rp) :: alpp, alps, hlp(1)
        integer :: id, i, n
        logical :: fexist

        if (present(path)) then
            dir_path = trim(path)
        else
            dir_path = trim(default_model_params_path)
        end if
        
        alpp = 0.75_rp
        alps = 0.25_rp

        print '(A)', 'Loading model parameters'

        call check_model_name(model_name)

        allocate(character(1) :: dirname, filename)
        dirname = join_paths(trim(dir_path), trim(model_name))

        all_params%model_name = model_name

        ! read global parameters of B symmetry
        filename = join_paths(dirname, 'global_params_B.dt')
        inquire(file=filename, exist=fexist)
        if (.not. fexist) then
            print '(4A)', 'File "', trim(filename), '" does not exist.', &
                & ' STOP'
            stop
        end if
        print '(3A)', 'Reading parameters from "', trim(filename), '"'

        open(newunit=id, file=filename)
        do i = 1, 6
            read(id, '(A)') line
        end do

        ! Ep0
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep0') then
            all_params%hd_params%Ep0 = TPoly(values, 'Ep0')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep0 was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Ep2bB
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep2b') then 
            ep2bB = TPoly(values, 'Ep2bB')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep2b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Ep4bB
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep4b') then 
            ep4bB = TPoly(values, 'Ep4bB')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep4b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Ep2u
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep2u') then 
            all_params%hd_params%Ep2u = TPoly(values, 'Ep2u')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep2u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vpp0_a & vpp0_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vpp0_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp0_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vpp0_b') then 
            all_params%vde_params%vpp0 = TVdeTerm(values, alpp, hlp(1), 'vpp0')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp0_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vpp2b_a & vpp2b_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vpp2b_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2b_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vpp2b_b') then 
            vpp2bB = TVdeTerm(values, alpp, hlp(1), 'vpp2bB')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2b_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vpp2u_a & vpp2u_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vpp2u_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2u was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vpp2u_b') then 
            all_params%vde_params%vpp2u = TVdeTerm(values, alpp, hlp(1), 'vpp2u')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2u_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip vpp4b
        read(id, '(A)') line
        read(id, '(A)') line

        ! a_bg_B
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'a_bg') then
            all_params%bg_params_B%a_bg = TPoly(values, 'a_bg_B')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' a_bg was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip a_bg_sqrt
        read(id, '(A)') line

        ! b_bg_B
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg') then
            all_params%bg_params_B%b_bg = TPoly(values, 'b_bg_B')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg2b_B
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg2b') then
            all_params%bg_params_B%b_bg2b = TPoly(values, 'b_bg2b_B')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg2b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg2u_B
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg2u') then
            all_params%bg_params_B%b_bg2u = TPoly(values, 'b_bg2u_B')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg2u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip comment
        read(id, '(A)') line

        ! omg_sym
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'omg_sym') then 
            all_params%omg_sym = hlp(1)
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' omg_sym was expected'
            stop 'STOP'
        end if

        ! omg_bend
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'omg_bend') then 
            all_params%omg_bend = hlp(1)
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' omg_bend was expected'
            stop 'STOP'
        end if

        ! omg_asym
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'omg_asym') then 
            all_params%omg_asym = hlp(1)
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' omg_asym was expected'
            stop 'STOP'
        end if

        close(id)

        
        ! read global parameters of A symmetry
        filename = join_paths(dirname, 'global_params_A.dt')
        inquire(file=filename, exist=fexist)
        if (.not. fexist) then
            print '(4A)', 'File "', trim(filename), '" does not exist.', &
                & ' STOP'
            stop
        end if
        print '(3A)', 'Reading parameters from "', trim(filename), '"'

        open(newunit=id, file=filename)
        do i = 1, 6
            read(id, '(A)') line
        end do

        ! Es0
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es0') then
            all_params%hd_params%Es0 = TPoly(values, 'Es0')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es0 was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip Ep0
        read(id, '(A)') line

        ! Es2b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es2b') then
            all_params%hd_params%Es2b = TPoly(values, 'Es2b')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es2b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Es4b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es4b') then
            all_params%hd_params%Es4b = TPoly(values, 'Es4b')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es4b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Es6b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es6b') then
            all_params%hd_params%Es6b = TPoly(values, 'Es6b')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es6b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Ep2bA
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep2b') then 
            ep2bA = TPoly(values, 'Ep2bA')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep2b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Ep4bA
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Ep4b') then 
            ep4bA = TPoly(values, 'Ep4bA')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Ep4b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Es2u
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es2u') then
            all_params%hd_params%Es2u = TPoly(values, 'Es2u')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es2u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Es4u
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es4u') then
            all_params%hd_params%Es4u = TPoly(values, 'Es4u')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es4u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! Es4bu
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'Es4bu') then
            all_params%hd_params%Es4bu = TPoly(values, 'Es4bu')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' Es4bu was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip Ep2u
        read(id, '(A)') line

        ! lbd
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'lbd') then
            all_params%hd_params%lbd = TPoly(values, 'lbd')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' lbd was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vss0_a & vss0_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vss0_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vss0_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vss0_b') then 
            all_params%vde_params%vss0 = TVdeTerm(values, alps, hlp(1), 'vss0')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp0_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip vpp0_a & vpp0_b
        read(id, '(A)') line
        read(id, '(A)') line

         ! vss2b_a & vss2b_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vss2b_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vss2b_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vss2b_b') then 
            all_params%vde_params%vss2b = TVdeTerm(values, alps, hlp(1), 'vss2b')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vss2b_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

       ! vpp2b_a & vpp2b_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vpp2b_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2b_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vpp2b_b') then 
            vpp2bA = TVdeTerm(values, alpp, hlp(1), 'vpp2bB')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpp2b_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vps_a & vps_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vps_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vps_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vps_b') then 
            all_params%vde_params%vps = TVdeTerm(values, alps, hlp(1), 'vps')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vps_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! wps_a & wps_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'wps_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' wps_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'wps_b') then 
            all_params%vde_params%wps = TVdeTerm(values, alps, hlp(1), 'wps')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' wps_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vsp_a & vsp_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vsp_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vsp_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vsp_b') then 
            all_params%vde_params%vsp = TVdeTerm(values, alpp, hlp(1), 'vsp')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vsp_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

         ! vss2u_a & vss2u_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vss2u_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vss2u_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vss2u_b') then 
            all_params%vde_params%vss2u = TVdeTerm(values, alps, hlp(1), 'vss2u')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vss2u_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! skip vss2u2_a & vss2u_b
        read(id, '(A)') line
        read(id, '(A)') line

        ! skip vpp2u_a & vpp2u_b
        read(id, '(A)') line
        read(id, '(A)') line

        ! vsz_a & vsz_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vsz_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vsz_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vsz_b') then 
            all_params%vde_params%vsz = TVdeTerm(values, alpp, hlp(1), 'vsz')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vsz_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! vpz_a & vpz_b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'vpz_a') then 
            continue
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpz_a was expected'
            stop 'STOP'
        end if
        read(id, '(A)') line
        call parse_one_config_line(line, varname, hlp)
        if (trim(varname) == 'vpz_b') then 
            all_params%vde_params%vpz = TVdeTerm(values, alpp, hlp(1), 'vpz')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' vpz_b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! a_bg
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'a_bg') then
            all_params%bg_params_A%a_bg = TPoly(values, 'a_bg_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' a_bg was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! a_bg1b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'a_bg1b') then
            all_params%bg_params_A%a_bg1b = TPoly(values, 'a_bg1b_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' a_bg1b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! a_bg2u
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'a_bg2u') then
            all_params%bg_params_A%a_bg2u = TPoly(values, 'a_bg2u_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' a_bg2u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg') then
            all_params%bg_params_A%b_bg = TPoly(values, 'b_bg_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg1b
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg1b') then
            all_params%bg_params_A%b_bg1b = TPoly(values, 'b_bg1b_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg1b was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg2u
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg2u') then
            all_params%bg_params_A%b_bg2u = TPoly(values, 'b_bg2u_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg2u was expected'
            stop 'STOP'
        end if
        deallocate(values)

        ! b_bg3bu
        read(id, '(A)') line
        call init_parse_one_config_line(line, n)
        allocate(values(n))
        call parse_one_config_line(line, varname, values)
        if (trim(varname) == 'b_bg3bu') then
            all_params%bg_params_A%b_bg3bu = TPoly(values, 'b_bg3bu_A')
        else
            print '(2A)', 'load_model_parameters_from_config: Bad input!', &
                & ' b_bg3bu was expected'
            stop 'STOP'
        end if
        deallocate(values)

        close(id)

        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
        n = max(size(ep2bA%coefs), size(ep2bB%coefs))
        allocate(values(n))
        values = 0.0_rp
        values(1:size(ep2bA%coefs)) = 0.5 * ep2bA%coefs
        values(1:size(ep2bB%coefs)) = values(1:size(ep2bB%coefs)) &
            & + 0.5 * ep2bB%coefs
        all_params%hd_params%Ep2b = TPoly(values, 'Ep2b')

        ! g = 0.5 * (Ep2bA - Ep2bB)
        values = 0.0_rp
        values(1:size(ep2bA%coefs)) = 0.5 * ep2bA%coefs
        values(1:size(ep2bB%coefs)) = values(1:size(ep2bB%coefs)) &
            & - 0.5 * ep2bB%coefs
        all_params%hd_params%g = TPoly(values, 'g')
        deallocate(values)

        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
        n = max(size(ep4bA%coefs), size(ep4bB%coefs))
        allocate(values(n))
        values = 0.0_rp
        values(1:size(ep4bA%coefs)) = 0.5 * ep4bA%coefs
        values(1:size(ep4bB%coefs)) = values(1:size(ep4bB%coefs)) &
            & + 0.5 * ep4bB%coefs
        all_params%hd_params%Ep4b = TPoly(values, 'Ep4b')

        ! kappa = 0.5 * (Ep4bA - Ep4bB)
        values = 0.0_rp
        values(1:size(ep4bA%coefs)) = 0.5 * ep4bA%coefs
        values(1:size(ep4bB%coefs)) = values(1:size(ep4bB%coefs)) &
            & - 0.5 * ep4bB%coefs
        all_params%hd_params%kappa = TPoly(values, 'kappa')
        deallocate(values)

        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
        all_params%vde_params%vpp2b = TVdeTerm2(0.5 * vpp2bA%a%coefs, alpp, &
            & vpp2bA%b, 0.5 * vpp2bB%a%coefs, alpp, vpp2bB%b, 'vpp2b')

        ! wpp = 0.5 * (vpp2bA - vpp2bB)
        all_params%vde_params%wpp = TVdeTerm2(0.5 * vpp2bA%a%coefs, alpp, &
            & vpp2bA%b, -0.5 * vpp2bB%a%coefs, alpp, vpp2bB%b, 'wpp')

        all_params%x0_sym = 1.0_rp / sqrt(REDUCED_MASS_1 * all_params%omg_sym)
        all_params%x0_bend = 1.0_rp / sqrt(REDUCED_MASS_2 * all_params%omg_bend)        
        all_params%x0_asym = 1.0_rp / sqrt(REDUCED_MASS_2 * all_params%omg_asym)

    end subroutine load_model_parameters_from_config


    ! -------------------------------------------------------------------------
    ! Model 1
    ! -------------------------------------------------------------------------
    subroutine init_parameters_of_model1(model)
        type(TAllParams), intent(out) :: model
        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB

        model%model_name = 'model1'
        model%omg_bend = 0.004051_rp
        model%omg_sym = 2.0_rp * model%omg_bend
        model%omg_asym = 0.01131

        model%x0_sym = 1.0_rp / sqrt(REDUCED_MASS_1 * model%omg_sym)
        model%x0_bend = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_bend)        
        model%x0_asym = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_asym)

        ! Hd parameters
        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
        Ep4bA = [1.22239e-05_rp, 0.0_rp]
        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]

        model%hd_params%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, &
            & 0.0004031031_rp], 'Ep0')
        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
        model%hd_params%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
        model%hd_params%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, &
            & 2.287e-07_rp], 'Ep2u')
        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
        model%hd_params%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
        model%hd_params%Es0 = TPoly([0.3999999997_rp], 'Es0')
        model%hd_params%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
        model%hd_params%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, &
            & 4.91985e-05_rp], 'Es2u')
        model%hd_params%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es4b')
        model%hd_params%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, &
            & 3.20745e-05_rp], 'Es4u')
        model%hd_params%Es4bu = TPoly([0.0054552226_rp, -0.0003221258_rp, & 
            & -0.0001885369_rp, 1.65019e-05_rp, 3.2927e-06_rp], 'Es4bu')
        model%hd_params%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es6b')
        model%hd_params%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, &
            & 9.94117e-05_rp, 1.29946e-05_rp], 'lbd')
        ! g = 0.5 * (Ep2bA - Ep2bB)
        model%hd_params%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
        ! kappa = 0.5 * (Ep4bA - Ep4bB)
        model%hd_params%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')


        ! Vde parameters
        alpp = 0.75_rp
        alps = 0.25_rp

        ! vpp2bA
        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
            & -1.49128e-05_rp]
        bA = 5.4980455807_rp
        ! vpp2bB
        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
        bB = 33.4183177807_rp

        ! parameters
        model%vde_params%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
        model%vde_params%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, &
            & 0.5_rp * aB, alpp, bB, 'vpp2b')
        model%vde_params%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, &
            & -8.639e-07_rp], alpp, 3.38146532_rp, 'vpp2u')
        model%vde_params%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, &
            & 0.0031372557_rp], alps, 6.9267071344_rp, 'vss0')
        model%vde_params%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, &
            & -0.0003253054_rp, 0.000104089_rp, 1.40944e-05_rp], alps, &
            & 12.6179009243_rp, 'vss2b')
        model%vde_params%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, &
            & -2.49521e-05_rp], alps, 199.99999998_rp, 'vss2u')
        model%vde_params%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, &
            & -0.0001789985_rp], alps, 0.6006995528_rp, 'vps')
        model%vde_params%wps = TVdeTerm([-0.0001172378_rp, -4.7692e-05_rp, &
            & 7.7191e-06_rp], alps, 1.8082484513_rp, 'wps')
        ! wpp = 0.5 * (vpp2bA - vpp2bB)
        model%vde_params%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, &
            & alpp, bB, 'wpp')
        model%vde_params%vpz = TVdeTerm([-0.0081804927_rp, 0.0020629696_rp, &
            & 0.0001371406_rp], alpp, 20.7909476508_rp, 'vpz')
        model%vde_params%vsp = TVdeTerm([0.0859551149_rp, -0.0083547582_rp, &
            & -0.0003805445_rp, -0.0004746322_rp, 2.70596e-05_rp], alpp, &
            & 2.0416372861_rp, 'vsp')
        model%vde_params%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, & 
            & 0.0016691809_rp], alpp, 36.6514869713_rp, 'vsz')

        ! Parameters of bg eigenphases for A sym
        model%bg_params_A%a_bg = TPoly([-6.744578331_rp, -0.3910564257_rp, & 
            & 0.0525962893_rp], 'a_bg_A')
        model%bg_params_A%a_bg1b = TPoly([-0.0668158298_rp, 0.0049215327_rp, &
            & 0.0094110555_rp], 'a_bg1b_A')
        model%bg_params_A%a_bg2u = TPoly([0.0599367163_rp, -0.0057120872_rp, &
            & 0.0006029176_rp], 'a_bg2u_A')
        model%bg_params_A%b_bg = TPoly([0.0032259925_rp, -0.0114569129_rp, &
            & -0.0009872994_rp], 'b_bg_A')
        model%bg_params_A%b_bg1b = TPoly([0.0184312562_rp, 0.0005723633_rp, &
            -0.0001021741_rp], 'b_bg1b_A')
        model%bg_params_A%b_bg2u = TPoly([0.0009510617_rp, -0.0012889004_rp, &
            & 0.0001261459_rp], 'b_bg2u_A')
        model%bg_params_A%b_bg3bu = TPoly([0.0006043072_rp, -0.0001660164_rp, &
            & -6.4569e-06_rp, 9.4085e-06_rp], 'b_bg3bu_A')

        ! Parameters of bg eigenphases for B sym
        model%bg_params_B%a_bg = TPoly([-1.1584506089_rp, -0.0209939895_rp, &
            & 0.0003645316_rp], 'a_bg_B')
        model%bg_params_B%b_bg = TPoly([0.1044279949_rp, 0.0010080575_rp, &
            & -0.0001109849_rp], 'b_bg_B')
        model%bg_params_B%b_bg2b = TPoly([-0.0009084093_rp, -1.29243e-05_rp, &
            & 1.9154e-06_rp], 'b_bg2b_B')
        model%bg_params_B%b_bg2u = TPoly([0.001526973_rp, 0.0001639839_rp], &
            & 'b_bg2u_B')
    
    end subroutine init_parameters_of_model1
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! Model 2
    ! -------------------------------------------------------------------------
    ! manually set parameter vss0_a - more pronounced threshold behaviour of 
    !  eigenphases
    ! no global fit
    subroutine init_parameters_of_model2(model)
        type(TAllParams), intent(out) :: model
        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(1), Ep4bB(1)
        real(rp) :: alpp, alps, aA(2), aB(3), bA, bB

        model%model_name = 'model2'
        model%omg_bend = 0.004051_rp
        model%omg_sym = 0.0081387493_rp
        model%omg_asym = 0.01131

        model%x0_sym = 1.0_rp / sqrt(REDUCED_MASS_1 * model%omg_sym)
        model%x0_bend = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_bend)        
        model%x0_asym = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_asym)

        ! Hd parameters
        Ep2bA = [0.0046030916_rp, -0.0011405233_rp, 6.03337e-05_rp]
        Ep2bB = [-0.0016878129_rp, -0.0001016394_rp, 0.0_rp]
        Ep4bA = [1.22239e-05_rp]
        Ep4bB = [6.2204e-06_rp]

        model%hd_params%Ep0 = TPoly([0.1322917821_rp, 0.0200849582_rp, &
            & 0.0004012832_rp], 'Ep0')
        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
        model%hd_params%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
        model%hd_params%Ep2u = TPoly([0.0012713615_rp], 'Ep2u')
        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
        model%hd_params%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
        model%hd_params%Es0 = TPoly([0.3999999997_rp], 'Es0')
        model%hd_params%Es2b = TPoly([0.0176132797_rp, -0.0010342821_rp, &
            & 0.0008770551_rp, 0.0002590703_rp, 2.57511e-05_rp], 'Es2b')
        model%hd_params%Es2u = TPoly([0.1324252968_rp, 0.0275382486_rp, &
            & 0.0011157387_rp], 'Es2u')
        model%hd_params%Es4b = TPoly([7.5251e-06_rp, 2.02186e-05_rp, &
            & 3.9752e-06_rp], 'Es4b')
        model%hd_params%Es4u = TPoly([0.0039558542_rp, 0.0011696624_rp, &
            & 8.8189e-05_rp], 'Es4u')
        model%hd_params%Es4bu = TPoly([0.0071472059_rp, -0.0013848094_rp, &
            & 0.0001613477_rp, 7.28732e-05_rp, 1.1635e-06_rp], 'Es4bu')
        model%hd_params%Es6b = TPoly([0.0_rp], 'Es6b')
        model%hd_params%lbd = TPoly([0.0072223512_rp, 0.0010060614_rp], 'lbd')
        ! g = 0.5 * (Ep2bA - Ep2bB)
        model%hd_params%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
        ! kappa = 0.5 * (Ep4bA - Ep4bB)
        model%hd_params%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')

        ! Vde parameters
        alpp = 0.75_rp
        alps = 0.25_rp

        ! vpp2bA
        aA = [-0.0105738275_rp, 0.0010008865_rp]
        bA = 7.266877285_rp
        ! vpp2bB
        aB = [0.0019842309_rp, -9.85765e-05_rp, 1.797e-06_rp]
        bB = 0.6809683564_rp

        ! parameters
        model%vde_params%vpp0 = TVdeTerm([0.1026519307_rp, 0.0118671401_rp, &
            & 0.0005757816_rp], alpp, 2.9575293711_rp, 'vpp0')
        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
        model%vde_params%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, &
            & 0.5_rp * aB, alpp, bB, 'vpp2b')
        model%vde_params%vpp2u = TVdeTerm([0.0015974064_rp], alpp, &
            & 3.1650299803_rp, 'vpp2u')
        model%vde_params%vss0 = TVdeTerm([0.2228_rp, -0.02056_rp, &
            & 0.0034226_rp], alps, 9.1924970566_rp, 'vss0')
        model%vde_params%vss2b = TVdeTerm([0.0063483977_rp, &
            & -0.0003904323_rp, 0.0001426894_rp, 0.0001204023_rp, &
            & 4.1779e-06_rp], alps, 69.2393908412_rp, 'vss2b')
        model%vde_params%vss2u = TVdeTerm([0.0767839595_rp, 0.0116487877_rp, &
            & 7.97526e-05_rp], alps, 200.0_rp, 'vss2u')
        model%vde_params%vps = TVdeTerm([-0.0725359437_rp, 0.0033111143_rp, &
            & -0.000193863_rp], alps, 0.5081512167_rp, 'vps')
        model%vde_params%wps = TVdeTerm([-0.0001590388_rp], alps, &
            & 0.2473182417_rp, 'wps')
        ! wpp = 0.5 * (vpp2bA - vpp2bB)
        model%vde_params%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, &
            & alpp, bB, 'wpp')
        model%vde_params%vpz = TVdeTerm([-0.0086355884_rp, 0.0025654195_rp, &
            & 5.02275e-05_rp], alpp, 31.3124512025_rp, 'vpz')
        model%vde_params%vsp = TVdeTerm([0.1224432866_rp, -0.0028876638_rp, &
            & 0.001180014_rp, -6.0807e-05_rp], alpp, 1.4394797733_rp, 'vsp')
        model%vde_params%vsz = TVdeTerm([-0.0086355884_rp, 0.0025654195_rp, &
            & 5.02275e-05_rp], alpp, 23.0826439285_rp, 'vsz')


        ! Parameters of bg eigenphases for A sym
        model%bg_params_A%a_bg = TPoly([-6.6836451458_rp, -0.5186820778_rp, &
            & 0.0888061832_rp], 'a_bg_A')
        model%bg_params_A%a_bg1b = TPoly([-0.2682643576_rp, 0.0505708134_rp], &
            & 'a_bg1b_A')
        model%bg_params_A%a_bg2u = TPoly([0.0808353297_rp, -0.0131875094_rp, &
            & 0.0002340973_rp], 'a_bg2u_A')
        model%bg_params_A%b_bg = TPoly([-0.0448998612_rp, -0.0068854508_rp, &
            & -0.0024108153_rp], 'b_bg_A')
        model%bg_params_A%b_bg1b = TPoly([0.0212082984_rp, -0.0009482311_rp, &
            & 0.0002817843_rp], 'b_bg1b_A')
        model%bg_params_A%b_bg2u = TPoly([-0.0005683892_rp, -0.0001966457_rp, &
            & 0.0001982467_rp], 'b_bg2u_A')
        model%bg_params_A%b_bg3bu = TPoly([0.0017369091_rp, 2.32e-05_rp], &
            & 'b_bg3bu_A')

        ! Parameters of bg eigenphases for B sym
        model%bg_params_B%a_bg = TPoly([-1.1584500039_rp, -0.0209465441_rp, &
            & 0.0003628698_rp], 'a_bg_B')
        model%bg_params_B%b_bg = TPoly([0.1044279864_rp, 0.0010057863_rp, &
            & -0.0001104825_rp], 'b_bg_B')
        model%bg_params_B%b_bg2b = TPoly([-0.0004999262_rp, 5.57403e-05_rp, &
            & 5.7787e-06_rp], 'b_bg2b_B')
        model%bg_params_B%b_bg2u = TPoly([0.0015989083_rp, 0.0001649776_rp], &
            & 'b_bg2u_B')
    
    end subroutine init_parameters_of_model2
    ! #########################################################################


    ! -------------------------------------------------------------------------
    ! Model 3
    ! -------------------------------------------------------------------------
    subroutine init_parameters_of_model3(model)
        type(TAllParams), intent(out) :: model
        real(rp) :: Ep2bA(3), Ep2bB(3), Ep4bA(2), Ep4bB(2)
        real(rp) :: alpp, alps, aA(4), aB(3), bA, bB

        model%model_name = 'model3'
        model%omg_bend = 0.004051_rp
        model%omg_sym = 2.0_rp * model%omg_bend
        model%omg_asym = 0.01131

        model%x0_sym = 1.0_rp / sqrt(REDUCED_MASS_1 * model%omg_sym)
        model%x0_bend = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_bend)        
        model%x0_asym = 1.0_rp / sqrt(REDUCED_MASS_2 * model%omg_asym)

        ! Hd parameters
        Ep2bA = [0.0040744108_rp, -0.0014648726_rp, 9.42375e-05_rp]
        Ep2bB = [-0.0018234191_rp, -0.0001119183_rp, 0.0_rp]
        Ep4bA = [1.22239e-05_rp, 0.0_rp]
        Ep4bB = [5.4899e-06_rp, 7.31e-08_rp]

        model%hd_params%Ep0 = TPoly([0.1322917698_rp, 0.0201304549_rp, &
            & 0.0004031031_rp], 'Ep0')
        ! Ep2b = 0.5 * (Ep2bA + Ep2bB)
        model%hd_params%Ep2b = TPoly(0.5_rp * (Ep2bA + Ep2bB), 'Ep2b')
        model%hd_params%Ep2u = TPoly([0.001267452_rp, 3.106e-06_rp, &
            & 2.287e-07_rp], 'Ep2u')
        ! Ep4b = 0.5 * (Ep4bA + Ep4bB)
        model%hd_params%Ep4b = TPoly(0.5_rp * (Ep4bA + Ep4bB), 'Ep4b')
        model%hd_params%Es0 = TPoly([0.3999999997_rp], 'Es0')
        model%hd_params%Es2b = TPoly([0.0338299009_rp, -0.0082991213_rp, &
            -0.0012227314_rp, 0.0003476714_rp, 8.72013e-05_rp], 'Es2b')
        model%hd_params%Es2u = TPoly([0.0299347118_rp, 0.0044367109_rp, &
            & 4.91985e-05_rp], 'Es2u')
        model%hd_params%Es4b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es4b')
        model%hd_params%Es4u = TPoly([0.0020877585_rp, 0.0005067774_rp, &
            & 3.20745e-05_rp], 'Es4u')
        model%hd_params%Es4bu = TPoly([0.0054552226_rp, -0.0003221258_rp, & 
            & -0.0001885369_rp, 1.65019e-05_rp, 3.2927e-06_rp], 'Es4bu')
        model%hd_params%Es6b = TPoly([1.975e-07_rp, -2.492e-07_rp, &
            & 1.261e-07_rp], 'Es6b')
        model%hd_params%lbd = TPoly([0.0026097758_rp, 0.0011917583_rp, &
            & 9.94117e-05_rp, 1.29946e-05_rp], 'lbd')
        ! g = 0.5 * (Ep2bA - Ep2bB)
        model%hd_params%g = TPoly(0.5_rp * (Ep2bA - Ep2bB), 'g')
        ! kappa = 0.5 * (Ep4bA - Ep4bB)
        model%hd_params%kappa = TPoly(0.5_rp * (Ep4bA - Ep4bB), 'kappa')


        ! Vde parameters
        alpp = 0.75_rp
        alps = 0.25_rp

        ! vpp2bA
        aA = [-0.0084071892_rp, 0.0019155808_rp, -7.82791e-05_rp, &
            & -1.49128e-05_rp]
        bA = 5.4980455807_rp
        ! vpp2bB
        aB = [0.0001839166_rp, -4.80367e-05_rp, 2.2031e-06_rp]
        bB = 33.4183177807_rp

        ! parameters
        model%vde_params%vpp0 = TVdeTerm([0.1026518421_rp, 0.0118940276_rp, &
            & 0.0005783947_rp], alpp, 2.9575358336_rp, 'vpp0')
        ! vpp2b = 0.5 * (vpp2bA + vpp2bB)
        model%vde_params%vpp2b = TVdeTerm2(0.5_rp * aA, alpp, bA, &
            & 0.5_rp * aB, alpp, bB, 'vpp2b')
        model%vde_params%vpp2u = TVdeTerm([0.0016150696_rp, 3.22618e-05_rp, &
            & -8.639e-07_rp], alpp, 3.38146532_rp, 'vpp2u')

        model%vde_params%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, &
            & 0.0031372557_rp], alps, 6.9267071344_rp, 'vss0')

        !model%vde_params%vss0 = TVdeTerm([0.1009982139_rp, -0.0378807471_rp, &
        !    & 0.0031372557_rp], alps, 100.0_rp, 'vss0')

        model%vde_params%vss2b = TVdeTerm([0.025906654_rp, -0.0030301855_rp, &
            & -0.0003253054_rp, 0.000104089_rp, 1.40944e-05_rp], alps, &
            & 12.6179009243_rp, 'vss2b')

        !model%vde_params%vss2b = TVdeTerm([0.05_rp, -0.0030301855_rp, &
        !    & -0.0003253054_rp, 0.000104089_rp, 1.40944e-05_rp], alps, &
        !    & 100.0_rp, 'vss2b')

        model%vde_params%vss2u = TVdeTerm([0.0507492759_rp, 0.0064009298_rp, &
            & -2.49521e-05_rp], alps, 199.99999998_rp, 'vss2u')

        !model%vde_params%vss2u = TVdeTerm([0.207492759_rp, 0.0064009298_rp, &
        !    & -2.49521e-05_rp], alps, 200.0_rp, 'vss2u')

        !model%vde_params%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, &
        !    & -0.0001789985_rp], alps, 0.6006995528_rp, 'vps')

        model%vde_params%vps = TVdeTerm([-0.0710755659_rp, 0.0043420435_rp, &
            & -0.0001789985_rp], 0.25_rp, 100.0_rp, 'vps')

        model%vde_params%wps = TVdeTerm([-0.0001172378_rp, -4.7692e-05_rp, &
            & 7.7191e-06_rp], alps, 1.8082484513_rp, 'wps')
        ! wpp = 0.5 * (vpp2bA - vpp2bB)
        model%vde_params%wpp = TVdeTerm2(0.5_rp * aA, alpp, bA, -0.5_rp * aB, &
            & alpp, bB, 'wpp')
        model%vde_params%vpz = TVdeTerm([-0.0081804927_rp, 0.0020629696_rp, &
            & 0.0001371406_rp], alpp, 20.7909476508_rp, 'vpz')
        model%vde_params%vsp = TVdeTerm([0.0859551149_rp, -0.0083547582_rp, &
            & -0.0003805445_rp, -0.0004746322_rp, 2.70596e-05_rp], alpp, &
            & 2.0416372861_rp, 'vsp')
        model%vde_params%vsz = TVdeTerm([0.1289807446_rp, 0.0132804697_rp, & 
            & 0.0016691809_rp], alpp, 36.6514869713_rp, 'vsz')

        ! Parameters of bg eigenphases for A sym
        model%bg_params_A%a_bg = TPoly([-6.744578331_rp, -0.3910564257_rp, & 
            & 0.0525962893_rp], 'a_bg_A')
        model%bg_params_A%a_bg1b = TPoly([-0.0668158298_rp, 0.0049215327_rp, &
            & 0.0094110555_rp], 'a_bg1b_A')
        model%bg_params_A%a_bg2u = TPoly([0.0599367163_rp, -0.0057120872_rp, &
            & 0.0006029176_rp], 'a_bg2u_A')
        model%bg_params_A%b_bg = TPoly([0.0032259925_rp, -0.0114569129_rp, &
            & -0.0009872994_rp], 'b_bg_A')
        model%bg_params_A%b_bg1b = TPoly([0.0184312562_rp, 0.0005723633_rp, &
            -0.0001021741_rp], 'b_bg1b_A')
        model%bg_params_A%b_bg2u = TPoly([0.0009510617_rp, -0.0012889004_rp, &
            & 0.0001261459_rp], 'b_bg2u_A')
        model%bg_params_A%b_bg3bu = TPoly([0.0006043072_rp, -0.0001660164_rp, &
            & -6.4569e-06_rp, 9.4085e-06_rp], 'b_bg3bu_A')

        ! Parameters of bg eigenphases for B sym
        model%bg_params_B%a_bg = TPoly([-1.1584506089_rp, -0.0209939895_rp, &
            & 0.0003645316_rp], 'a_bg_B')
        model%bg_params_B%b_bg = TPoly([0.1044279949_rp, 0.0010080575_rp, &
            & -0.0001109849_rp], 'b_bg_B')
        model%bg_params_B%b_bg2b = TPoly([-0.0009084093_rp, -1.29243e-05_rp, &
            & 1.9154e-06_rp], 'b_bg2b_B')
        model%bg_params_B%b_bg2u = TPoly([0.001526973_rp, 0.0001639839_rp], &
            & 'b_bg2u_B')
    
    end subroutine init_parameters_of_model3
    ! #########################################################################

end module model_params

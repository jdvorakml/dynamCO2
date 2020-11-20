module envir

    ! =========================================================================
    ! Definition of basic constants and enviroment
    ! =========================================================================
    use iso_fortran_env, only: output_unit
    implicit none
   
    integer, parameter :: stdout_unit = output_unit
    integer, parameter :: rp = selected_real_kind(15,300) ! real precision
    complex(rp), parameter :: imag_i = (0.0_rp, 1.0_rp) ! imaginary unit
    real(rp), parameter :: pi = 3.1415926535897932_rp
    real(rp), parameter :: sqrt2 = sqrt(2.0_rp)
    ! physical constants:
    ! Bohr radius (in angstroms) 
    real(rp), parameter :: phys_a0 = 0.52917706_rp
    ! 1 Hartree in eV
    real(rp), parameter :: phys_h0 = 27.2113961_rp
    ! Boltzman konstant in eV/K
    real(rp), parameter :: phys_k = 8.617385e-5_rp   

    contains

    ! -------------------------------------------------------------------------
    ! time measuring
    ! -------------------------------------------------------------------------
    ! usage: 
    !   real(rp) :: time
    !   time = tick() ! initilize variable time 
    !   ...some calculation...
    !   print *, tock(time) ! returns elapsed time in seconds
    real(rp) function tick()
        integer(8) :: counts, count_rate

        call system_clock(counts, count_rate=count_rate)
        tick = real(counts, kind=rp) / count_rate

    end function tick


    real(rp) function tock(time)
        real(rp), intent(in) :: time
        integer(8) :: counts, count_rate

        call system_clock(counts, count_rate=count_rate)
        tock = real(counts, kind=rp) / count_rate - time

    end function tock
    ! #########################################################################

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


end module envir

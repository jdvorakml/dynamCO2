module envir

    ! =========================================================================
    ! Definition of basic constants and enviroment
    ! =========================================================================
    implicit none
    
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

end module envir

module envir
 
    ! ==========================================================================
    ! Definition of basic constants and enviroment
    ! ==========================================================================
    ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    implicit none
    
    ! --------------------------------------------------------------------------
    ! module data
    ! --------------------------------------------------------------------------
    integer, parameter :: rp = selected_real_kind(15,300)
    complex(rp), parameter :: imag_i = (0.0_rp, 1.0_rp)
    real(rp), parameter :: pi=3.1415926535897932d0
    integer, save, protected :: DEBUG = 0
    !physical constants:
    real(rp), parameter :: &
    ! Bohr radius (in angstroms) 
    phys_a0=0.52917706, &
    ! 1 Hartree in eV
    phys_h0=27.2113961, &
    ! Boltzman konstant in eV/K
    phys_k=8.617385d-5   
    ! --------------------------------------------------------------------------

    contains

    subroutine set_debug_mod(debug_mod)
        integer, intent(in) :: debug_mod

        DEBUG = debug_mod

        print '(A)', 'set_debug_mod: options:'
        print '(A)', '  0 - no debug info'
        print '(A)', '  1 - some debug info'
        print '(A)', '  2 - all debug info'

        print '(A,I0)', 'set_debug_mod: setting debug level = ', DEBUG
        print *

    end subroutine set_debug_mod


    integer function return_debug_mod()

        return_debug_mod = DEBUG

    end function return_debug_mod

    ! --------------------------------------------------------------------------
    ! time measuring
    ! --------------------------------------------------------------------------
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
    ! --------------------------------------------------------------------------

end module envir

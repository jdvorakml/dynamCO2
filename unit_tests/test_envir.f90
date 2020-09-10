module test_envir

    use envir
    use zofu
    implicit none

    contains

    subroutine test_pi(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: mypi

        mypi = 3.1415926_rp

        call test%assert(mypi, pi, tol=1.0e-5_rp)

    end subroutine test_pi

end module test_envir

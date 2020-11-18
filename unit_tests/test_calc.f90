module test_calc

    use envir
    use calc
    use zofu
    implicit none

    contains

    subroutine test_run(test)
        class(unit_test_type), intent(inout) :: test

        call run()

    end subroutine test_run


end module test_calc

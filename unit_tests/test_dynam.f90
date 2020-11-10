module test_dynam

    use envir
    use dynam
    use zofu
    implicit none

    contains

    subroutine test_dynamics(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: ele_in
        complex(rp), allocatable :: psi(:,:,:,:,:)
        integer :: ns, nt, nb
        type(TDynamSettings) :: settings

        ele_in = 0.001_rp / phys_h0
        ns = 30
        nt = 20
        nb = 60

        settings%niter_max = 2

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

        call dynamics(ele_in, psi, settings)

        deallocate(psi)

    end subroutine test_dynamics

end module test_dynam

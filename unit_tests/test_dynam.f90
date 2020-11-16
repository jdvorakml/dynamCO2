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
        integer :: ns, nt, nb, stat
        type(TDynamSettings) :: settings

        ele_in = 0.1_rp / phys_h0
        ns = 30
        nt = 20
        nb = 60

        settings%niter_max = 10

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

        call dynamics(ele_in, psi, stat, settings)

        deallocate(psi)

    end subroutine test_dynamics

    
 !   subroutine test_tmatrix(test)
 !       class(unit_test_type), intent(inout) :: test
 !       real(rp) :: ele_in, tot_energy
 !       complex(rp), allocatable :: psi(:,:,:,:,:)
 !       integer :: ns, nt, nb, stat
 !       type(TDynamSettings) :: d_settings
 !       type(TTmatSettings) :: t_settings

 !       ele_in = 0.3_rp / phys_h0
 !       tot_energy = ele_in + neutral_energy(0,0,0)
 !       ns = 30
 !       nt = 20
 !       nb = 60

 !       !d_settings%niter_max = 1

 !       allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

 !       call dynamics(ele_in, psi, stat, d_settings)
 !       t_settings%iter_stat = stat
 !       call tmatrix(ele_in, psi, t_settings)

 !           
 !       deallocate(psi)

 !   end subroutine test_tmatrix


end module test_dynam

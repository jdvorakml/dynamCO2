module test_dynam

    use envir
    use dynam
    use zofu
    implicit none

    contains

 !   subroutine test_dynamics(test)
 !       class(unit_test_type), intent(inout) :: test
 !       real(rp) :: ele_in
 !       complex(rp), allocatable :: psi(:,:,:,:,:)
 !       integer :: ns, nt, nb, stat
 !       type(TDynamSettings) :: settings

 !       ele_in = 0.1_rp / phys_h0
 !       ns = 30
 !       nt = 20
 !       nb = 60

 !       !settings%niter_max = 10

 !       allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

 !       call dynamics(ele_in, psi, stat, settings)

 !       deallocate(psi)

 !   end subroutine test_dynamics

    
 !   subroutine test_tmatrix(test)
 !       class(unit_test_type), intent(inout) :: test
 !       real(rp) :: ele_in
 !       complex(rp), allocatable :: psi(:,:,:,:,:)
 !       integer :: ns, nt, nb, stat
 !       type(TDynamSettings) :: settings

 !       ele_in = 0.3_rp / phys_h0
 !       ns = 30
 !       nt = 20
 !       nb = 60

 !       settings%niter_max = 1

 !       allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

 !       call dynamics(ele_in, psi, stat, settings)
 !       call tmatrix(ele_in, psi, stat, settings)
 !           
 !       deallocate(psi)

 !   end subroutine test_tmatrix


 !   subroutine test_run_one_energy(test)
 !       class(unit_test_type), intent(inout) :: test
 !       real(rp) :: ele_in
 !       type(TDynamSettings) :: settings

 !       ele_in = 0.3_rp / phys_h0
 !       settings%ns = 30
 !       settings%nt = 20
 !       settings%nb = 60
 !       settings%niter_max = 1

 !       call run_one_energy(ele_in, settings)

 !   end subroutine test_run_one_energy

end module test_dynam

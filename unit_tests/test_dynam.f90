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
 !       real(rp) :: ele_in, time 
 !       complex(rp), allocatable :: psi(:,:,:,:,:)
 !       integer :: ns, nt, nb, stat
 !       type(TDynamSettings) :: settings
 !       type(TModel) :: model_params
 !       type(TBasisMask) :: basis_mask

 !       ele_in = 0.2_rp / phys_h0
 !       ns = 40
 !       nt = 30
 !       nb = 140

 !       call get_model_parameters('model1', 'full', model_params)
 !       call init_basis_reduction(ns, nt, nb, basis_mask)
 !       basis_mask%use_mask = .false.

 !       settings%ns = ns
 !       settings%nt = nt
 !       settings%nb = nb
 !       settings%niter_max = 1

 !       allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2, 1:3))

 !       call dynamics(ele_in, psi, model_params, basis_mask, stat, settings)

 !       time = tick()
 !       call tmatrix(ele_in, psi, model_params, stat, settings)
 !       print *, 'time = ', tock(time)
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

module test_preconditioning
    use envir
    use basis
    use model_params
    use lho_operators
    use hamiltonian
    use preconditioning
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), &
        & psi(:,:,:,:,:), psi2(:,:,:,:,:), psi_in2(:,:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()

        call precalc_sqrt_for_lho_ops(140)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi_in2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2, mold=psi)
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        psi_in2 = (0.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi2, psi_in2)

    end subroutine teardown


!    subroutine test_eval(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp) :: energy, tol
!        type(TModel) :: params
!        type(THamiltonian) :: ham
!        integer :: is, it, ib, lb, j, k, jb, kb, p, q, ir, ic
!        complex(rp) :: matrix(744,744)
!
!
!        tol = 1.0e-14_rp
!        energy = 1.0_rp / phys_h0
!
!        call get_model_parameters('model1', 'frozen_asym', params)
!        call ham%init(ns, nt, nb, params)
!
!        is = 8
!        it = 0
!      !  jb = 0
!      !  kb = 0
!      !  p = 1
!      !  psi_in = (0.0_rp, 0.0_rp)
!      !  psi_in(is, it, jb, kb, p) = 1.0_rp
!
!      !  call ham%init(ns, nt, nb, params)
!      !  call ham%apply_op(psi_in, psi, energy)
!
!      !  ic = 0
!      !  do q = 1, 3
!      !      do ib = 0, nb - 1
!      !          j = lval(ib)
!      !          do lb = -j, j, 2
!      !              print *, ib, lb, q, psi(is,it,ib,lb,q)
!      !              ic = ic + 1
!      !          end do
!      !      end do
!      !  end do
!      !  print *, ic
!
!      !  stop
!
!        ic = 1
!        do p = 1, 3
!            do jb = 0, nb - 1
!                k = lval(jb)
!                do kb = -k, k, 2
!                    psi_in = (0.0_rp, 0.0_rp)
!                    psi_in(is, it, jb, kb, p) = 1.0_rp
!                    call ham%apply_op(psi_in, psi, energy)
!
!                    ir = 1
!                    do q = 1, 3
!                        do ib = 0, nb - 1
!                            j = lval(ib)
!                            do lb = -j, j, 2
!                                matrix(ir, ic) = psi(is,it,ib,lb,q)
!                                ir = ir + 1
!                            end do
!                        end do
!                    end do
!                    ic = ic + 1
!
!                    print *, ic
!                end do
!            end do
!        end do
!
!       ! open(11, file='re_matrix2.dt')
!       ! do ir = 1, 69
!       !     do ic = 1, 69
!       !         write(11, '(2E20.10)', advance='no') real(matrix(ir,ic))
!       !     end do
!       !     write(11, *)
!       ! end do
!       ! close(11)
!
!       ! open(11, file='im_matrix2.dt')
!       ! do ir = 1, 69
!       !     do ic = 1, 69
!       !         write(11, '(2E20.10)', advance='no') aimag(matrix(ir,ic))
!       !     end do
!       !     write(11, *)
!       ! end do
!       ! close(11)
!
!
!    end subroutine test_eval

 !   subroutine test_TDirectBendInversePrec(test)
 !       class(unit_test_type), intent(inout) :: test
 !       real(rp) :: energy, tol, time
 !       type(TModel) :: params
 !       type(TDirectBendInversePrec) :: prec
 !       type(THamiltonian) :: ham

 !       tol = 1.0e-14_rp
 !       energy = 1.0_rp / phys_h0

 !       call get_model_parameters('model1', 'frozen_asym', params)
 !       call prec%init(ns, nt, nb, params)

 !       time = tick()
 !       call prec%evaluate_matrices(energy)
 !       print *, 'time eval = ', tock(time)
 !       time = tick()
 !       call prec%lu_decomp()
 !       print *, 'time lu = ', tock(time)

 !       call ham%init(ns, nt, nb, params)
 !       call ham%get_initial_state(energy, 'all', psi_in)
 !       call ham%apply_op(psi_in, psi, energy)

 !       time = tick()
 !       call prec%apply_prec(psi, psi2)
 !       print *, 'time apply = ', tock(time)

 !   end subroutine test_TDirectBendInversePrec


!    subroutine test_apply_prec(test)
!        class(unit_test_type), intent(inout) :: test
!        type(TModel) :: params
!        type(TDirectBendInversePrec) :: prec
!        complex(rp), allocatable :: pa(:), pa2(:)
!        real(rp) :: energy, tol, time, xerror
!        integer :: is, it, ib, lb, d, j, n
!
!        tol = 1.0e-14_rp
!        energy = 1.0_rp / phys_h0
!
!        call get_model_parameters('model1', 'frozen_asym', params)
!        call prec%init(ns, nt, nb, params)
!
!        time = tick()
!        call prec%evaluate_matrices(energy)
!        print *, 'time eval = ', tock(time)
!        time = tick()
!        call prec%lu_decomp()
!        print *, 'time lu = ', tock(time)
!
!        ! test apply_prec by solving Pz=c with z = 1 + i and c = Pz
!        n = prec%n
!        allocate(pa(n), pa2(n))
!        pa = (0.0_rp, 0.0_rp)
!
!        ! correct solution
!        psi = (0.0_rp, 0.0_rp)
!        do d = 1, 3
!            do ib = 0, nb - 1
!                j = lval(ib)
!                do lb = -j, j, 2
!                    do it = 0, nt - 1
!                        do is = 0, ns - 1
!                            psi(is,it,ib,lb,d) = (1.0_rp, 1.0_rp)
!                        end do
!                    end do
!                end do
!            end do
!        end do
!
!        ! rhs c = Pz
!        psi_in = (0.0_rp, 0.0_rp)
!        do it = 0, nt - 1
!            do is = 0, ns - 1
!                call transform_multi_dim_bend_psi_to_one_dim(psi(is,it,:,:,:),&
!                    & pa)
!                pa2 = matmul(prec%matrices(:,:,is,it), pa)
!                call transform_one_dim_bend_psi_to_multi_dim(pa2, &
!                    & psi_in(is,it,:,:,:))
!            end do
!        end do
!
!        ! solve Pz = c and compare the numeric solution with the precise one
!        time = tick()
!        call prec%apply_prec(psi_in, psi2)
!        print *, 'time apply = ', tock(time)
!
!        xerror = 0.0_rp
!        do d = 1, 3
!            do ib = 0, nb - 1
!                j = lval(ib)
!                do lb = -j, j, 2
!                    do it = 0, nt - 1
!                        do is = 0, ns - 1
!                            xerror = xerror + abs(&
!                                & (psi2(is,it,ib,lb,d) - psi(is,it,ib,lb,d))* &
!                                & conjg(psi2(is,it,ib,lb,d) - psi(is,it,ib,lb,d)))
!                        end do
!                    end do
!                end do
!            end do
!        end do
!        print *, 'xerror = ', sqrt(xerror)
!        print *
!        call test%assert(0.0_rp, xerror, tol=tol)
!
!        
!
!    end subroutine  test_apply_prec

 

!    subroutine test_lu_decomp(test)
!        class(unit_test_type), intent(inout) :: test
!        real(rp) :: energy, tol, time, anorm, rcond
!        type(TModel) :: params
!        type(TDirectBendInversePrec) :: prec
!        complex(rp), allocatable :: a(:,:), b(:), x(:), b2(:), lu(:,:), x0(:)
!        complex(rp), allocatable :: work(:)
!        real(rp), allocatable :: rwork(:), maxima(:)
!        integer, allocatable :: ipiv(:)
!        integer :: n, info, i, j
!
!        tol = 1.0e-14_rp
!        energy = 1.0_rp / phys_h0
!
!        call get_model_parameters('model1', 'frozen_asym', params)
!        call prec%init(ns, nt, nb, params)
!        call prec%evaluate_matrices(energy)
!
!        n = size(prec%matrices, 1)
!
!        allocate(a(n,n), b(n), x(n), b2(n), lu(n,n), ipiv(n), x0(n))
!        allocate(work(5*n), rwork(5*n), maxima(n))
!        a = prec%matrices(:,:,0,0)
!
!        x0 = (3.5_rp, -0.1_rp)
!        b = matmul(a, x0)
!
!        lu = a
!        x = b
!
!        open(11, file='a_i.dt')
!        do i = 1, n
!            do j = 1, n
!                write(11, '(2E20.10)', advance='no') aimag(a(i,j))
!            end do
!            write(11, *)
!        end do
!        close(11)
!
!        time = tick()
!        call zgetrf(n, n, lu, n, ipiv, info)
!        print *, 'time = ', tock(time)
!        print *, 'zgetrf info = ', info
!
!        do i = 1, n
!            print *, i, ipiv(i)
!        end do
!
!
!        time = tick()
!        call zgetrs('N', n, 1, lu, n, ipiv, x, n, info)
!        print *, 'time = ', tock(time)
!        print *, 'zgetrs info = ', info
!
!        b2 = matmul(a, x)
!
!        print *, 'i, x0_i, x_i, b0_i, b_i'
!        do i = 1, n
!            print '(I0, 4E24.16)', i, x0(i), x(i)
!        end do
!        print *, 'x error = ', sqrt(abs(sum((x - x0) * conjg(x - x0))))
!        print *, 'r error = ', sqrt(abs(sum((b - b2) * conjg(b - b2))))
!
!        print *, 'Condition number of A'
!
!        do i = 1, n
!            maxima(i) = sum(abs(a(:,i)))
!        end do
!        anorm = maxval(maxima)
!
!        call zgecon('1', n, lu, n, anorm, rcond, work, rwork, info)
!        print *, 'zgecon info = ', info
!        print *, 'condition number of A = ', 1.0_rp / rcond
!
!    end subroutine test_lu_decomp

    subroutine test_eval(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: params
        type(TDirectBendInversePrec) :: prec
        type(THamiltonian) :: ham, reduced_ham
        complex(rp), allocatable :: phi1(:,:,:,:,:), phi2(:,:,:,:,:)
        real(rp) :: energy, tol, time, error
        integer :: is, it, ib, lb, d, j, n

        tol = 1.0e-14_rp
        energy = 1.2_rp / phys_h0

        n = 10
        allocate(phi1(0:n-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(phi2(0:n-1,0:nt-1,0:nb-1,-2:2,3))
        phi1 = (0.0_rp, 0.0_rp)
        phi2 = (0.0_rp, 0.0_rp)

        call get_model_parameters('model1', 'frozen_asym', params)

        call ham%init(ns, nt, nb, params)
        call reduced_ham%init(n, nt, nb, params)

        psi = (0.0_rp, 0.0_rp)

        is = 6
        it = 4

        psi(is,it,0,0,1) = 1.0_rp
        phi1(is,it,0,0,1) = 1.0_rp

        call ham%apply_op(psi, psi2, energy)
        call reduced_ham%apply_op(phi1, phi2, energy)

        error = 0.0_rp
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    !do it = 0, nt - 1
                    !    do is = 0, n - 1
                            print *, real(psi2(is,it,ib,lb,d)), &
                                & real(phi2(is,it,ib,lb,d))
                        error = error + abs(psi2(is,it,ib,lb,d) - phi2(is,it,ib,lb,d))**2
                    !    end do
                    !end do
                end do
            end do
        end do
        print *, 'error = ', error



       ! call prec%init(ns, nt, nb, params)

       ! time = tick()
       ! call prec%evaluate_matrices(energy)
       ! print *, 'time eval = ', tock(time)
       ! time = tick()
       ! call prec%lu_decomp()
       ! print *, 'time lu = ', tock(time)

    end subroutine test_eval


end module test_preconditioning

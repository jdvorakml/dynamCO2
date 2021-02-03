module test_basis

    use envir
    use basis
    use zofu
    implicit none

    integer, private :: ns = 30, nt = 20, nb = 60
    complex(rp), allocatable, private :: vib1(:,:,:,:), vib2(:,:,:,:)
    complex(rp), allocatable, private :: vib3(:,:,:,:)
    complex(rp), allocatable, private :: psi1(:,:,:,:,:), psi2(:,:,:,:,:)
    complex(rp), allocatable, private :: psi3(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: is, it, ib, lb, j, pp, d

        allocate(vib1(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(vib2(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(vib3(0:ns-1,0:nt-1,0:nb-1,-2:2))
        vib1 = (0.0_rp, 0.0_rp)
        vib2 = (0.0_rp, 0.0_rp)
        vib3 = (0.0_rp, 0.0_rp)

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb
                        vib1(is,it,ib,lb) = (-1)*pp &
                            & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                    end do
                end do
            end do
        end do

        do ib = 0, nb - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb
                        vib2(is,it,ib,lb) = (-1)*pp &
                            & * (-0.83_rp, 0.79_rp) * exp(-3.3_rp * pp)
                    end do
                end do
            end do
        end do

        allocate(psi1(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi3(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)

        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            pp = is+it+ib+lb+d
                            psi1(is,it,ib,lb,d) = (-1)*pp &
                                & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                        end do
                    end do
                end do
            end do
        end do
        do d = 1, 3
            do ib = 0, nb - 1
                j = lval(ib)
                do lb = -j, j, 2
                    do it = 0, nt - 1
                        do is = 0, ns - 1
                            pp = is+it+ib+lb+d
                            psi2(is,it,ib,lb,d) = (-1)*pp &
                                & * (-0.83_rp, 0.79_rp) * exp(-3.3_rp * pp)
                        end do
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(vib1, vib2, vib3)
        deallocate(psi1, psi2, psi3)

    end subroutine teardown


    subroutine test_init_basis_reduction(test)
        class(unit_test_type), intent(inout) :: test
        type(TBasisMask) :: basis
        real(rp) :: time
        integer :: ns, nt, nb, is, it, ib, n, id, n2

        ns = 30
        nt = 20
        nb = 60

        call init_basis_reduction(ns, nt, nb, basis)

        n = 0
        do ib = 0, nb - 1
            do it = 0, nt - 1
                do is = 0, ns - 1
                    !print *, is, it, ib, basis%mask(is, it, ib)
                    if (basis%mask(is, it, ib)) n = n + 1
                end do
            end do
        end do

        print *, 'N = ', ns * nt * nb
        print *, 'sum = ', n

        open(newunit=id, file='basis.dt')
        do ib = 0, nb - 1
            do it = 0, nt - 1
                do is = 0, ns - 1
                    if (basis%mask(is, it, ib)) write(id, *) it, ib, is
                end do
            end do
        end do
        close(id)


        time = tick()
        n = 0
        do ib = 0, nb - 1
            do it = 0, nt - 1
                do is = 0, ns - 1
                    if (basis%mask(is, it, ib)) n = n + 1
                end do
            end do
        end do
        time = tock(time)
        print *, n
        print *, 'time = ', time, ' s'

        time = tick()
        n2 = 0
        do ib = 0, nb - 1
            do it = 0, basis%nt_for_ib(ib) - 1
                do is = 0, basis%ns_for_it_ib(it, ib) - 1
                    n2 = n2 + 1
                end do
            end do
        end do
        time = tock(time)
        print *, n2
        print *, 'time = ', time, ' s'
        call test%assert(n, n2)

        time = tick()
        n2 = 0
        do ib = 0, nb - 1
            do is = 0, basis%ns_for_ib(ib) - 1
                do it = 0, basis%nt_for_is_ib(is, ib) - 1
                    n2 = n2 + 1
                end do
            end do
        end do
        time = tock(time)
        print *, n2
        print *, 'time = ', time, ' s'
        call test%assert(n, n2)

        time = tick()
        n2 = 0
        do it = 0, nt - 1
            do is = 0, basis%ns_for_it(it) - 1
                do ib = 0, basis%nb_for_is_it(is, it) - 1
                    n2 = n2 + 1
                end do
            end do
        end do
        time = tock(time)
        print *, n2
        print *, 'time = ', time, ' s'
        call test%assert(n, n2)

    end subroutine test_init_basis_reduction


    subroutine test_add_vib1_to_vib2(test)
        class(unit_test_type), intent(inout) :: test
        type(TBasisMask) :: basis_mask
        complex(rp) :: g, f
        real(rp) :: tol, time

        tol = 1.0e-14_rp

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        vib3 = (0.0_rp, 0.0_rp)
        time = tick()
        vib3 = vib3 + vib1
        vib3 = vib3 + vib2
        print *, 'time = ', tock(time)
        g = sum(vib3)

        vib3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_vib1_to_vib2(vib1, vib3)
        call add_vib1_to_vib2(vib2, vib3)
        print *, 'time = ', tock(time)
        f = sum(vib3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        tol = 1.0e-6_rp
        vib3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_vib1_to_vib2(vib1, vib3, basis_mask)
        call add_vib1_to_vib2(vib2, vib3, basis_mask)
        print *, 'time = ', tock(time)
        f = sum(vib3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_add_vib1_to_vib2


    subroutine test_add_psi1_to_psi2(test)
        class(unit_test_type), intent(inout) :: test
        type(TBasisMask) :: basis_mask
        complex(rp) :: g, f
        real(rp) :: tol, time

        tol = 1.0e-14_rp

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        psi3 = psi3 + psi1
        psi3 = psi3 + psi2
        print *, 'time = ', tock(time)
        g = sum(psi3)

        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_psi1_to_psi2(psi1, psi3)
        call add_psi1_to_psi2(psi2, psi3)
        print *, 'time = ', tock(time)
        f = sum(psi3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        tol = 1.0e-6_rp
        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_psi1_to_psi2(psi1, psi3, basis_mask)
        call add_psi1_to_psi2(psi2, psi3, basis_mask)
        print *, 'time = ', tock(time)
        f = sum(psi3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_add_psi1_to_psi2


    subroutine test_add_multiple_of_psi1_to_psi2(test)
        class(unit_test_type), intent(inout) :: test
        type(TBasisMask) :: basis_mask
        complex(rp) :: g, f
        real(rp) :: tol, time, cr
        complex(rp) :: cc

        tol = 1.0e-14_rp
        cr = -1.0_rp
        cc = (0.379_rp, -0.571_rp)

        call init_basis_reduction(ns, nt, nb, basis_mask)
        basis_mask%use_mask = .true.

        print *
        print *

        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        psi3 = psi3 + cr * psi1
        psi3 = psi3 + cc * psi2
        print *, 'time = ', tock(time)
        g = sum(psi3)

        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_multiple_of_psi1_to_psi2(cr, psi1, psi3)
        call add_multiple_of_psi1_to_psi2(cc, psi2, psi3)
        print *, 'time = ', tock(time)
        f = sum(psi3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        tol = 1.0e-6_rp
        psi3 = (0.0_rp, 0.0_rp)
        time = tick()
        call add_multiple_of_psi1_to_psi2(cr, psi1, psi3, basis_mask)
        call add_multiple_of_psi1_to_psi2(cc, psi2, psi3, basis_mask)
        print *, 'time = ', tock(time)
        f = sum(psi3)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_add_multiple_of_psi1_to_psi2


    subroutine test_vib_fn_expansion_x_repr(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi(:,:,:,:)
        complex(rp) :: c0, c1, c2, c3, c4, g, f
        real(rp) :: s0, t0, r0, tol, xs, xt, r, phi
        integer :: ns, nt, nb

        ns = 10
        nt = 4
        nb = 5

        tol = 1e-8_rp
        xs = -1.26_rp
        xt = 0.68_rp
        r = 0.53_rp
        phi = 6.09_rp

        s0 = 1.36_rp
        t0 = 0.87_rp
        r0 = 0.245_rp

        c0 = 2.34_rp
        c1 = -3.68_rp
        c2 = 7.81_rp
        c3 = -0.26_rp * imag_i
        c4 = (-9.98_rp, 6.78_rp)

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -2:2))
        psi = (0.0_rp, 0.0_rp)
        psi(0,0,0,0) = c0
        psi(6,0,0,0) = c1
        psi(5,3,4,2) = c2
        psi(0,0,3,-1) = c3
        psi(2,3,4,0) = c4

        g = (0.0_rp, 0.0_rp)
        g = g + c0 * vib_basis_fn_x_repr(0,0,0,0,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c1 * vib_basis_fn_x_repr(6,0,0,0,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c2 * vib_basis_fn_x_repr(5,3,4,2,xs,xt,r,phi, s0=s0,t0=t0, &
            & r0=r0)
        g = g + c3 * vib_basis_fn_x_repr(0,0,3,-1,xs,xt,r,phi, s0=s0, t0=t0, &
            & r0=r0)
        g = g + c4 * vib_basis_fn_x_repr(2,3,4,0,xs,xt,r,phi, s0=s0, t0=t0, & 
            & r0=r0)
        f = vib_fn_expansion_x_repr(psi, xs, xt, r, phi, s0=s0, t0=t0, r0=r0)

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        deallocate(psi)
        
    end subroutine test_vib_fn_expansion_x_repr


    subroutine test_get_number_of_bend_states(test)
        class(unit_test_type), intent(inout) :: test
        integer :: n, nb, nbmax, j, lb, n2

        nbmax = 30
        n = 0
        do nb = 0, nbmax
            j = lval(nb)
            do lb = -j, j, 2
                n = n + 1
            end do
        end do

        n2 = get_number_of_bend_states(nbmax)

        !print *, n
        !print *, n2

        call test%assert(n, n2)

        nbmax = 79
        n = 0
        do nb = 0, nbmax
            j = lval(nb)
            do lb = -j, j, 2
                n = n + 1
            end do
        end do

        n2 = get_number_of_bend_states(nbmax)

        !print *, n
        !print *, n2

        call test%assert(n, n2)

        nbmax = 0
        n = 0
        do nb = 0, nbmax
            j = lval(nb)
            do lb = -j, j, 2
                n = n + 1
            end do
        end do

        n2 = get_number_of_bend_states(nbmax)

        !print *, n
        !print *, n2

        call test%assert(n, n2)

    end subroutine test_get_number_of_bend_states


    subroutine test_transform_multi_to_one_dim_bend_psi(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi_one(:)
        complex(rp), allocatable :: psi_one2(:)
        real(rp) :: s, tol
        integer :: n, i 

        tol = 1.0e-14_rp

        n = 3 * get_number_of_bend_states(nb-1)
        allocate(psi_one(n))
        allocate(psi_one2(n))

        call transform_multi_dim_bend_psi_to_one_dim(psi1(0,0,:,:,:), psi_one)

        psi3 = (0.0_rp, 0.0_rp)

        call transform_one_dim_bend_psi_to_multi_dim(psi_one, psi3(0,0,:,:,:))

        print *
        print *
        s = abs(sum(psi1(0,0,:,:,:) - psi3(0,0,:,:,:)))
        print *, s
        call test%assert(0.0_rp, s, tol=tol)


        do i = 1, n
            psi_one(i) = (0.57_rp, -0.97_rp) * i * i * (-1)**i
        end do

        call transform_one_dim_bend_psi_to_multi_dim(psi_one, psi3(0,0,:,:,:))
        call transform_multi_dim_bend_psi_to_one_dim(psi3(0,0,:,:,:), psi_one2)
        s = abs(sum(psi_one - psi_one2))
        print *, s
        call test%assert(0.0_rp, s, tol=tol)

    end subroutine test_transform_multi_to_one_dim_bend_psi


end module test_basis

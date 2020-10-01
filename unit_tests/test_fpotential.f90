module test_fpotential

    use envir
    use general
    use basis
    use model
    use fpotential
    use fpotential_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:), psi_in(:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, j, pp

        !ns = 12
        !nt = 8
        !nb = 8
        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

        !psi_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = 0, 0, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        pp = is+it+ib+lb
                        psi_in(is,it,ib,lb) = (-1)*pp &
                            & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in)

    end subroutine teardown


    subroutine test_f_pp_0(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol, tot_energy

        tol = 1.0e-10_rp
        tot_energy = 0.13_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_vde_params(params)

        !time = tick()
        !g2 = f_pp_0_x_repr_v2(psi_in, tot_energy, s, t, rho, phi, params)
        !print *, 'time = ', tock(time)

        g = f_pp_0_x_repr(psi_in, tot_energy, s, t, rho, phi, params)

        call f_pp_0(psi_in, psi, tot_energy, params)
        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        !call test%assert(real(g), real(g2), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
        !call test%assert(aimag(g), aimag(g2), tol=tol)
 
    end subroutine test_f_pp_0

    
    subroutine test_f_pp_z(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol, tot_energy

        tol = 1.0e-10_rp
        tot_energy = 0.13_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_vde_params(params)

        g = f_pp_z_x_repr(psi_in, tot_energy, s, t, rho, phi, params)

        call f_pp_z(psi_in, psi, tot_energy, params)
        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
 
    end subroutine test_f_pp_z


    subroutine test_f_mm_z(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: s, t, rho, phi, tol, tot_energy, time

        tol = 1.0e-10_rp
        tot_energy = 0.13_rp
        s = 0.93_rp
        t = 1.32_rp
        rho = 1.71_rp
        phi = -2.16_rp

        call init_vde_params(params)

        time = tick()
        g = f_mm_z_x_repr(psi_in, tot_energy, s, t, rho, phi, params)
        print *, 'time = ', tock(time)

        time = tick()
        call f_mm_z(psi_in, psi, tot_energy, params)
        print *, 'time = ', tock(time)
        f = vib_fn_expansion_x_repr(psi, s, t, rho, phi)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
 
    end subroutine test_f_mm_z


end module test_fpotential

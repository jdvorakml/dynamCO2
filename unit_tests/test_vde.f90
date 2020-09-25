module test_vde

    use envir
    use general
    use basis
    use model
    use vde
    use vde_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi_in(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in)

    end subroutine teardown


    subroutine test_vde_pp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 1
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_pp_x_repr(psi_in, energy, s, t, rho, phi, params)
        call vde_pp(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
 
    end subroutine test_vde_pp

   
    subroutine test_vde_ps(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 1
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_ps_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_ps(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_ps


    subroutine test_vde_pm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 1
        energy = 0.1_rp
        s = 2.36_rp
        t = 3.67_rp
        rho = 4.64_rp
        phi = 8.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_pm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_pm(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_pm


    subroutine test_vde_pz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 1
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_pz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_pz(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_pz

 
    subroutine test_vde_sp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 2
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_sp_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_sp(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_sp


    subroutine test_vde_ss(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 2
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_ss_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_ss(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_ss


    subroutine test_vde_sm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 2
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)
 
        call init_vde_params(params)

        g = vde_sm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_sm(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_sm


    subroutine test_vde_sz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 2
        energy = 0.1_rp
        s = 1.36_rp
        t = 0.67_rp
        rho = 2.64_rp
        phi = 3.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)
 
        call init_vde_params(params)

        g = vde_sz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_sz(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_sz


    subroutine test_vde_mp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 3
        energy = 0.1_rp
        s = 0.83_rp
        t = 1.47_rp
        rho = 1.17_rp
        phi = 6.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_mp_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_mp(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_mp


    subroutine test_vde_ms(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 3
        energy = 0.1_rp
        s = 0.83_rp
        t = 1.47_rp
        rho = 1.17_rp
        phi = 6.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_ms_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_ms(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_ms


    subroutine test_vde_mm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 3
        energy = 0.1_rp
        s = 0.83_rp
        t = 1.47_rp
        rho = 1.17_rp
        phi = 6.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_mm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_mm(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_mm


    subroutine test_vde_mz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol
        integer :: d

        tol = 1.0e-10_rp
        d = 3
        energy = 0.1_rp
        s = 0.83_rp
        t = 1.47_rp
        rho = 1.17_rp
        phi = 6.15_rp

        psi_in = (0.0_rp, 0.0_rp)
        psi_in(0,0,0,0,d) = (1.0_rp, 0.0_rp)

        call init_vde_params(params)

        g = vde_mz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_mz(energy, psi_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_mz


end module test_vde

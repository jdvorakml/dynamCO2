module test_vde

    use envir
    use general
    use basis
    use model
    use vde
    use vde_x_repr
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max,3))
        psi = (0.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi)

    end subroutine teardown


    subroutine test_vde_Pp_pp(test)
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

        call init_vde_params(params)

        g = vde_Pp_pp_x_repr(energy, s, t, rho, phi, params)

        call vde_Pp_pp(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pp_pp

   
    subroutine test_vde_Pp_s(test)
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

        call init_vde_params(params)

        g = vde_Pp_s_x_repr(energy, s, t, rho, phi, params)

        call vde_Pp_s(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pp_s


    subroutine test_vde_Pp_pm(test)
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

        call init_vde_params(params)

        g = vde_Pp_pm_x_repr(energy, s, t, rho, phi, params)

        call vde_Pp_pm(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pp_pm


    subroutine test_vde_Pp_pz(test)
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

        call init_vde_params(params)

        g = vde_Pp_pz_x_repr(energy, s, t, rho, phi, params)

        call vde_Pp_pz(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pp_pz

 
    subroutine test_vde_S_pp(test)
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

        call init_vde_params(params)

        g = vde_S_pp_x_repr(energy, s, t, rho, phi, params)

        call vde_S_pp(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_S_pp


    subroutine test_vde_S_s(test)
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

        call init_vde_params(params)

        g = vde_S_s_x_repr(energy, s, t, rho, phi, params)

        call vde_S_s(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_S_s


    subroutine test_vde_S_pm(test)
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

        call init_vde_params(params)

        g = vde_S_pm_x_repr(energy, s, t, rho, phi, params)

        call vde_S_pm(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_S_pm


    subroutine test_vde_S_pz(test)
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

        call init_vde_params(params)

        g = vde_S_pz_x_repr(energy, s, t, rho, phi, params)

        call vde_S_pz(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_S_pz


    subroutine test_vde_Pm_pp(test)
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

        call init_vde_params(params)

        g = vde_Pm_pp_x_repr(energy, s, t, rho, phi, params)

        call vde_Pm_pp(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pm_pp


    subroutine test_vde_Pm_s(test)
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

        call init_vde_params(params)

        g = vde_Pm_s_x_repr(energy, s, t, rho, phi, params)

        call vde_Pm_s(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pm_s


    subroutine test_vde_Pm_pm(test)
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

        call init_vde_params(params)

        g = vde_Pm_pm_x_repr(energy, s, t, rho, phi, params)

        call vde_Pm_pm(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pm_pm


    subroutine test_vde_Pm_pz(test)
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

        call init_vde_params(params)

        g = vde_Pm_pz_x_repr(energy, s, t, rho, phi, params)

        call vde_Pm_pz(energy, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_Pm_pz


end module test_vde

module test_vde

    use envir
    use general
    use basis
    use model_params
    use lho_operators
    use vde
    use vde_x_repr
    use wf_tools
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), vib_in(:,:,:,:)
    complex(rp), allocatable, private :: psi2(:,:,:,:,:)
    complex(rp), allocatable, private :: psi3(:,:,:,:,:)
    complex(rp), allocatable, private :: psi4(:,:,:,:,:)
    complex(rp), allocatable, private :: psi5(:,:,:,:,:)
    complex(rp), allocatable, private :: psi_in(:,:,:,:,:), vib_out(:,:,:,:)
    complex(rp), allocatable, private :: vib(:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, pp, d

        ns = 30
        nt = 20
        nb = 60

        call precalc_sqrt_for_lho_ops(80)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(vib_in(0:ns-1,0:nt-1,0:nb-1,-2:2))
        psi = (0.0_rp, 0.0_rp)
        vib_in = (0.0_rp, 0.0_rp)
        vib_in(0,0,0,0) = (1.0_rp, 0.0_rp)

        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(vib_out(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(vib(0:ns-1,0:nt-1,0:nb-1,-2:2))
        psi_in = (0.0_rp, 0.0_rp)
        vib_out = (0.0_rp, 0.0_rp)
        vib = (0.0_rp, 0.0_rp)

        allocate(psi2, mold=psi)
        allocate(psi3, mold=psi)
        allocate(psi4, mold=psi)
        allocate(psi5, mold=psi)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)
        psi4 = (0.0_rp, 0.0_rp)
        psi5 = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, vib_in, psi_in, vib_out, psi2, psi3, psi4)

    end subroutine teardown


    subroutine test_vde_in_pp(test)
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

        g = vde_in_pp_x_repr(vib_in, energy, s, t, rho, phi, params)
        call vde_in_pp(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)
 
    end subroutine test_vde_in_pp

   
    subroutine test_vde_in_ps(test)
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

        g = vde_in_ps_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_ps(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_ps


    subroutine test_vde_in_pm(test)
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

        g = vde_in_pm_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_pm(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_pm


    subroutine test_vde_in_pz(test)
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

        g = vde_in_pz_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_pz(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_pz

 
    subroutine test_vde_in_sp(test)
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

        g = vde_in_sp_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_sp(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_sp


    subroutine test_vde_in_ss(test)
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

        g = vde_in_ss_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_ss(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_ss


    subroutine test_vde_in_sm(test)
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

        g = vde_in_sm_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_sm(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_sm


    subroutine test_vde_in_sz(test)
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

        g = vde_in_sz_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_sz(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_sz


    subroutine test_vde_in_mp(test)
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

        g = vde_in_mp_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_mp(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_mp


    subroutine test_vde_in_ms(test)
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

        g = vde_in_ms_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_ms(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_ms


    subroutine test_vde_in_mm(test)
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

        g = vde_in_mm_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_mm(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_mm


    subroutine test_vde_in_mz(test)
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

        g = vde_in_mz_x_repr(vib_in, energy, s, t, rho, phi, params)

        call vde_in_mz(energy, vib_in, psi, params)
        f = vib_fn_expansion_x_repr(psi(:,:,:,:,d), s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_in_mz


    subroutine test_vde_out_pp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_pp_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_pp(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_pp


    subroutine test_vde_out_ps(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_ps_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_ps(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_ps


    subroutine test_vde_out_pm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_pm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_pm(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_pm


    subroutine test_vde_out_pz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_pz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_pz(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_pz


    subroutine test_vde_out_sp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_sp_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_sp(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_sp


    subroutine test_vde_out_ss(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_ss_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_ss(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_ss


    subroutine test_vde_out_sm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_sm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_sm(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_sm


    subroutine test_vde_out_sz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_sz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_sz(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_sz


    subroutine test_vde_out_mp(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_mp_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_mp(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_mp


    subroutine test_vde_out_ms(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_ms_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_ms(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_ms

    
    subroutine test_vde_out_mm(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        g = vde_out_mm_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_mm(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)

        !print *, g
        !print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_mm


    subroutine test_vde_out_mz(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g, f
        real(rp) :: energy, s, t, rho, phi, tol

        tol = 1.0e-10_rp
        energy = 0.124_rp
        s = 0.67_rp
        t = -1.18_rp
        rho = 0.47_rp
        phi = -3.15_rp

        call init_vde_params(params)

        psi_in = (0.0_rp, 0.0_rp)
        g = vde_out_mz_x_repr(psi_in, energy, s, t, rho, phi, params)

        call vde_out_mz(energy, psi_in, vib_out, params)
        f = vib_fn_expansion_x_repr(vib_out, s, t, rho, phi)
        
        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_vde_out_mz


    subroutine test_vde_in_one_e_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.024_rp

        call init_vde_params(params)

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in(energy, 'Pi+', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2

        call vde_in_one_e_sym(energy, 'p+', vib_in, psi, params)
        
        g = sum(conjg(psi_in - psi) * (psi_in - psi))
        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


        psi_in = (0.0_rp, 0.0_rp)
        call vde_in(energy, 'Pi+', 's', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 's', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 's', vib_in, psi2, params)
        psi_in = psi_in + psi2

        call vde_in_one_e_sym(energy, 's', vib_in, psi, params)
        
        g = sum(conjg(psi_in - psi) * (psi_in - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


        psi_in = (0.0_rp, 0.0_rp)
        call vde_in(energy, 'Pi+', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2

        call vde_in_one_e_sym(energy, 'p-', vib_in, psi, params)
        
        g = sum(conjg(psi_in - psi) * (psi_in - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


        psi_in = (0.0_rp, 0.0_rp)
        call vde_in(energy, 'Pi+', 'pz', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 'pz', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 'pz', vib_in, psi2, params)
        psi_in = psi_in + psi2

        call vde_in_one_e_sym(energy, 'pz', vib_in, psi, params)
        
        g = sum(conjg(psi_in - psi) * (psi_in - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)


        psi_in = (0.0_rp, 0.0_rp)
        call vde_in(energy, 'Pi+', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 'p+', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi+', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Sigma', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2
        call vde_in(energy, 'Pi-', 'p-', vib_in, psi2, params)
        psi_in = psi_in + psi2

        call vde_in_one_e_sym(energy, 'p', vib_in, psi, params)
        
        g = sum(conjg(psi_in - psi) * (psi_in - psi))
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_vde_in_one_e_sym


    subroutine test_vde_out_one_e_sym(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: f, g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.024_rp

        call init_vde_params(params)

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_one_e_sym(energy, 'p+', vib_in, psi_in, params)

        call vde_out_one_e_sym(energy, 'p+', psi_in, vib, params)
        f = sum(conjg(vib_in) * vib)

        call vde_in_one_e_sym(energy, 'p-', vib_in, psi_in, params)
        call vde_out_one_e_sym(energy, 'p-', psi_in, vib, params)
        g = sum(conjg(vib_in) * vib)

        print *, f
        print *, g
        call test%assert(real(f), real(g), tol=tol)
        call test%assert(aimag(f), aimag(g), tol=tol)

       
    end subroutine test_vde_out_one_e_sym

 
end module test_vde

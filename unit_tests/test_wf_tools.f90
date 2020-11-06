module test_wf_tools

    use envir
    use model_params
    use hamiltonian
    use vde
    use wf_tools
    use zofu

    complex(rp), allocatable, private :: psi(:,:,:,:,:), vib_in(:,:,:,:)
    complex(rp), allocatable, private :: psi2(:,:,:,:,:)
    complex(rp), allocatable, private :: psi_in(:,:,:,:,:)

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
        psi_in = (0.0_rp, 0.0_rp)

        allocate(psi2, mold=psi)
        psi2 = (0.0_rp, 0.0_rp)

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

        deallocate(psi, vib_in, psi_in, psi2)

    end subroutine teardown


    subroutine test_extract_sym_part_of_wf(test)
        class(unit_test_type), intent(inout) :: test
        type(TVdeParams) :: params
        complex(rp) :: g
        real(rp) :: energy, tol

        tol = 1.0e-14_rp
        energy = 0.124_rp

        call init_vde_params(params)

        psi_in = (0.0_rp, 0.0_rp)
        call vde_in_all_states(energy, vib_in, psi_in, params)

        call extract_sym_part_of_wf('p+', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('s', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('p-', psi_in, psi2)
        psi = psi + psi2
        call extract_sym_part_of_wf('pz', psi_in, psi2)
        psi = psi + psi2

        g = sum(conjg(psi_in - psi) * (psi_in - psi))

        print *
        print *, g
        call test%assert(0.0_rp, real(g), tol=tol)
        call test%assert(0.0_rp, aimag(g), tol=tol)

    end subroutine test_extract_sym_part_of_wf


    subroutine test_save_and_load_wf(test)
        class(unit_test_type), intent(inout) :: test
        complex(rp), allocatable :: psi(:,:,:,:,:)
        complex(rp), allocatable :: psi2(:,:,:,:,:)
        type(THamiltonian) :: ham
        integer :: ns, nb, nt, lb_max, nd
        real(rp) :: ele_in, tot_energy, ele_in2, norm, tol

        tol = 1.0e-14_rp
        ele_in = 1.0_rp / phys_h0
        tot_energy = ele_in + neutral_energy(0, 0, 0)
        ns = 30
        nt = 20
        nb = 60
        lb_max = 2
        nd = 3

        allocate(psi(0:ns-1, 0:nt-1, 0:nb-1, -lb_max:lb_max, nd))
        allocate(psi2(0:ns-1, 0:nt-1, 0:nb-1, -lb_max:lb_max, nd))

        call ham%init(ns, nt, nb)
        call ham%get_initial_state(ele_in, 'all', psi)

        print *, 'ele_in = ', ele_in

        call save_wf_to_file(psi, ele_in, 'psi.dt')

        call load_wf_from_file('psi.dt', ele_in2, psi2)

        norm = psi_norm(psi - psi2)
        print *, 'norm = ', norm
        call test%assert(0.0_rp, norm, tol=tol)

        deallocate(psi)

    end subroutine test_save_and_load_wf

end module

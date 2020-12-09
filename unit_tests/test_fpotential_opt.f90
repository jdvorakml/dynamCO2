module test_fpotential_opt

    use envir
    use model_params
    use lho_operators
    use fpotential
    use fpotential_opt
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:), psi_in(:,:,:,:), &
        & psi1(:,:,:,:), psi2(:,:,:,:), psi3(:,:,:,:), psi_in2(:,:,:,:)
    complex(rp), allocatable, private :: full_psi_in(:,:,:,:,:), &
        & full_psi(:,:,:,:,:), full_psi_in2(:,:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60
    type(TVdeParams) :: vde_params

    contains

    subroutine setup()
        integer :: is, it, ib, lb, pp, d
        type(TModel) :: params

        call get_model_parameters('model1', 'full', params)
        vde_params = params%vde_params

        call precalc_sqrt_for_lho_ops(max(ns,nt,nb)+10)
        call alloc_aux_arrays_for_f(ns, nt, nb)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2))
        allocate(psi1, mold=psi)
        allocate(psi2, mold=psi)
        allocate(psi3, mold=psi)
        allocate(psi_in2, mold=psi_in)
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)
        psi1 = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)
        psi3 = (0.0_rp, 0.0_rp)
        psi_in2 = (0.0_rp, 0.0_rp)

        lb = 0
        do ib = 0, nb - 1, 2
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pp = is+it+ib+lb
                    psi_in(is,it,ib,lb) = (-1)*pp &
                        & * (0.175_rp, -0.23_rp) * exp(-3.5_rp * pp)
                end do
            end do
        end do

        lb = 0
        do ib = 0, nb - 1, 2
            do it = 0, nt - 1
                do is = 0, ns - 1
                    pp = is+it+ib+lb
                    psi_in2(is,it,ib,lb) = (-1)*pp &
                        & * (0.175_rp, 0.0_rp) * exp(-3.5_rp * pp)
                end do
            end do
        end do

        allocate(full_psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(full_psi_in(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(full_psi_in2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        full_psi = (0.0_rp, 0.0_rp)
        full_psi_in = (0.0_rp, 0.0_rp)
        full_psi_in2 = (0.0_rp, 0.0_rp)

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        full_psi_in(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.675_rp, 0.73_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

        lb = 0
        do d = 1, 3
            do ib = 0, nb - 1, 2
                do it = 0, nt - 1
                    do is = 0, ns - 1
                        pp = is+it+ib+lb+d
                        full_psi_in2(is,it,ib,lb,d) = (-1)*pp &
                            & * (0.728_rp, 0.0_rp) * exp(-2.5_rp * pp)
                    end do
                end do
            end do
        end do

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi_in, psi1, psi2, psi3, psi_in2)
        deallocate(full_psi, full_psi_in, full_psi_in2)

    end subroutine teardown


    subroutine test_f_energy_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, alp1, alp2, b1, b2, g, f

        tol = 1e-14_rp
        tot_energy = 0.087_rp

        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)

        ! vpp0 & vpp0 
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%vpp0%alp
        b2 = vde_params%vpp0%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_vpp0)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp0 & vpp2b1 
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%vpp2b%alp1
        b2 = vde_params%vpp2b%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_vpp2b1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp0 & vpp2b2 
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%vpp2b%alp2
        b2 = vde_params%vpp2b%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_vpp2b2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp0 & vpp2u
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%vpp2u%alp
        b2 = vde_params%vpp2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_vpp2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b1 & vpp2b1
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%vpp2b%alp1
        b2 = vde_params%vpp2b%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_vpp2b1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b1 & vpp2b2
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%vpp2b%alp2
        b2 = vde_params%vpp2b%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_vpp2b2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b1 & vpp2u
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%vpp2u%alp
        b2 = vde_params%vpp2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_vpp2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b2 & vpp2b2
        alp1 = vde_params%vpp2b%alp2
        b1 = vde_params%vpp2b%b2
        alp2 = vde_params%vpp2b%alp2
        b2 = vde_params%vpp2b%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b2_vpp2b2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b2 & vpp2u
        alp1 = vde_params%vpp2b%alp2
        b1 = vde_params%vpp2b%b2
        alp2 = vde_params%vpp2u%alp
        b2 = vde_params%vpp2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b2_vpp2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
      
        ! vpp2u & vpp2u
        alp1 = vde_params%vpp2u%alp
        b1 = vde_params%vpp2u%b
        alp2 = vde_params%vpp2u%alp
        b2 = vde_params%vpp2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2u_vpp2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
      
        ! wpp1 & wpp1
        alp1 = vde_params%wpp%alp1
        b1 = vde_params%wpp%b1
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wpp1_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
       
        ! wpp1 & wpp2
        alp1 = vde_params%wpp%alp1
        b1 = vde_params%wpp%b1
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wpp1_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! wpp2 & wpp2
        alp1 = vde_params%wpp%alp2
        b1 = vde_params%wpp%b2
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wpp2_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vsp & vsp
        alp1 = vde_params%vsp%alp
        b1 = vde_params%vsp%b
        alp2 = vde_params%vsp%alp
        b2 = vde_params%vsp%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vsp_vsp)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vss0 & vss0
        alp1 = vde_params%vss0%alp
        b1 = vde_params%vss0%b
        alp2 = vde_params%vss0%alp
        b2 = vde_params%vss0%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss0_vss0)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vss0 & vss2b
        alp1 = vde_params%vss0%alp
        b1 = vde_params%vss0%b
        alp2 = vde_params%vss2b%alp
        b2 = vde_params%vss2b%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss0_vss2b)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vss0 & vss2u
        alp1 = vde_params%vss0%alp
        b1 = vde_params%vss0%b
        alp2 = vde_params%vss2u%alp
        b2 = vde_params%vss2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss0_vss2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vss2b & vss2b
        alp1 = vde_params%vss2b%alp
        b1 = vde_params%vss2b%b
        alp2 = vde_params%vss2b%alp
        b2 = vde_params%vss2b%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss2b_vss2b)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vss2b & vss2u
        alp1 = vde_params%vss2b%alp
        b1 = vde_params%vss2b%b
        alp2 = vde_params%vss2u%alp
        b2 = vde_params%vss2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss2b_vss2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
       
        ! vss2u & vss2u
        alp1 = vde_params%vss2u%alp
        b1 = vde_params%vss2u%b
        alp2 = vde_params%vss2u%alp
        b2 = vde_params%vss2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vss2u_vss2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
       
        ! vsz & vsz
        alp1 = vde_params%vsz%alp
        b1 = vde_params%vsz%b
        alp2 = vde_params%vsz%alp
        b2 = vde_params%vsz%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vsz_vsz)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
        ! vpp0 & vsp 
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%vsp%alp
        b2 = vde_params%vsp%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_vsp)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)





        ! vpp2b1 & vsp 
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%vsp%alp
        b2 = vde_params%vsp%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_vsp)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b2 & vsp 
        alp1 = vde_params%vpp2b%alp2
        b1 = vde_params%vpp2b%b2
        alp2 = vde_params%vsp%alp
        b2 = vde_params%vsp%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b2_vsp)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2u & vsp 
        alp1 = vde_params%vpp2u%alp
        b1 = vde_params%vpp2u%b
        alp2 = vde_params%vsp%alp
        b2 = vde_params%vsp%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2u_vsp)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp0 & wpp1
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b1 & wpp1
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b2 & wpp1
        alp1 = vde_params%vpp2b%alp2
        b1 = vde_params%vpp2b%b2
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b2_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2u & wpp1
        alp1 = vde_params%vpp2u%alp
        b1 = vde_params%vpp2u%b
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2u_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp0 & wpp2
        alp1 = vde_params%vpp0%alp
        b1 = vde_params%vpp0%b
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp0_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b1 & wpp2
        alp1 = vde_params%vpp2b%alp1
        b1 = vde_params%vpp2b%b1
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b1_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2b2 & wpp2
        alp1 = vde_params%vpp2b%alp2
        b1 = vde_params%vpp2b%b2
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2b2_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpp2u & wpp2
        alp1 = vde_params%vpp2u%alp
        b1 = vde_params%vpp2u%b
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpp2u_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vps & vss0
        alp1 = vde_params%vps%alp
        b1 = vde_params%vps%b
        alp2 = vde_params%vss0%alp
        b2 = vde_params%vss0%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vps_vss0)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vps & vss2b
        alp1 = vde_params%vps%alp
        b1 = vde_params%vps%b
        alp2 = vde_params%vss2b%alp
        b2 = vde_params%vss2b%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vps_vss2b)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vps & vss2u
        alp1 = vde_params%vps%alp
        b1 = vde_params%vps%b
        alp2 = vde_params%vss2u%alp
        b2 = vde_params%vss2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vps_vss2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! wps & vss0
        alp1 = vde_params%wps%alp
        b1 = vde_params%wps%b
        alp2 = vde_params%vss0%alp
        b2 = vde_params%vss0%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wps_vss0)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! wps & vss2b
        alp1 = vde_params%wps%alp
        b1 = vde_params%wps%b
        alp2 = vde_params%vss2b%alp
        b2 = vde_params%vss2b%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wps_vss2b)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! wps & vss2u
        alp1 = vde_params%wps%alp
        b1 = vde_params%wps%b
        alp2 = vde_params%vss2u%alp
        b2 = vde_params%vss2u%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wps_vss2u)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vps & vps
        alp1 = vde_params%vps%alp
        b1 = vde_params%vps%b
        alp2 = alp1
        b2 = b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vps_vps)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vps & wps
        alp1 = vde_params%vps%alp
        b1 = vde_params%vps%b
        alp2 = vde_params%wps%alp
        b2 = vde_params%wps%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vps_wps)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! wps & wps
        alp1 = vde_params%wps%alp
        b1 = vde_params%wps%b
        alp2 = vde_params%wps%alp
        b2 = vde_params%wps%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_wps_wps)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpz & vsz
        alp1 = vde_params%vpz%alp
        b1 = vde_params%vpz%b
        alp2 = vde_params%vsz%alp
        b2 = vde_params%vsz%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpz_vsz)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vpz & vpz
        alp1 = vde_params%vpz%alp
        b1 = vde_params%vpz%b
        alp2 = vde_params%vpz%alp
        b2 = vde_params%vpz%b
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vpz_vpz)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vsp & wpp1
        alp1 = vde_params%vsp%alp
        b1 = vde_params%vsp%b
        alp2 = vde_params%wpp%alp1
        b2 = vde_params%wpp%b1
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vsp_wpp1)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! vsp & wpp2
        alp1 = vde_params%vsp%alp
        b1 = vde_params%vsp%b
        alp2 = vde_params%wpp%alp2
        b2 = vde_params%wpp%b2
        call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        g = abs(sum(psi))
        call f_energy_op(psi_in, psi, f_e_vsp_wpp2)
        f = abs(sum(psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
     end subroutine test_f_energy_op


    subroutine test_f_column1_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, g, f, time
        !integer :: i, is, it, ib, lb, j
        !real(rp) :: hlp, diff, error, error_sum

        tol = 1e-14_rp
        tot_energy = 0.087_rp

        call init_vde_vde_params(vde_params)
        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)

        ! F++|psi_in>
        time = tick()
        call f_pp_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        time = tick()
        call f_column1_op(psi_in, psi1, psi2, psi3, vde_params)
        print *, 'time new = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi1))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! FS+|psi_in>
        time = tick()
        call f_sp_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi2))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! F-+|psi_in>
        time = tick()
        call f_mp_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi3))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        !error_sum= 0.0_rp
        !do ib = 0, nb_size - 1
        !    j = lval(ib)
        !    do lb = -j, j, 2
        !        do it = 0, nt_size - 1
        !            do is = 0, ns_size - 1

        !                hlp = abs(psi(is,it,ib,lb))
        !                diff = abs(psi(is,it,ib,lb) &
        !                    & - psi1(is,it,ib,lb))

        !                if (hlp == 0.0_rp) then
        !                    error = diff
        !                else
        !                    error = diff / hlp
        !                end if
        !                !print *, error
        !                if (error > 1e-12_rp) print *, error
        !                error_sum = error_sum + error
        !            end do
        !        end do
        !    end do
        !end do
        !print *, 'error sum = ', error_sum

                
    end subroutine test_f_column1_op


    subroutine test_f_column2_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, g, f, time
       ! integer :: i, is, it, ib, lb, j
       ! real(rp) :: hlp, diff, error, error_sum

        tol = 1e-14_rp
        tot_energy = 0.162_rp

        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)

        ! F+S|psi_in>
        time = tick()
        call f_ps_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        time = tick()
        call f_column2_op(psi_in, psi1, psi2, psi3, vde_params)
        print *, 'time new = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi1))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
 
        ! FSS|psi_in>
        time = tick()
        call f_ss_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi2))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! F-S|psi_in>
        time = tick()
        call f_ms_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi3))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
              
      !  error_sum= 0.0_rp
      !  do ib = 0, nb_size - 1
      !      j = lval(ib)
      !      do lb = -j, j, 2
      !          do it = 0, nt_size - 1
      !              do is = 0, ns_size - 1

      !                  hlp = abs(psi(is,it,ib,lb))
      !                  diff = abs(psi(is,it,ib,lb) &
      !                      & - psi2(is,it,ib,lb))

      !                  if (hlp == 0.0_rp) then
      !                      error = diff
      !                  else
      !                      error = diff / hlp
      !                  end if
      !                  print *, error
      !                  !if (error > 1e-12_rp) print *, error
      !                  error_sum = error_sum + error
      !              end do
      !          end do
      !      end do
      !  end do
      !  print *, 'error sum = ', error_sum


    end subroutine test_f_column2_op


    subroutine test_f_column3_op(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, g, f, time

        tol = 1e-14_rp
        tot_energy = 0.203_rp

        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)

        ! F+-|psi_in>
        time = tick()
        call f_pm_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        time = tick()
        call f_column3_op(psi_in, psi1, psi2, psi3, vde_params)
        print *, 'time new = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi1))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
 
        ! FS-|psi_in>
        time = tick()
        call f_sm_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi2))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

        ! F--|psi_in>
        time = tick()
        call f_mm_element_op(psi_in, psi, tot_energy, vde_params)
        print *, 'time old = ', tock(time)

        g = abs(sum(psi))
        f = abs(sum(psi3))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)
              
    end subroutine test_f_column3_op

    
    subroutine test_full_f_op_opt(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol, g, f, time
        complex(rp) :: gg, ff

        tol = 1e-14_rp
        tot_energy = 0.203_rp

        time = tick()
        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)
        print *, 'energy time = ', tock(time)

        time = tick()
        call full_f_op(full_psi_in, full_psi, tot_energy, vde_params)
        print *, 'old time = ', tock(time)

        g = abs(sum(full_psi))

        time = tick()
        call full_f_op_opt(full_psi_in, full_psi, vde_params)
        print *, 'new time = ', tock(time)

        f = abs(sum(full_psi))

        print *, g
        print *, f

        call test%assert(g, f, tol=tol)

       
        ! test hermitian conjugate
        call full_f_op_opt(full_psi_in2, full_psi, vde_params, herm_conjg=.true.)
        gg = sum(full_psi)

        call full_f_op_opt(full_psi_in2, full_psi, vde_params)
        ff = conjg(sum(full_psi))

        print *, gg
        print *, ff

        call test%assert(real(gg), real(ff), tol=tol)
        call test%assert(aimag(gg), aimag(ff), tol=tol)

    end subroutine test_full_f_op_opt


    subroutine test_f_energy_op2(test)
        class(unit_test_type), intent(inout) :: test
        real(rp) :: tot_energy, tol
        complex(rp) :: g, f

        tol = 1e-14_rp
        tot_energy = 0.087_rp

        call precalc_all_f_energy_terms(tot_energy, ns, nt, nb, vde_params)

        psi_in = 0.0_rp
        call f_energy_op(psi_in2, psi, f_e_vpp0_vpp0, herm_conjg=.false.)
        g = sum(psi)

        call f_energy_op(psi_in2, psi, f_e_vpp0_vpp0, herm_conjg=.true.)
        f = conjg(sum(psi))

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

    end subroutine test_f_energy_op2

 
end module test_fpotential_opt

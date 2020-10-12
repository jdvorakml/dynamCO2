module test_fpotential_opt

    use envir
    use general
    use basis
    use model
    use fpotential
    use fpotential_opt
    use zofu
    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:), psi_in(:,:,:,:)

    contains

    subroutine setup()
        integer :: ns, nt, nb, is, it, ib, lb, j, pp

        ns = 30
        nt = 20
        nb = 60
        call init_basis_size(ns,nt,nb)

        allocate(psi(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        allocate(psi_in(0:ns_size-1,0:nt_size-1,0:nb_size-1,-lb_max:lb_max))
        psi = (0.0_rp, 0.0_rp)
        psi_in = (0.0_rp, 0.0_rp)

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


    subroutine test_f_energy_op(test)
        class(unit_test_type), intent(inout) :: test
        character(:), allocatable :: term
        real(rp) :: tot_energy, tol, alp1, alp2, b1, b2, g, f
        type(TVdeParams) :: params

        allocate(character(1) :: term)

        tol = 1e-10_rp
        tot_energy = 0.087_rp

        call init_vde_params(params)
        call precalc_all_f_energy_terms(tot_energy, params)

  !      ! vpp0 & vsp 
  !      alp1 = params%vpp0%alp
  !      b1 = params%vpp0%b
  !      alp2 = params%vsp%alp
  !      b2 = params%vsp%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp0_vsp'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b1 & vsp 
  !      alp1 = params%vpp2b%alp1
  !      b1 = params%vpp2b%b1
  !      alp2 = params%vsp%alp
  !      b2 = params%vsp%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b1_vsp'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b2 & vsp 
  !      alp1 = params%vpp2b%alp2
  !      b1 = params%vpp2b%b2
  !      alp2 = params%vsp%alp
  !      b2 = params%vsp%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b2_vsp'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2u & vsp 
  !      alp1 = params%vpp2u%alp
  !      b1 = params%vpp2u%b
  !      alp2 = params%vsp%alp
  !      b2 = params%vsp%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2u_vsp'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp0 & wpp1
  !      alp1 = params%vpp0%alp
  !      b1 = params%vpp0%b
  !      alp2 = params%wpp%alp1
  !      b2 = params%wpp%b1
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp0_wpp1'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b1 & wpp1
  !      alp1 = params%vpp2b%alp1
  !      b1 = params%vpp2b%b1
  !      alp2 = params%wpp%alp1
  !      b2 = params%wpp%b1
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b1_wpp1'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b2 & wpp1
  !      alp1 = params%vpp2b%alp2
  !      b1 = params%vpp2b%b2
  !      alp2 = params%wpp%alp1
  !      b2 = params%wpp%b1
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b2_wpp1'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2u & wpp1
  !      alp1 = params%vpp2u%alp
  !      b1 = params%vpp2u%b
  !      alp2 = params%wpp%alp1
  !      b2 = params%wpp%b1
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2u_wpp1'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp0 & wpp2
  !      alp1 = params%vpp0%alp
  !      b1 = params%vpp0%b
  !      alp2 = params%wpp%alp2
  !      b2 = params%wpp%b2
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp0_wpp2'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b1 & wpp2
  !      alp1 = params%vpp2b%alp1
  !      b1 = params%vpp2b%b1
  !      alp2 = params%wpp%alp2
  !      b2 = params%wpp%b2
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b1_wpp2'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2b2 & wpp2
  !      alp1 = params%vpp2b%alp2
  !      b1 = params%vpp2b%b2
  !      alp2 = params%wpp%alp2
  !      b2 = params%wpp%b2
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2b2_wpp2'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpp2u & wpp2
  !      alp1 = params%vpp2u%alp
  !      b1 = params%vpp2u%b
  !      alp2 = params%wpp%alp2
  !      b2 = params%wpp%b2
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpp2u_wpp2'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vps & vss0
  !      alp1 = params%vps%alp
  !      b1 = params%vps%b
  !      alp2 = params%vss0%alp
  !      b2 = params%vss0%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vps_vss0'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vps & vss2b
  !      alp1 = params%vps%alp
  !      b1 = params%vps%b
  !      alp2 = params%vss2b%alp
  !      b2 = params%vss2b%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vps_vss2b'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vps & vss2u
  !      alp1 = params%vps%alp
  !      b1 = params%vps%b
  !      alp2 = params%vss2u%alp
  !      b2 = params%vss2u%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vps_vss2u'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! wps & vss0
  !      alp1 = params%wps%alp
  !      b1 = params%wps%b
  !      alp2 = params%vss0%alp
  !      b2 = params%vss0%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'wps_vss0'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! wps & vss2b
  !      alp1 = params%wps%alp
  !      b1 = params%wps%b
  !      alp2 = params%vss2b%alp
  !      b2 = params%vss2b%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'wps_vss2b'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! wps & vss2u
  !      alp1 = params%wps%alp
  !      b1 = params%wps%b
  !      alp2 = params%vss2u%alp
  !      b2 = params%vss2u%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'wps_vss2u'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vps & vps
  !      alp1 = params%vps%alp
  !      b1 = params%vps%b
  !      alp2 = alp1
  !      b2 = b1
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vps_vps'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vps & wps
  !      alp1 = params%vps%alp
  !      b1 = params%vps%b
  !      alp2 = params%wps%alp
  !      b2 = params%wps%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vps_wps'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! wps & wps
  !      alp1 = params%wps%alp
  !      b1 = params%wps%b
  !      alp2 = params%wps%alp
  !      b2 = params%wps%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'wps_wps'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpz & vsz
  !      alp1 = params%vpz%alp
  !      b1 = params%vpz%b
  !      alp2 = params%vsz%alp
  !      b2 = params%vsz%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpz_vsz'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

  !      ! vpz & vpz
  !      alp1 = params%vpz%alp
  !      b1 = params%vpz%b
  !      alp2 = params%vpz%alp
  !      b2 = params%vpz%b
  !      call f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
  !      g = abs(sum(psi))
  !      term = 'vpz_vpz'
  !      call f_energy_op(psi_in, psi, term)
  !      f = abs(sum(psi))

  !      !print *, g
  !      !print *, f

  !      call test%assert(g, f, tol=tol)

        deallocate(term)

    end subroutine test_f_energy_op

end module test_fpotential_opt

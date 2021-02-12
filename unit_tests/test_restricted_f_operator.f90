module test_restricted_f_operator
    use envir
    use basis
    use lho_operators
    use model_params
    use f_operator
    use restricted_f_operator
    use zofu

    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi2(:,:,:,:,:)
    integer, parameter, private :: ns = 30, nt = 20, nb = 60

    contains

    subroutine setup()

        call precalc_sqrt_for_lho_ops(max(ns,nt,nb)+10)

        allocate(psi(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        allocate(psi2(0:ns-1,0:nt-1,0:nb-1,-2:2,3))
        psi = (0.0_rp, 0.0_rp)
        psi2 = (0.0_rp, 0.0_rp)

    end subroutine setup


    subroutine teardown()

        deallocate(psi, psi2)

    end subroutine teardown


    subroutine test_TRestrictedOperatorF(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: model
        type(TOperatorF) :: f_op
        type(TRestrictedOperatorF) :: restricted_f_op
        type(TVdeParams) :: vde_params
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f
        real(rp) :: omg_sym, omg_bend, omg_asym, tol, energy
        integer :: d, nsmin, nsmax, ntmin, ntmax, dns, dnt, is, it, &
            & nbmin, nbmax, dnb, ib, lb

        tol = 1.0e-14
        energy = 0.134_rp

        call get_model_parameters('model1', 'full', model)
        omg_sym = model%omg_sym
        omg_bend = model%omg_bend
        omg_asym = model%omg_asym
        vde_params = model%vde_params

        is = 20
        dns = 7
        nsmin = is - dns
        nsmax = is + dns 
        it = 7
        dnt = 4
        ntmin = it - dnt
        ntmax = it + dnt
        d = 1

        ib = 51
        lb = 1
        dnb = 7
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        rpsi = (0.0_rp, 0.0_rp)
        rpsi2 = (0.0_rp, 0.0_rp)
    
        psi = (0.0_rp, 0.0_rp)
        psi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
        rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

        call f_op%init(ns, nt, nb, [omg_sym, omg_bend, omg_asym], vde_params)
        call f_op%precalc_energy_terms(energy)
        call f_op%apply_op(psi, psi2)
        g = sum(psi2)

        call restricted_f_op%init(nsmin, ntmin, nbmin, size(rpsi,1), size(rpsi,2), &
            & size(rpsi,3), [omg_sym, omg_bend, omg_asym], vde_params)
        call restricted_f_op%precalc_energy_terms(energy)
        call restricted_f_op%apply_op(rpsi, rpsi2)
         f= sum(rpsi2)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

     !   do is = nsmin, nsmax
     !       print *, real(psi2(is,it,0,0,d)), real(rpsi2(is,it,0,0,d))
     !   end do

     !   print *
     !   do is = nsmin, nsmax
     !       print *, aimag(psi2(is,it,0,0,d)), aimag(rpsi2(is,it,0,0,d))
     !   end do
              
    end subroutine test_TRestrictedOperatorF

end module test_restricted_f_operator

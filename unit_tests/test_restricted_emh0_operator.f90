module test_restricted_emh0_operator
    use envir
    use basis
    use lho_operators
    use model_params
    use emh0_operator
    use restricted_emh0_operator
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


    subroutine test_TRestrictedOperatorEmH0(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: model
        type(TOperatorEmH0) :: emh0
        type(TRestrictedOperatorEmH0) :: restricted_emh0
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f
        real(rp) :: omg_sym, omg_bend, omg_asym, tol, energy
        integer :: d, nsmin, nsmax, ntmin, ntmax, dns, dnt, is, it, &
            & ib, lb, nbmin, nbmax, dnb

        tol = 1.0e-14
        energy = 0.134_rp

        call get_model_parameters('model1', 'full', model)
        omg_sym = model%omg_sym
        omg_bend = model%omg_bend
        omg_asym = model%omg_asym

        is = 20
        dns = 0
        nsmin = is - dns
        nsmax = is + dns 
        it = 7
        dnt = 0
        ntmin = it - dnt
        ntmax = it + dnt
        d = 1

        ib = 53
        lb = 1
        dnb = 6
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        rpsi = (0.0_rp, 0.0_rp)
        rpsi2 = (0.0_rp, 0.0_rp)
    
        psi = (0.0_rp, 0.0_rp)
        psi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
        rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

        call emh0%init(ns, nt, nb, [omg_sym, omg_bend, omg_asym])
        call emh0%precalc_energies(energy)
        call emh0%apply_op(psi, psi2)
        g = sum(psi2)

        call restricted_emh0%init(nsmin, ntmin, nbmin, size(rpsi,1), size(rpsi,2), &
            & size(rpsi,3), [omg_sym, omg_bend, omg_asym])
        call restricted_emh0%precalc_energies(energy)
        call restricted_emh0%apply_op(rpsi, rpsi2)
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
              
    end subroutine test_TRestrictedOperatorEmH0

end module test_restricted_emh0_operator

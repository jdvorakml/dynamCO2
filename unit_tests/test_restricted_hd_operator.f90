module test_restricted_hd_operator
    use envir
    use basis
    use model_params
    use hd_operator
    use restricted_hd_operator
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


    subroutine test_restricted_hd_op(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: model
        type(THdParams) :: params
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f
        real(rp) :: tol
        integer :: d, nsmin, nsmax, ntmin, ntmax, dns, dnt, is, it, nbmin, &
            & nbmax, dnb, ib, lb

        tol = 1.0e-14

        call get_model_parameters('model1', 'full', model)
        params = model%hd_params
        is = 20
        dns = 4
        nsmin = 0!is - dns
        nsmax = ns-1!is + dns 
        it = 7
        dnt = 4
        ntmin = 0!it - dnt
        ntmax = nt-1!it + dnt
        d = 1

        ib = 21
        lb = 1
        dnb = 5
        nbmin = ib - dnb
        nbmax = ib + dnb

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        rpsi = (0.0_rp, 0.0_rp)
        rpsi2 = (0.0_rp, 0.0_rp)
    
        psi = (0.0_rp, 0.0_rp)
        psi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)
        rpsi(is,it,ib,lb,d) = (0.347_rp, -8.24_rp)

        call hd_op(psi, psi2, params)
        g = sum(psi2)

        call restricted_hd_op(nsmin, ntmin, nbmin, rpsi, rpsi2, params)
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
              
    end subroutine test_restricted_hd_op

end module test_restricted_hd_operator

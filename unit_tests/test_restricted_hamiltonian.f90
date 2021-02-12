module test_restricted_hamiltonian
    use envir
    use basis
    use lho_operators
    use model_params
    use hamiltonian
    use restricted_hamiltonian
    use zofu

    implicit none

    complex(rp), allocatable, private :: psi(:,:,:,:,:), psi2(:,:,:,:,:)
    integer, parameter, private :: ns = 10, nt = 10, nb = 30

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


    subroutine test_TRestrictedHamiltonian(test)
        class(unit_test_type), intent(inout) :: test
        type(TModel) :: model
        type(THamiltonian) :: ham
        type(TRestrictedHamiltonian) :: restricted_ham
        complex(rp), allocatable :: rpsi(:,:,:,:,:), rpsi2(:,:,:,:,:)
        complex(rp) :: g, f
        real(rp) :: tol, energy, time
        integer :: d, nsmin, nsmax, ntmin, ntmax, dns, dnt, is, it, &
            & nbmin, nbmax, ib, lb, dnb

        tol = 1.0e-14
        energy = 5.0_rp / phys_h0

        call get_model_parameters('model1', 'full', model)

        is = 5
        dns = 7
        nsmin = 0!is - dns
        nsmax = ns-1!is + dns 
        it = 6
        dnt = 4
        ntmin = 0!it - dnt
        ntmax = nt-1!it + dnt
        d = 1

        ib = 13
        lb = 1
        dnb = 6
        nbmin = ib - dnb
        nbmax = nb - 1!ib + dnb

        allocate(rpsi(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        allocate(rpsi2(nsmin:nsmax, ntmin:ntmax,nbmin:nbmax,-2:2,3))
        rpsi = (0.0_rp, 0.0_rp)
        rpsi2 = (0.0_rp, 0.0_rp)
    
        psi = (0.0_rp, 0.0_rp)
        psi(is,it,ib,lb,d) = 1.0_rp
        rpsi(is,it,ib,lb,d) = 1.0_rp

        call ham%init(ns, nt, nb, model)
        call ham%apply_op(psi, psi2, energy)
        time = tick()
        call ham%apply_op(psi, psi2, energy)
        print *, 'time full = ', tock(time)
        g = sum(psi2)

        time = tick()
        call restricted_ham%init(nsmin, ntmin, nbmin, size(rpsi,1), size(rpsi,2), &
            & size(rpsi,3), model)
        call restricted_ham%apply_op(rpsi, rpsi2, energy)
        time = tick()
        call restricted_ham%apply_op(rpsi, rpsi2, energy)
        print *, 'time restricted = ', tock(time)
        f= sum(rpsi2)

        print *, g
        print *, f

        call test%assert(real(g), real(f), tol=tol)
        call test%assert(aimag(g), aimag(f), tol=tol)

        deallocate(rpsi, rpsi2)

     !   do is = nsmin, nsmax
     !       print *, real(psi2(is,it,0,0,d)), real(rpsi2(is,it,0,0,d))
     !   end do

     !   print *
     !   do is = nsmin, nsmax
     !       print *, aimag(psi2(is,it,0,0,d)), aimag(rpsi2(is,it,0,0,d))
     !   end do
              
    end subroutine test_TRestrictedHamiltonian

end module test_restricted_hamiltonian

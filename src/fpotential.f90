module fpotential

    use envir
    use basis
    use psi_operators
    use h0_and_hd

    contains

    
    ! return energy part of F
    !  f(e) = delta(e) - i/2 * gamma(e)
    !  Vde1_epart = (b1*e)^alp1 * exp(-b1*e)
    !  Vde2_epart = (b1*e)^alp1 * exp(-b1*e)
    !  delta(x) = v.p.\int dx vdx1 * vdx2 / (e - x) = 
    !           = b1^alp1 * b2^alp2 * delta_int(e, alp1+alp2, b1+b2)
    !  gamma(e) = 2 * pi * vde1 * vde2 
    !           = 2 * pi * b1^alp1 * b2^alp2 * e^(alp1+alp2) * exp(-(b1+b2)*e)
    complex(rp) function f_epart(energy, alp1, alp2, b1, b2)
        real(rp), intent(in) :: energy, alp1, alp2, b1, b2
        real(rp) :: alpha, beta, a, del, gm

        alpha = alp1 + alp2
        beta = b1 + b2
        a = b1**alp1 * b2**alp2

        del = a * delta_int(energy, alpha, beta)
        if (energy < 0.0_rp) then
            gm = 0.0_rp
        else
            gm = pi * a * energy**alpha * exp(-beta * energy)
        end if
        
        f_epart = del - imag_i * gm

    end function f_epart


    subroutine f_e_operator(psi_in, psi, tot_energy, alp1, alp2, b1, b2)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy, alp1, alp2, b1, b2
        complex(rp) :: f
        real(rp) :: ele
        integer :: is, it, ib, lb, j

        psi = (0.0_rp, 0.0_rp)
        do ib = 0, nb_size - 1
            j = lval(ib)
            do lb = -j, j, 2
                do it = 0, nt_size - 1
                    do is = 0, ns_size - 1
                        ele = tot_energy - neutral_energy(is, it, ib)
                        f = f_epart(ele, alp1, alp2, b1, b2)
                        psi(is,it,ib,lb) = f * psi_in(is,it,ib,lb)
                    end do
                end do
            end do
        end do

    end subroutine f_e_operator



    ! calculate an integral vp\int_0^\infty x^\alpha e^{-\beta x}/(E-x) dx
    real(rp) function delta_int(e, al, be)
        real(rp), intent(in) :: e, al, be
        real(rp) :: gal, pp, hlp, pp2, z, piOsin, eps
        integer :: i

        eps = 1.0e-10_rp
        gal = gamma(al)
        piOsin = pi / sin(al * pi)
        z = e * be
        if (z > -5.0_rp) then  ! series for the confluent hyp. geom. fc.
            pp = -al
            hlp = 1.0_rp
            do i = 1, 200
                pp = pp * z / i
                pp2 = pp / (i - al)
                hlp = hlp + pp2
                if (abs(pp2 / hlp) < eps) exit
            end do
            hlp = hlp * gal / be**al      ! adding other terms
            if (z > 0.0_rp) then
                hlp = e**al * piOsin * cos(al * pi) - hlp
            else
                hlp = (-e)**al * piOsin - hlp
            end if
            delta_int = exp(-z) * hlp
        else                              ! continues fraction for del
            hlp = 0.0_rp
            do i = 6, 1, -1
                hlp = (i + al) / (1.0_rp + i / (hlp - z))
            end do
            hlp = 1.0_rp / (hlp - z)
            delta_int = -hlp * al * gal / be**al
        end if

    end function delta_int


    subroutine f_pp_0(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp1, alp2, b1, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_Pi+Pi+_0 = vpp0_a * f_Pi+Pi+_0(E-H0) * vpp0_a
        call spoly_on_psi(psi_in, pp, params%vpp0%a%coefs)

        alp1 = params%vpp0%alp
        alp2 = alp1
        b1 = params%vpp0%b
        b2 = b1
        call f_e_operator(pp, pp2, tot_energy, alp1, alp2, b1, b2)
        
        call spoly_on_psi(pp2, pp, params%vpp0%a%coefs)
        psi = pp

    end subroutine f_pp_0


    ! F_Pi+Pi+_z = vpz_a*t*Q- * f_Pi+Pi+_z(E-H0) * vpz_a*t*Q+ 
    subroutine f_pp_z(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp1, alp2, b1, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qp_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)

        alp1 = params%vpz%alp
        alp2 = alp1
        b1 = params%vpz%b
        b2 = b1
        call f_e_operator(pp, pp2, tot_energy, alp1, alp2, b1, b2)
       
        call Qm_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = pp

    end subroutine f_pp_z


    ! F_Pi-Pi-_z = vpz_a*t*Q+ * f_Pi-Pi-_z(E-H0) * vpz_a*t*Q- 
    subroutine f_mm_z(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp1, alp2, b1, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        call Qm_on_psi(psi_in, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)

        alp1 = params%vpz%alp
        alp2 = alp1
        b1 = params%vpz%b
        b2 = b1
        call f_e_operator(pp, pp2, tot_energy, alp1, alp2, b1, b2)
       
        call Qp_on_psi(pp2, pp)
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vpz%a%coefs)
        psi = pp

    end subroutine f_mm_z


    subroutine f_ss_z(psi_in, psi, tot_energy, params)
        complex(rp), intent(in) :: psi_in(0:,0:,0:,-lb_max:)
        complex(rp), intent(out) :: psi(0:,0:,0:,-lb_max:)
        real(rp), intent(in) :: tot_energy
        type(TVdeParams), intent(in) :: params
        complex(rp), allocatable :: pp(:,:,:,:), pp2(:,:,:,:)
        real(rp) :: alp1, alp2, b1, b2

        psi = (0.0_rp, 0.0_rp)
        allocate(pp, mold=psi)
        allocate(pp2, mold=psi)

        ! F_SigmaSigma_z = vsz_a*t * f_SigmaSigma_z(E-H0) * vsz_a*t
        call t_on_psi(psi_in, pp)
        call spoly_on_psi(pp, pp2, params%vsz%a%coefs)

        alp1 = params%vsz%alp
        alp2 = alp1
        b1 = params%vsz%b
        b2 = b1
        call f_e_operator(pp2, pp, tot_energy, alp1, alp2, b1, b2)
        
        call t_on_psi(pp, pp2)
        call spoly_on_psi(pp2, pp, params%vsz%a%coefs)
        psi = pp

    end subroutine f_ss_z


end module fpotential

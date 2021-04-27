module eigenphase

    ! =========================================================================
    ! Eigenphase sums
    ! =========================================================================

    use envir
    use model_params
    use fpotential

    implicit none


    contains

    real(rp) function v0(s, rho, t, omg_sym, omg_bend, omg_asym)
        real(rp), intent(in) :: s, rho, t, omg_sym, omg_bend, omg_asym

        v0 = 0.5_rp * omg_sym * s**2
        v0 = v0 + 0.5_rp * omg_bend * rho**2
        v0 = v0 + 0.5_rp * omg_asym * t**2

    end function v0

    ! local aproximation to optical potential Vd + F -> Vloc
    complex(rp) function vloc_B(s, rho, t, params, emin, emax)
        real(rp), intent(in) :: s, rho, t
        type(TAllParams), intent(in) :: params
        real(rp), optional, intent(in) :: emin, emax
        real(rp), parameter :: eps = 1e-10_rp
        real(rp) :: e_res, gm, vv, vv0, e1, e2, e0, f1, f2, f0, &
            & omg_sym, omg_bend, omg_asym
        !integer :: i


        if (present(emin)) then
            e1 = emin
        else
            e1 = -10.0_rp
        end if

        if (present(emax)) then
            e2 = emax
        else
            e2 = 10.0_rp
        end if

        omg_sym = params%omg_sym
        omg_bend = params%omg_bend
        omg_asym = params%omg_asym

        vv0 = v0(s, rho, t, omg_sym, omg_bend, omg_asym)
        vv = res_energy_B(s, rho, t, params%hd_params)

        ! find e_res with bisection
        f1 = vv - e1 + real(fpot_B(e1, s, rho, t, params%vde_params))

        !open(12, file='tt.dt')
        !print *, rho * params%x0_bend
        !do i = 0, 10000
        !    e0 = e1 + i * (e2 - e1) / 10000
        !    !f2 = vv - e0 + real(fpot_B(e0, s, rho, t, params%vde_params))
        !    f2 = vv + real(fpot_B(e0, s, rho, t, params%vde_params))
        !    write(12, *) e0, f2, f2 - e0
        !end do
        !close(12)
        !stop


        f2 = vv - e2 + real(fpot_B(e2, s, rho, t, params%vde_params))
        if (f1*f2 > 0.0_rp) then
            print *, 'vloc_B: Error in bisection for s, rho, t = ', s, rho, t
        end if
        do while ((e2-e1) > eps)
            e0 = (e1+e2) * 0.5_rp
            f0 =vv - e0 + real(fpot_B(e0, s, rho, t, params%vde_params))
            if (f1*f0 < 0.0_rp) then
                f2 = f0
                e2 = e0
            else
                f1 = f0
                e1 = e0
            end if
        end do

        e_res = e0
        gm = aimag(fpot_B(e_res, s, rho, t, params%vde_params))
        vloc_B = cmplx(vv0 + e_res, gm, kind=rp)
  
    end function vloc_B


    complex(rp) function v_adiab_A(sgn, e, s, rho, t, params)
        real(rp), intent(in) :: sgn, e, s, rho, t
        type(TAllParams), intent(in) :: params
        real(rp) :: hd(2,2)
        complex(rp) :: f(2,2), a(2,2), hlp, hlp2

        hd = res_energy_A(s, rho, t, params%hd_params)
        f = fpot_A(e, s, rho, t, params%vde_params)
        a = hd + f

        hlp = 0.5_rp * (a(1,1) + a(2,2))
        hlp2 = 0.5_rp * sqrt((a(1,1) - a(2,2))**2 + 4.0_rp * a(1,2)**2)

        v_adiab_A = hlp + sgn * hlp2

    end function v_adiab_A


    complex(rp) function vloc_A(sgn, s, rho, t, params, emin, emax)
        real(rp), intent(in) :: sgn, s, rho, t
        type(TAllParams), intent(in) :: params
        real(rp), optional, intent(in) :: emin, emax
        real(rp), parameter :: eps = 1e-10_rp
        real(rp) :: e_res, gm, vv0, e1, e2, e0, f1, f2, f0, &
            & omg_sym, omg_bend, omg_asym


        if (present(emin)) then
            e1 = emin
        else
            e1 = -10.0_rp
        end if

        if (present(emax)) then
            e2 = emax
        else
            e2 = 0.0_rp
        end if

        omg_sym = params%omg_sym
        omg_bend = params%omg_bend
        omg_asym = params%omg_asym

        vv0 = v0(s, rho, t, omg_sym, omg_bend, omg_asym)

        ! find e_res with bisection
        f1 = real(v_adiab_A(sgn, e1, s, rho, t, params)) - e1
        f2 = real(v_adiab_A(sgn, e2, s, rho, t, params)) - e2
        if (f1*f2 > 0.0_rp) then
            !print *, 'vloc_B: Error in bisection for s, rho, t = ', s, rho, t
            vloc_A = (0.0_rp, 0.0_rp)
            return 
        end if
        do while ((e2-e1) > eps)
            e0 = (e1+e2) * 0.5_rp
            f0 = real(v_adiab_A(sgn, e0, s, rho, t, params)) - e0
            if (f1*f0 < 0.0_rp) then
                f2 = f0
                e2 = e0
            else
                f1 = f0
                e1 = e0
            end if
        end do

        e_res = e0
        gm = aimag(v_adiab_A(sgn, e_res, s, rho, t, params))
        vloc_A = cmplx(vv0 + e_res, gm, kind=rp)
  
    end function vloc_A


    subroutine smooth(phi)
        real(rp), intent(inout) :: phi(:)
        real(rp) :: d, diff, seq(3)
        integer :: n, i

        n = size(phi)
        d = 0.6_rp

        do i = 3, n
            diff = abs(phi(i) - phi(i-1))
            if (diff > d) then
                seq = [phi(i-2), phi(i-1), phi(i)]
                if (seq(3) >= seq(2) .and. seq(2) >= seq(1)) cycle

                if (seq(3) <= seq(2) .and. seq(2) <= seq(1)) then
                    cycle
                else if (seq(3) < seq(2) .and. seq(2) >= seq(1)) then
                    phi(i:) = phi(i:) + pi
                else if (seq(3) > seq(2) .and. seq(2) <= seq(1)) then
                    phi(i:) = phi(i:) - pi
                end if
            end if
        end do

    end subroutine smooth


    ! resonant energy for B symmetry
    real(rp) function res_energy_B(s, rho, t, params)
        real(rp), intent(in) :: s, rho, t
        type(THdParams), intent(in) :: params
        real(rp) :: rho2, rho4, t2, hlp

        rho2 = rho * rho
        rho4 = rho2 * rho2
        t2 = t * t

        ! Ep0 + (Ep2b - g)*rho^2 + Ep2u*t^2 + (Ep4b - kappa)*rho^4
        hlp = params%Ep0%eval(s)
        hlp = hlp + (params%Ep2b%eval(s) - params%g%eval(s)) * rho2
        hlp = hlp + params%Ep2u%eval(s) * t2
        hlp = hlp + (params%Ep4b%eval(s) - params%kappa%eval(s)) * rho4

        res_energy_B = hlp

    end function res_energy_B

    ! resonant energy for A symmetry
    function res_energy_A(s, rho, t, params) result(hd)
        real(rp) :: hd(2,2)
        real(rp), intent(in) :: s, rho, t
        type(THdParams), intent(in) :: params
        real(rp) :: rho2, t2, rho4, t4, hlp

        rho2 = rho * rho
        rho4 = rho2 * rho2
        t2 = t * t
        t4 = t2 * t2

        ! Hd(1,1) = Es0 + Es2b*rho^2 + Es2u*t^2 + Es4b*rho^4 + Es4u*t^4 +
        !           + Es4bu*rho^2*t^2
        hlp = params%Es0%eval(s)
        hlp = hlp + params%Es2b%eval(s) * rho2
        hlp = hlp + params%Es2u%eval(s) * t2
        hlp = hlp + params%Es4b%eval(s) * rho4
        hlp = hlp + params%Es4u%eval(s) * t4
        hlp = hlp + params%Es4bu%eval(s) * rho2 * t2
        hd(1,1) = hlp

        ! Hd(1,2) = Hd(2,1) = sqrt(2) * lbd * rho
        hlp = sqrt2 * params%lbd%eval(s) * rho
        hd(1,2) = hlp
        hd(2,1) = hlp

        ! Hd(2,2) = Ep0 + (Ep2b + g)*rho^2 + Ep2u*t^2 + (Ep4b + kappa)*rho^4
        hlp = params%Ep0%eval(s)
        hlp = hlp + (params%Ep2b%eval(s) + params%g%eval(s)) * rho2 
        hlp = hlp + params%Ep2u%eval(s) * t2
        hlp = hlp + (params%Ep4b%eval(s) + params%kappa%eval(s)) * rho4
        hd(2,2) = hlp

    end function res_energy_A

    ! nonlocal potential function for B symmetry 
    complex(rp) function fpot_B(e, s, rho, t, params)
        real(rp), intent(in) :: e, s, rho, t
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, fe
        real(rp) :: rho2, t2, alp1, alp2, b1, b2

        rho2 = rho * rho
        t2 = t * t

        hlp = (0.0_rp, 0.0_rp)
        fe = (0.0_rp, 0.0_rp)

        ! vpp0 x vpp0
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = alp1
        b2 = b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp0%eval_a(s)
        
        ! vpp0 x vpp2b1*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2b%eval_a1(s) * rho2
 
        ! vpp0 x vpp2b2*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2b%eval_a2(s) * rho2
 
        ! -vpp0 x wpp1*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp0%eval_a(s) * fe * params%wpp%eval_a1(s) * rho2
 
        ! -vpp0 x wpp2*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp0%eval_a(s) * fe * params%wpp%eval_a2(s) * rho2
 
        ! vpp0 x vpp2u*t^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2u%eval_a(s) * t2



        ! vpp2b1*rho2 x vpp0
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2b1*rho2 x vpp2b1*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2b1*rho2 x vpp2b2*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! -vpp2b1*rho2 x wpp1*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! -vpp2b1*rho2 x wpp2*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2b1*rho2 x vpp2u*t^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2


        
        ! vpp2b2*rho2 x vpp0
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2b2*rho2 x vpp2b1*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2b2*rho2 x vpp2b2*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! -vpp2b2*rho2 x wpp1*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! -vpp2b2*rho2 x wpp2*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2b2*rho2 x vpp2u*t^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2


        ! -wpp1*rho^2 x vpp0
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! -wpp1*rho^2 x vpp2b1*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! -wpp1*rho^2 x vpp2b2*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! wpp1*rho^2 x wpp1*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! wpp1*rho^2 x wpp2*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! -wpp1*rho^2 x vpp2u*t^2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2



        ! -wpp2*rho^2 x vpp0
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! -wpp2*rho^2 x vpp2b1*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! -wpp2*rho^2 x vpp2b2*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! wpp2*rho^2 x wpp1*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! wpp2*rho^2 x wpp2*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! -wpp2*rho^2 x vpp2u*t^2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2



        ! vpp2u*t^2 x vpp0
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2u*t^2 x vpp2b1*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2u*t^2 x vpp2b2*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! -vpp2u*t^2 x wpp1*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2u%eval_a(s) * t2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! -vpp2u*t^2 x wpp2*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp - params%vpp2u%eval_a(s) * t2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2u*t^2 x vpp2u*t^2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2u%eval_a(s) * t2

        fpot_B = hlp

    end function fpot_B

    ! nonlocal potential matrix for A symmetry 
    function fpot_A(e, s, rho, t, params) result(fmat)
        complex(rp) :: fmat(2,2)
        real(rp), intent(in) :: e, s, rho, t
        type(TVdeParams), intent(in) :: params
        complex(rp) :: hlp, fe
        real(rp) :: rho2, t2, alp1, alp2, b1, b2

        rho2 = rho * rho
        t2 = t * t

        hlp = (0.0_rp, 0.0_rp)
        fe = (0.0_rp, 0.0_rp)

        ! Fmat(1,1) = F_SS = Fs + Fpc + Fpz
        ! Fs
        ! vss0 x vss0
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = alp1
        b2 = b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss0%eval_a(s) * fe * params%vss0%eval_a(s)

        ! vss0 x vss2b*rho2
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss0%eval_a(s) * fe * params%vss2b%eval_a(s) * rho2

        ! vss0 x vss2u*t2
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss0%eval_a(s) * fe * params%vss2u%eval_a(s) * t2

        ! vss2b*rho2 x vss0
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2b%eval_a(s)*rho2 * fe * params%vss0%eval_a(s)

        ! vss2b*rho2 x vss2b*rho2
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2b%eval_a(s)*rho2 * fe &
            & * params%vss2b%eval_a(s) * rho2

        ! vss2b*rho2 x vss2u*t2
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2b%eval_a(s)*rho2 * fe &
            & * params%vss2u%eval_a(s) * t2

        ! vss2u*t2 x vss0
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%vss0%alp
        b2 = params%vss0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2u%eval_a(s)*t2 * fe * params%vss0%eval_a(s)

        ! vss2u*t2 x vss2b*rho2
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%vss2b%alp
        b2 = params%vss2b%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2u%eval_a(s)*t2 * fe &
            & * params%vss2b%eval_a(s) * rho2

        ! vss2u*t2 x vss2u*t2
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%vss2u%alp
        b2 = params%vss2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2u%eval_a(s)*t2 * fe &
            & * params%vss2u%eval_a(s) * t2

        ! Fpc
        ! 2 * vsp*rho x vsp*rho
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%vsp%alp
        b2 = params%vsp%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%vsp%eval_a(s)*rho * fe &
            & * params%vsp%eval_a(s) * rho

        ! Fpz
        ! vsz*t x vsz*t
        alp1 = params%vsz%alp
        b1 = params%vsz%b
        alp2 = params%vsz%alp
        b2 = params%vsz%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vsz%eval_a(s)*t * fe &
            & * params%vsz%eval_a(s) * t

        fmat(1,1) = hlp

        hlp = (0.0_rp, 0.0_rp)
        ! Fmat(1,2) = Fmat(2,1)= F_SPic = Fs + Fpc + Fpz
        ! Fs
        ! vss0 x sqrt2*vps*rho
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%vps%alp
        b2 = params%vps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss0%eval_a(s) * fe &
            & * sqrt2 * params%vps%eval_a(s) * rho

        ! vss0 x sqrt2*wps*rho*t^2
        alp1 = params%vss0%alp
        b1 = params%vss0%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss0%eval_a(s) * fe &
            & * sqrt2 * params%wps%eval_a(s) * rho * t2

        ! vss2b*rho^2 x sqrt2*vps*rho
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%vps%alp
        b2 = params%vps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2b%eval_a(s) * rho2 * fe &
            & * sqrt2 * params%vps%eval_a(s) * rho

        ! vss2b*rho^2 x sqrt2*wps*rho*t^2
        alp1 = params%vss2b%alp
        b1 = params%vss2b%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2b%eval_a(s) * rho2 * fe &
            & * sqrt2 * params%wps%eval_a(s) * rho * t2

        ! vss2u*t^2 x sqrt2*vps*rho
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%vps%alp
        b2 = params%vps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2u%eval_a(s) * t2 * fe &
            & * sqrt2 * params%vps%eval_a(s) * rho

        ! vss2u*t^2 x sqrt2*wps*rho*t^2
        alp1 = params%vss2u%alp
        b1 = params%vss2u%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vss2u%eval_a(s) * t2 * fe &
            & * sqrt2 * params%wps%eval_a(s) * rho * t2

        ! Fpc
        ! sqrt2*vsp*rho x vpp0
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%vpp0%eval_a(s)

        ! sqrt2*vsp*rho x vpp2b1*rho^2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! sqrt2*vsp*rho x vpp2b2*rho^2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! sqrt2*vsp*rho x wpp1*rho^2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! sqrt2*vsp*rho x wpp2*rho^2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! sqrt2*vsp*rho x vpp2u*t^2
        alp1 = params%vsp%alp
        b1 = params%vsp%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + sqrt2 * params%vsp%eval_a(s) * rho * fe &
            & * params%vpp2u%eval_a(s) * t2

        ! Fpz
        ! vsz*t x sqrt2*vpz*rho*t
        alp1 = params%vsz%alp
        b1 = params%vsz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vsz%eval_a(s) * t * fe &
            & * sqrt2 * params%vpz%eval_a(s) * rho * t

        fmat(1,2) = hlp
        fmat(2,1) = hlp

        hlp = (0.0_rp, 0.0_rp)
        ! Fmat(2,2) = FPicPic = Fs + Fpc + Fpz
        ! Fs
        ! 2*vps*rho x vps*rho
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%vps%alp
        b2 = params%vps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%vps%eval_a(s) * rho * fe &
            & * params%vps%eval_a(s) * rho

        ! 2*vps*rho x wps*rho*t^2
        alp1 = params%vps%alp
        b1 = params%vps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%vps%eval_a(s) * rho * fe &
            & * params%wps%eval_a(s) * rho * t2

        ! 2*wps*rho*t^2 x vps*rho
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%vps%alp
        b2 = params%vps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%wps%eval_a(s) * rho * t2 * fe &
            & * params%vps%eval_a(s) * rho

        ! 2*wps*rho*t^2 x wps*rho*t^2
        alp1 = params%wps%alp
        b1 = params%wps%b
        alp2 = params%wps%alp
        b2 = params%wps%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%wps%eval_a(s) * rho * t2 * fe &
            & * params%wps%eval_a(s) * rho * t2

        ! Fpc
        ! vpp0 x vpp0
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = alp1
        b2 = b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp0%eval_a(s)
        
        ! vpp0 x vpp2b1*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2b%eval_a1(s) * rho2
 
        ! vpp0 x vpp2b2*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2b%eval_a2(s) * rho2
 
        ! vpp0 x wpp1*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%wpp%eval_a1(s) * rho2
 
        ! vpp0 x wpp2*rho^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%wpp%eval_a2(s) * rho2
 
        ! vpp0 x vpp2u*t^2
        alp1 = params%vpp0%alp
        b1 = params%vpp0%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp0%eval_a(s) * fe * params%vpp2u%eval_a(s) * t2



        ! vpp2b1*rho2 x vpp0
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2b1*rho2 x vpp2b1*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2b1*rho2 x vpp2b2*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! vpp2b1*rho2 x wpp1*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! vpp2b1*rho2 x wpp2*rho^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2b1*rho2 x vpp2u*t^2
        alp1 = params%vpp2b%alp1
        b1 = params%vpp2b%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a1(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2


        
        ! vpp2b2*rho2 x vpp0
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2b2*rho2 x vpp2b1*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2b2*rho2 x vpp2b2*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! vpp2b2*rho2 x wpp1*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! vpp2b2*rho2 x wpp2*rho^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2b2*rho2 x vpp2u*t^2
        alp1 = params%vpp2b%alp2
        b1 = params%vpp2b%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2b%eval_a2(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2


        ! wpp1*rho^2 x vpp0
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! wpp1*rho^2 x vpp2b1*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! wpp1*rho^2 x vpp2b2*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! wpp1*rho^2 x wpp1*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! wpp1*rho^2 x wpp2*rho2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! wpp1*rho^2 x vpp2u*t^2
        alp1 = params%wpp%alp1
        b1 = params%wpp%b1
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a1(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2



        ! wpp2*rho^2 x vpp0
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp0%eval_a(s)

        ! wpp2*rho^2 x vpp2b1*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! wpp2*rho^2 x vpp2b2*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! wpp2*rho^2 x wpp1*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! wpp2*rho^2 x wpp2*rho2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! wpp2*rho^2 x vpp2u*t^2
        alp1 = params%wpp%alp2
        b1 = params%wpp%b2
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%wpp%eval_a2(s) * rho2 * fe &
            & * params%vpp2u%eval_a(s) * t2



        ! vpp2u*t^2 x vpp0
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp0%alp
        b2 = params%vpp0%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp0%eval_a(s)

        ! vpp2u*t^2 x vpp2b1*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2b%alp1
        b2 = params%vpp2b%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2b%eval_a1(s) * rho2

        ! vpp2u*t^2 x vpp2b2*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2b%alp2
        b2 = params%vpp2b%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2b%eval_a2(s) * rho2

        ! vpp2u*t^2 x wpp1*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp1
        b2 = params%wpp%b1
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%wpp%eval_a1(s) * rho2

        ! vpp2u*t^2 x wpp2*rho2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%wpp%alp2
        b2 = params%wpp%b2
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%wpp%eval_a2(s) * rho2

        ! vpp2u*t^2 x vpp2u*t^2
        alp1 = params%vpp2u%alp
        b1 = params%vpp2u%b
        alp2 = params%vpp2u%alp
        b2 = params%vpp2u%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + params%vpp2u%eval_a(s) * t2 * fe &
            & * params%vpp2u%eval_a(s) * t2

        ! Fpz
        ! 2*vpz*rho*t x vpz*rho*t
        alp1 = params%vpz%alp
        b1 = params%vpz%b
        alp2 = params%vpz%alp
        b2 = params%vpz%b
        fe = f_epart(e, alp1, alp2, b1, b2)
        hlp = hlp + 2.0_rp * params%vpz%eval_a(s) * rho * t * fe &
            & * params%vpz%eval_a(s) * rho * t

        fmat(2,2) = hlp 

    end function fpot_A

    ! resonant eigenphase for B symmetry
    real(rp) function res_eigenphase_B(e, s, rho, t, hd_params, vde_params)
        real(rp), intent(in) :: e, s, rho, t
        type(THdParams), intent(in) :: hd_params
        type(TVdeParams), intent(in) :: vde_params
        complex(rp) :: f
        real(rp) :: hd, del, gm, arg, hlp

        hd = res_energy_B(s, rho, t, hd_params)
        f = fpot_B(e, s, rho, t, vde_params)
        del = real(f)
        gm = -2.0_rp * aimag(f)

        arg = 0.5_rp * gm / (e - hd - del)

        hlp = atan(arg)
        if (arg > 0.0_rp) hlp = hlp - pi

        res_eigenphase_B = -hlp

    end function res_eigenphase_B

    ! resonant eigenphase for A symmetry
    real(rp) function res_eigenphase_A(e, s, rho, t, hd_params, vde_params)
        real(rp), intent(in) :: e, s, rho, t
        type(THdParams), intent(in) :: hd_params
        type(TVdeParams), intent(in) :: vde_params
        complex(rp) :: f(2,2), h(2,2), numer, denom, hlp, carg
        real(rp) :: hd(2,2), arg, arctg

        hd = res_energy_A(s, rho, t, hd_params)
        f = fpot_A(e, s, rho, t, vde_params)
        h = hd + f

        numer = (e - conjg(h(1,1))) * (e - conjg(h(2,2))) - conjg(h(1,2))**2
        denom = (e - h(1,1)) * (e - h(2,2)) - h(1,2)**2


        hlp = numer / denom
        carg = imag_i * (1.0_rp - hlp) / (1.0_rp + hlp)
        !print *, 'arg = ', carg
        arg = real(carg)

        arctg = atan(arg)
        if (arg < 0.0_rp) arctg = arctg + pi

        res_eigenphase_A = arctg

    end function res_eigenphase_A

    ! background eigenphase for B symmetry
    real(rp) function bg_eigenphase_B(e, s, rho, t, bg_params_B)
        real(rp), intent(in) :: e, s, rho, t
        type(TEigphBgB), intent(in) :: bg_params_B
        real(rp) :: hlp

        hlp = bg_params_B%a_bg%eval(s) * e + bg_params_B%b_bg%eval(s)
        hlp = hlp + bg_params_B%b_bg2b%eval(s) * rho * rho
        hlp = hlp + bg_params_B%b_bg2u%eval(s) * t * t

        bg_eigenphase_B = hlp

    end function bg_eigenphase_B

    ! background eigenphase for A symmetry
    real(rp) function bg_eigenphase_A(e, s, rho, t, bg_params_A)
        real(rp), intent(in) :: e, s, rho, t
        type(TEigphBgA), intent(in) :: bg_params_A
        real(rp) :: hlp

        hlp = bg_params_A%a_bg%eval(s) * e 
        hlp = hlp + bg_params_A%a_bg1b%eval(s) * rho * e
        hlp = hlp + bg_params_A%a_bg2u%eval(s) * t * t * e
        hlp = hlp + bg_params_A%b_bg%eval(s)
        hlp = hlp + bg_params_A%b_bg1b%eval(s) * rho
        hlp = hlp + bg_params_A%b_bg2u%eval(s) * t * t 
        hlp = hlp + bg_params_A%b_bg3bu%eval(s) * rho * t * t

        bg_eigenphase_A = hlp

    end function bg_eigenphase_A

    ! sum of bg and res eigenphase for B symmetry    
    real(rp) function eigenphase_B(e, s, rho, t, hd_params, vde_params, &
            & bg_params_B)
        real(rp), intent(in) :: e, s, rho, t
        type(THdParams), intent(in) :: hd_params
        type(TVdeParams), intent(in) :: vde_params
        type(TEigphBgB), intent(in) :: bg_params_B
        real(rp) :: hlp

        hlp = bg_eigenphase_B(e, s, rho, t, bg_params_B)
        hlp = hlp + res_eigenphase_B(e, s, rho, t, hd_params, vde_params)

        eigenphase_B = hlp
        
    end function eigenphase_B

    ! sum of bg and res eigenphase for A symmetry    
    real(rp) function eigenphase_A(e, s, rho, t, hd_params, vde_params, &
            & bg_params_A)
        real(rp), intent(in) :: e, s, rho, t
        type(THdParams), intent(in) :: hd_params
        type(TVdeParams), intent(in) :: vde_params
        type(TEigphBgA), intent(in) :: bg_params_A
        real(rp) :: hlp

        hlp = bg_eigenphase_A(e, s, rho, t, bg_params_A)
        hlp = hlp + res_eigenphase_A(e, s, rho, t, hd_params, vde_params)

        eigenphase_A = hlp
        
    end function eigenphase_A


end module eigenphase

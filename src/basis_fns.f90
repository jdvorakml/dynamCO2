module basis_fns

    use envir
    implicit none

    contains

    ! Calculates normalized Hermite polynomials by recurrent relation,
    ! see Num.Rec.4.5.19. The resulting h_n(x) equals 
    ! sqrt(2**n*n!/sqrt(pi)) * the usual Hermite H_n(x)
    ! and is normalized to kroneker delta itegrated with the weigth exp(-x*x)
    real(rp) function hermite(n, x)
        integer, intent(in) :: n
        real(rp), intent(in) :: x
        real(rp) :: h0, h1, hh
        integer :: j

        h0 = 0.0_rp
        h1 = 1.0_rp / pi**0.25_rp
        if (n == 0) then
            hermite = h1    
        else
            do j = 0, n-1
                hh = sqrt(2.0_rp / (j+1) )* x * h1 - sqrt(j/(j+1.0_rp)) * h0
                h0 = h1
                h1 = hh
            enddo
            hermite = hh
        endif

    end function hermite

    ! Calculates Laguere polynomials by recurrent relation, see Num.Rec.4.5.12.
    real(rp) function laguere(n, alpha, x)
        integer, intent(in) :: n
        real(rp), intent(in) :: alpha, x
        real(rp) :: h0, h1, hh
        integer :: j
     
        h0 = 0.0_rp
        h1 = 1.0_rp
        if (n == 0) then
            laguere = h1    
        else
            do j = 0, n-1
                hh = ((alpha + 1.0_rp+j+j-x) * h1 - (j+alpha)*h0) / (j+1.0_rp)
                h0 = h1
                h1 = hh
            enddo
            laguere = hh
        endif

    end function laguere


end module basis_fns

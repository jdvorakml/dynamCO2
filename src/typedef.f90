module typedef

    ! =========================================================================
    ! Definitions of basic derived types for model parameters
    ! =========================================================================

    use envir
    implicit none

    private
    public :: TPoly, TVdeTerm, TVdeTerm2

    ! -------------------------------------------------------------------------
    ! Polynomial class TPoly
    ! -------------------------------------------------------------------------
     type :: TPoly
        ! polynomial coefficients in ascending order, i.e. coefs(1) is constant
        !   coefficient
        real(rp), allocatable :: coefs(:)
        ! name of the polynomial - optional, if not given to constructor,
        !   default name "poly" is used
        character(:), allocatable :: id
        ! class methods
        contains 
        ! evaluate polynomial at point x
        procedure, pass :: eval => eval_poly
        ! print values of coefficients
        procedure, pass :: print => print_TPoly
        final :: destructor_TPoly
    end type
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Continuum coupling class TVdeTerm  VdE(x) = a(x) * (b*E)^alp * exp(-b*E)
    ! -------------------------------------------------------------------------
    type :: TVdeTerm
        ! parameter a - polynomial
        type(TPoly) :: a
        ! threshold exponent alp and exponential parameter b
        real(rp) :: alp, b
        ! name of the coupling - optional, if not given to constructor,
        !   default name "vde" is used
        character(:), allocatable :: id
        ! class methods
        contains
        ! evaluate polynomial parameter a at point x
        procedure, pass :: eval_a => eval_poly_a
        ! evaluate coupling at given energy and coordinate x, i.e.
        ! return a(x) * (b*E)^alp * exp(-b*E)
        procedure, pass :: eval => eval_vde
        ! evaluate only energy part (b*E)^alp * exp(-b*E)
        procedure, pass :: eval_epart  => eval_vde_epart
        ! print values of parameters
        procedure, pass :: print => print_TVdeTerm
        final :: destructor_TVdeTerm
    end type
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Continuum coupling class TVdeTerm2
    ! VdE(x) = a1(x)*(b1*E)^alp2 * exp(-b1*E) + a2(x)*(b2*E)^alp2 * exp(-b2*E) 
    ! -------------------------------------------------------------------------
    type :: TVdeTerm2
        ! parameter a - polynomial
        type(TPoly) :: a1, a2
        ! threshold exponent alp and exponential parameter b
        real(rp) :: alp1, alp2, b1, b2
        ! name of the coupling - optional, if not given to constructor,
        !   default name "vde" is used
        character(:), allocatable :: id
        ! class methods
        contains
        ! evaluate polynomial parameter a at point x
        procedure, pass :: eval_a1 => eval_poly_a1
        procedure, pass :: eval_a2 => eval_poly_a2
        ! evaluate coupling at given energy and coordinate x, i.e.
        ! return a1(x)*(b1*E)^alp1*exp(-b2*E) + a2(x)*(b2*E)^alp2 * exp(-b2*E)
        procedure, pass :: eval => eval_vde2
        ! evaluate only energy part 1 (b1*E)^alp1 * exp(-b1*E)
        procedure, pass :: eval_epart1 => eval_vde2_epart1
        ! evaluate only energy part 2 (b2*E)^alp2 * exp(-b2*E)
        procedure, pass :: eval_epart2 => eval_vde2_epart2
        ! print values of parameters
        procedure, pass :: print => print_TVdeTerm2
        final :: destructor_TVdeTerm2
    end type
    ! #########################################################################

    interface TPoly
        module procedure constructor_TPoly
    end interface TPoly

    ! two overloaded constructors for TVdeTerm
    ! initialize parameters a either by variable of TPoly type or by given 
    !   array of coefficients
    interface TVdeTerm
        module procedure constructor_TVdeTerm_from_TPoly, &
            & constructor_TVdeTerm_from_array
    end interface TVdeTerm

    interface TVdeTerm2
        module procedure constructor_TVdeTerm2_from_array
    end interface TVdeTerm2

    contains 

    ! evaluation of polynomial defined by coefficients coefs at point x using 
    !   Horner's method
    real(rp) function polynomial(x, coefs)
        real(rp), intent(in) :: x, coefs(:)
        real(rp) :: p
        integer :: n, i

        n = size(coefs)
        p = coefs(n)
        do i = n-1, 1, -1
            p = p * x + coefs(i)
        end do
        polynomial = p

    end function polynomial

    ! -------------------------------------------------------------------------
    ! Procedures for polynomial class TPoly
    ! -------------------------------------------------------------------------
    real(rp) function eval_poly(self, x)
        class(TPoly), intent(in) :: self
        real(rp), intent(in) :: x

        eval_poly = polynomial(x, self%coefs)

    end function eval_poly


    function constructor_TPoly(coefs, id) result(self)
        type(TPoly) :: self
        real(rp), intent(in) :: coefs(:)
        character(*), optional, intent(in) :: id

        allocate(self%coefs(size(coefs)))
        self%coefs = coefs

        if (present(id)) then
            self%id = id
        else
            self%id = 'poly'
        end if

    end function constructor_TPoly


    subroutine destructor_TPoly(self)
        type(TPoly) :: self

        if (allocated(self%coefs)) deallocate(self%coefs)
        if (allocated(self%id)) deallocate(self%id)

    end subroutine destructor_TPoly

    
    subroutine print_TPoly(self, print_unit_id)
        class(TPoly), intent(in) :: self
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A, A, *(G0.18, 2X))') self%id, ': coefs = ', self%coefs

    end subroutine print_TPoly
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Procedures for continuum coupling class TVdeTerm
    ! -------------------------------------------------------------------------
    function constructor_TVdeTerm_from_TPoly(a, alp, b, id) result(self)
        type(TVdeTerm) :: self
        type(TPoly), intent(in) :: a
        real(rp), intent(in) :: alp, b
        character(*), optional, intent(in) :: id

        self%a = a
        self%alp = alp
        self%b = b

        if (present(id)) then
            self%id = id
        else
            self%id = 'vde'
        end if

    end function constructor_TVdeTerm_from_TPoly


    function constructor_TVdeTerm_from_array(a, alp, b, id) result(self)
        type(TVdeTerm) :: self
        real(rp), intent(in) :: a(:), alp, b
        character(*), optional, intent(in) :: id

        if (present(id)) then
            self%id = id
        else
            self%id = 'vde'
        end if

        self%a = TPoly(coefs=a, id=self%id // '_a')
        self%alp = alp
        self%b = b

    end function constructor_TVdeTerm_from_array


    subroutine destructor_TVdeTerm(self)
        type(TVdeTerm) :: self

        call destructor_TPoly(self%a)

    end subroutine destructor_TVdeTerm

    ! evaluate polynomial parameter a at point x
    real(rp) function eval_poly_a(self, x)
        class(TVdeTerm), intent(in) :: self
        real(rp), intent(in) :: x

        eval_poly_a = polynomial(x, self%a%coefs)

    end function eval_poly_a

    ! evaluate continuum coupling at energy and point x
    ! vdE(x) = a(x) * (b*E)^alp * exp(-b*E)
    real(rp) function eval_vde(self, energy, x)
        class(TVdeTerm), intent(in) :: self
        real(rp), intent(in) :: energy, x
        real(rp) :: be, a

        if (energy < 0.0_rp) then
            eval_vde = 0.0_rp
        else
            be = self%b * energy
            a = self%eval_a(x)
            eval_vde = a * be**self%alp * exp(-be)
        end if

    end function eval_vde

    ! evaluate energetic part of continuum coupling at energy,
    ! i.e. return (b*E)^alp * exp(-b*E)
    real(rp) function eval_vde_epart(self, energy)
        class(TVdeTerm), intent(in) :: self
        real(rp), intent(in) :: energy
        real(rp) :: be

        if (energy < 0.0_rp) then
            eval_vde_epart = 0.0_rp
        else
            be = self%b * energy
            eval_vde_epart = be**self%alp * exp(-be)
        end if

    end function eval_vde_epart


    subroutine print_TVdeTerm(self, print_unit_id)
        class(TVdeTerm), intent(in) :: self
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A, A, *(G0.18, 2X))') self%id, ': coefs_a = ', self%a%coefs 
        write(id, '(A, A, G0.2, A, G0.18)') repeat(' ', len(self%id)+2), 'alp = ',&
            & self%alp, ', b = ', self%b

    end subroutine print_TVdeTerm
    ! #########################################################################

    ! -------------------------------------------------------------------------
    ! Procedures for continuum coupling class TVdeTerm2
    ! -------------------------------------------------------------------------
    function constructor_TVdeTerm2_from_array(a1, alp1, b1, &
            & a2, alp2, b2, id) result(self)
        type(TVdeTerm2) :: self
        real(rp), intent(in) :: a1(:), a2(:), alp1, alp2, b1, b2
        character(*), optional, intent(in) :: id

        if (present(id)) then
            self%id = id
        else
            self%id = 'vde2'
        end if

        self%a1 = TPoly(coefs=a1, id=self%id // '_a1')
        self%a2 = TPoly(coefs=a2, id=self%id // '_a2')
        self%alp1 = alp1
        self%alp2 = alp2
        self%b1 = b1
        self%b2 = b2

    end function constructor_TVdeTerm2_from_array


    subroutine destructor_TVdeTerm2(self)
        type(TVdeTerm2) :: self

        call destructor_TPoly(self%a1)
        call destructor_TPoly(self%a2)

    end subroutine destructor_TVdeTerm2

    ! evaluate polynomial parameter a1 at point x
    real(rp) function eval_poly_a1(self, x)
        class(TVdeTerm2), intent(in) :: self
        real(rp), intent(in) :: x

        eval_poly_a1 = polynomial(x, self%a1%coefs)

    end function eval_poly_a1

     ! evaluate polynomial parameter a1 at point x
    real(rp) function eval_poly_a2(self, x)
        class(TVdeTerm2), intent(in) :: self
        real(rp), intent(in) :: x

        eval_poly_a2 = polynomial(x, self%a2%coefs)

    end function eval_poly_a2

    ! evaluate continuum coupling at energy and point x
    ! vdE(x) = a1(x) * (b1*E)^alp1 * exp(-b1*E) +
    !  + a2(x) * (b2*E)^alp2 * exp(-b2*E)
    real(rp) function eval_vde2(self, energy, x)
        class(TVdeTerm2), intent(in) :: self
        real(rp), intent(in) :: energy, x
        real(rp) :: be1, be2, a1, a2

        if (energy < 0.0_rp) then
            eval_vde2 = 0.0_rp
        else
            be1 = self%b1 * energy
            be2 = self%b2 * energy
            a1 = self%eval_a1(x)
            a2 = self%eval_a2(x)
            eval_vde2 = a1 * be1**self%alp1 * exp(-be1)
            eval_vde2 = eval_vde2 + a2 * be2**self%alp2 * exp(-be2)
        end if

    end function eval_vde2

    ! evaluate energetic part 1 of continuum coupling at energy,
    ! i.e. return (b1*E)^alp1 * exp(-b1*E)
    real(rp) function eval_vde2_epart1(self, energy)
        class(TVdeTerm2), intent(in) :: self
        real(rp), intent(in) :: energy
        real(rp) :: be

        if (energy < 0.0_rp) then
            eval_vde2_epart1 = 0.0_rp
        else
            be = self%b1 * energy
            eval_vde2_epart1 = be**self%alp1 * exp(-be)
        end if

    end function eval_vde2_epart1

    ! evaluate energetic part 2 of continuum coupling at energy,
    ! i.e. return (b2*E)^alp2 * exp(-b2*E)
    real(rp) function eval_vde2_epart2(self, energy)
        class(TVdeTerm2), intent(in) :: self
        real(rp), intent(in) :: energy
        real(rp) :: be

        if (energy < 0.0_rp) then
            eval_vde2_epart2 = 0.0_rp
        else
            be = self%b2 * energy
            eval_vde2_epart2 = be**self%alp2 * exp(-be)
        end if

    end function eval_vde2_epart2


    subroutine print_TVdeTerm2(self, print_unit_id)
        class(TVdeTerm2), intent(in) :: self
        integer, optional, intent(in) :: print_unit_id
        integer :: id

        if (present(print_unit_id)) then
            id = print_unit_id
        else
            id = stdout_unit
        end if

        write(id, '(A, A, *(G0.18, 2X))') self%id, ': coefs_a1 = ', self%a1%coefs 
        write(id, '(A, A, G0.2, A, G0.18)') repeat(' ', len(self%id)+2), &
            & 'alp1 = ', self%alp1, ', b1 = ', self%b1
        write(id, '(A, A, *(G0.18, 2X))') repeat(' ', len(self%id)+2), &
            & 'coefs_a2 = ', self%a2%coefs 
        write(id, '(A, A, G0.2, A, G0.18)') repeat(' ', len(self%id)+2), &
            & 'alp2 = ', self%alp2, ', b2 = ', self%b2

    end subroutine print_TVdeTerm2
    ! #########################################################################

end module typedef

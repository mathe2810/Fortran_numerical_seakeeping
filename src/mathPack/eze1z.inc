!! ---------------------------------------------------------------------
!! File : eze1z.inc
!! Description: Computes exp(z) * E1(z) for a complex z = xx + i yy,
!!              E1 being the exponential integral function.
!!              ec = real part, es = imaginary part.
!!              Three algorithms depending on |z| (Hess & Smith, 1967) :
!!                - power series                  (small |z|)
!!                - continued fraction            (medium |z|)
!!                - asymptotic expansion          (|z| > 25)
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, GOTO removed)
!! ---------------------------------------------------------------------
Subroutine EZE1Z( xx, yy, ec, es )
    Implicit None
    Real(8), intent(in)  :: xx, yy
    Real(8), intent(out) :: ec, es
    !!... Constants
    Real(8), parameter :: pi    = 3.14159265358979d0
    Real(8), parameter :: gamma = 0.5772156649015d0     !! Euler's constant
    Real(8), parameter :: tol   = 1.0d-8
    !!... Local variables
    Integer    :: n, j
    Real(8)    :: x, y, r, c
    Real(8)    :: er, ei, sb, fn, cn, cc, ss
    Real(8)    :: termOld, termNew, exc, exs
    Logical    :: isImagConverged
    Complex(8) :: z, z1, zSub, zs

    x = xx
    y = abs(yy)
    r = sqrt(x * x + y * y)
    c = atan2(y, x)

    if ( r > 25.0d0 ) then

        !!... Asymptotic expansion : exp(z) E1(z) ~ sum (-1)^n n! / z^(n+1)
        termOld = -1.0d0 / r
        exc = termOld * cos(c)
        exs = termOld * sin(c)
        loopAsymp: do n = 2, 100
            termNew = -termOld / r * dble(n - 1)

            isImagConverged = .TRUE.
            if ( exs /= 0.0d0 ) isImagConverged = ( abs(termNew / exs) <= tol )

            if ( isImagConverged .and. exc /= 0.0d0 ) then
                if ( abs(termNew / exc) <= tol ) exit loopAsymp
            end if

            !!... Divergent series : stop at the smallest term
            if ( abs(termOld) < abs(termNew) ) exit loopAsymp

            termOld = termNew
            exc = exc + termOld * cos(c * dble(n))
            exs = exs + termOld * sin(c * dble(n))
        end do loopAsymp

        ec = -exc
        es = exs
        !!... Branch cut on the negative real axis
        if ( abs(pi - abs(c)) < 1.0d-10 ) es = -pi * exp(x)

    else if ( ( x > 0.0d0 .and. r > 8.0d0 ) .or. ( x <= 0.0d0 .and. y > 10.0d0 ) ) then

        !!... Continued fraction, evaluated from the bottom
        z    = cmplx(x, y, kind = 8)
        z1   = (1.0d0, 0.0d0)
        zSub = (10.0d0, 0.0d0)
        zs   = z + zSub / (z1 + zSub / z)
        do j = 1, 9
            zSub = cmplx(dble(10 - j), 0.0d0, kind = 8)
            zs   = z + zSub / (z1 + zSub / zs)
        end do
        zSub = z1 / zs
        ec = real(zSub)
        es = aimag(zSub)

    else

        !!... Power series : E1(z) = -gamma - ln(z) - sum (-z)^n / (n n!)
        er = -gamma - log(r) + r * cos(c)
        ei = -c + r * sin(c)
        sb = -r
        loopSeries: do n = 2, 100
            fn = dble(n)
            cn = c * fn
            sb = -sb * r * (fn - 1.0d0) / fn / fn
            er = er - sb * cos(cn)
            ei = ei - sb * sin(cn)

            if ( n == 100 ) exit loopSeries
            if ( ei /= 0.0d0 ) then
                if ( abs(sb / ei) > tol ) cycle loopSeries
            end if
            if ( abs(sb / er) <= tol ) exit loopSeries
        end do loopSeries

        !!... Multiply by exp(z)
        cc = exp(x) * cos(y)
        ss = exp(x) * sin(y)
        ec = cc * er - ss * ei
        es = cc * ei + ss * er

    end if

    !!... Symmetry : result for yy < 0 is the complex conjugate
    if ( yy < 0.0d0 ) es = -es

End Subroutine

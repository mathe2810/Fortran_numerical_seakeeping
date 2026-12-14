!! ---------------------------------------------------------------------
!! File : trcoef.F90
!! Description: Transmission (CT) and reflection (CR) coefficients of
!!              the incident wave, for the fixed body (diffraction only)
!!              and for the freely floating body (diffraction + radiated
!!              waves). Energy check : CT^2 + CR^2 = 1.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine TRCOEF( ak, iPrint )
    Implicit None
    Real(8), intent(in) :: ak
    Integer, intent(in) :: iPrint
    !!... Shared data
    Complex(8) :: zha(4), zhb(4)
    Common /KCH/ zha, zhb
    Complex(8) :: zMtn(3)
    Common /MTN/ zMtn
    !!... Local variables
    Integer    :: i
    Real(8)    :: tt, rr, cDif, ct, cr, cFre
    Complex(8) :: zi, ztDif, zrDif, ztFre, zrFre

    zi = (0.0d0, 1.0d0)

    !!... Fixed body
    ztDif = 1.0d0 + zi * zhb(4)
    zrDif = zi * zha(4)
    tt    = abs(ztDif)
    rr    = abs(zrDif)
    cDif  = tt**2 + rr**2

    !!... Freely floating body : add the waves radiated by the motions
    ztFre = ztDif
    zrFre = zrDif
    do i = 1, 3
        ztFre = ztFre - zi * ak * zMtn(i) * zhb(i)
        zrFre = zrFre - zi * ak * zMtn(i) * zha(i)
    end do
    ct   = abs(ztFre)
    cr   = abs(zrFre)
    cFre = ct**2 + cr**2

    if ( iPrint == 0 ) return
    write(6, 600) ak, tt, rr, cDif, ct, cr, cFre
600 format(//5X,'******* TRANSMISSION & REFLECTION COEFF. ( K*', &
        &  'B/2=',F8.4,' ) *******',/29X,'CT',12X,'CR',8X,'CT**2+CR**2', &
        &   /10X,'DIFFRACTION',2X,E11.4,3X,E11.4,3X,E12.5, &
        &   /10X,'MOTION FREE',2X,E11.4,3X,E11.4,3X,E12.5)

End Subroutine

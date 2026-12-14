!! ---------------------------------------------------------------------
!! File : motion.inc
!! Description: Equation of motion in the frequency domain (sway, heave,
!!              roll about G) :
!!                [ -w^2 (M + a) - i w b + C ] xi = F_exc
!!              Forces are computed about O (waterline), motions about G :
!!              the og terms transfer between the two points.
!!              Writes the RAO (amplitude and phase) in MotionRAO.dat.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, method of typSeakeeping)
!! ---------------------------------------------------------------------
Subroutine Motion_typSeakeeping( this, body, ak, iPrint )
    Use modCom, only : pi
    Use modMathPack, only : ZSweep
    Use modGeometry, only : typLewisSection
    Implicit None
    Class(typSeakeeping), intent(inout) :: this
    Type(typLewisSection), intent(in) :: body
    Real(8), intent(in) :: ak
    Integer, intent(in) :: iPrint
    !!... Local variables
    Integer    :: i
    Real(8)    :: sml, ampG(3), phaG(3)
    Complex(8) :: zaa(3, 3), zbb(3), zMtnG(3)

    sml = 1.0d-14

    Associate( cMas => body%cMas, c22 => body%c22, og => body%og, kzz => body%kzz, gm => body%gm, &
        &      zab => this%zab, zexf => this%zexf, zMtnO => this%zMtnO, iRao => this%iRao )

    !!... Sway
    zaa(1, 1) = -ak * (cMas + zab(1, 1))
    zaa(1, 2) = -ak *  zab(1, 2)
    zaa(1, 3) = -ak * (zab(1, 3) + og * zab(1, 1))
    zbb(1)    = zexf(1)

    !!... Heave
    zaa(2, 1) = -ak * zab(2, 1)
    zaa(2, 2) = -ak * (cMas + zab(2, 2)) + c22
    zaa(2, 3) = -ak * (zab(2, 3) + og * zab(2, 1))
    zbb(2)    = zexf(2)

    !!... Roll
    zaa(3, 1) = -ak * (zab(3, 1) + og * zab(1, 1))
    zaa(3, 2) = -ak * (zab(3, 2) + og * zab(1, 2))
    zaa(3, 3) = -ak * (cMas * kzz**2 + zab(3, 3) + og * zab(1, 3) &
        &       + og * (zab(3, 1) + og * zab(1, 1))) + cMas * gm
    zbb(3)    = zexf(3) + og * zexf(1)

    Call ZSWEEP( 3, 3, zaa, zbb, 1, sml )
    if ( abs(zaa(1, 1)) < sml ) write(6, 600)
600 format(///10X,'+++ ERROR: ZSWEEP IN (MOTION) +++'///)

    !!... Motions about G, then about O (sway_O = sway_G + OG roll)
    do i = 1, 3
        zMtnG(i) = zbb(i)
    end do
    zMtnO(1) = zMtnG(1) + og * zMtnG(3)
    zMtnO(2) = zMtnG(2)
    zMtnO(3) = zMtnG(3)

    !!... RAO : roll is divided by K (roll / (K zeta_a))
    do i = 1, 3
        ampG(i) = abs(zMtnG(i))
        if ( i == 3 ) ampG(i) = ampG(i) / ak
        phaG(i) = atan2(aimag(zMtnG(i)), real(zMtnG(i))) * 180.0d0 / pi
    end do

    write(iRao, 620) ak, (ampG(i), i = 1, 3), (phaG(i), i = 1, 3)

    if ( iPrint == 0 ) return
    write(6, 610) ak, (ampG(i), phaG(i), i = 1, 3)
610 format(//5X,'+++++ MOTIONS ABOUT ''G'' FOR K*B/2=',F7.3, &
        &   '+++++',/20X,'AMP.',7X,'PHASE',/9X,'SWAY ',E11.4, &
        &   2X,F9.3,' (DEG)' ,/9X, 'HEAVE ',E11.4,2X,F9.3,' (DEG)', &
        &   /9X, 'ROLL ',E11.4,2X,F9.3,' (DEG)')
620 format(99(1pe15.6))

    End Associate

End Subroutine

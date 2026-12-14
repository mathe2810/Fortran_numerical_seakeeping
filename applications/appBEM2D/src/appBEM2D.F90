!! ---------------------------------------------------------------------
!! File : appBEM2D.F90
!! Description: Main program for 2-D radiation and diffraction problems
!!              of a general-shaped 2-D body by integral-equation method.
!!              Reads the body and the wave number range, builds the body
!!              once, then loops over the wave numbers.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, classes)
!! ---------------------------------------------------------------------
Program appBEM2D
    Use modGeometry, only : typLewisSection
    Use modBEM, only : typBEM2D
    Use modHydro, only : FORCE, MOTION, TRCOEF, iRao, iDif, iRad
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------
    !!... Inputs
    Integer :: nb, nt, nTPlus, nK
    Real(8) :: h0, sig1, sig2, ogd, kzzb
    Real(8) :: kStart, kEnd
    !!... Local variables
    Integer :: iPrint, nPrint, iK
    Real(8) :: dk, akb
    !!... Body section
    Type(typLewisSection) :: body
    !!... BEM solver
    Type(typBEM2D) :: bem

    iPrint = 1
    nPrint = 0

    !!... Body : number of panels, B/2D, area coefficients right/left
    write(6, *) "INPUT NB,H0,SIG1,SIG2: "
    read(5, *) nb, h0, sig1, sig2
    write(6, 600) nb, h0, sig1, sig2
    ogd  = 0.05d0      !! OG/D
    kzzb = 0.35d0      !! kzz/(B/2)

    !!... Extra points on the waterline (irregular frequencies)
    write(*, *) "NT plus value:"
    read(5, *) nTPlus
    nt = nb + nTPlus

    Call body%Init( nb, nt, h0, sig1, sig2, ogd, kzzb, nPrint )
    Call bem%Init( body )

    open(newunit = iRao, file = "MotionRAO.dat",      status = "replace")
    open(newunit = iDif, file = "DiffForce.dat",      status = "replace")
    open(newunit = iRad, file = "RadiationForce.dat", status = "replace")

    !!... Wave number range K*B/2
    write(6, *) "KB Start, KB End, nK: "
    read(5, *) kStart, kEnd, nK

    dk  = (kEnd - kStart) / ( nK - 1.d0 )
    akb = kStart
    loopWaveNumber: do iK = 1, nK
        Call bem%Solve ( body, akb )
        Call bem%Kochin( body, akb, nPrint )
        Call FORCE ( body, bem, akb, iPrint )
        Call MOTION( body, akb, iPrint )
        Call TRCOEF( bem, akb, iPrint )
        akb = akb + dk
    end do loopWaveNumber

    close(iRao)
    close(iDif)
    close(iRad)

    Call bem%Destroy()
    Call body%Destroy()

600 format(//14X,48('*') &
        &   /19X,'2-D RADIATION AND DIFFRACTION PROBLEMS', &
        &   /19X,'    OF A GENERAL-SHAPED 2-D BODY', &
        &   /19X,'     BY INTEGRAL-EQUATION METHOD',/14X,48('*'), &
        &  //15X,'NUMBER OF PANELS OVER THE WHOLE BODY---(NB)=',I4, &
        &   /15X,'HALF-BEAM TO DRAFT RATIO---------H0(=B/2/D)=',F8.4, &
        &   /15X,'SECTIONAL AREA RATIO FOR RIGHT-SIG1(=S/B/D)=',F8.4, &
        &   /15X,'SECTIONAL AREA RATIO FOR LEFT--SIG2(=S/B/D)=',F8.4/)

!! ---------------------------------------------------------------------
End Program
!! ---------------------------------------------------------------------

!! ---------------------------------------------------------------------
!! File : appBEM2D.F90
!! Description: Main program for 2-D radiation and diffraction problems
!!              of a general-shaped 2-D body by integral-equation method.
!!              Reads the inputs in a namelist file (input.nml by default),
!!              builds the body once, then loops over the wave numbers.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, classes)
!! ---------------------------------------------------------------------
Program appBEM2D
    Use modGeometry, only : typLewisSection
    Use modBEM, only : typBEM2D
    Use modHydro, only : typSeakeeping
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------
    !!... Inputs (namelist file)
    Integer :: nb, nTPlus, nK, nPrint
    Real(8) :: h0, sig1, sig2, ogd, kzzb
    Real(8) :: kStart, kEnd
    Namelist /section/ nb, h0, sig1, sig2, ogd, kzzb, nTPlus
    Namelist /waves/   kStart, kEnd, nK
    Namelist /output/  nPrint
    !!... Local variables
    Character(len = 256) :: inputFile
    Integer :: iInp, ios, iPrint, iK, nt
    Real(8) :: dk, akb
    !!... Body section
    Type(typLewisSection) :: body
    !!... BEM solver
    Type(typBEM2D) :: bem
    !!... Seakeeping results
    Type(typSeakeeping) :: sea

    !!... Default values
    ogd    = 0.05d0      !! OG/D
    kzzb   = 0.35d0      !! kzz/(B/2)
    nTPlus = 0
    nPrint = 0
    iPrint = 1

    !!... Version of the code (macros defined by config/config.cmake)
#ifdef __GIT_BRANCH__
    write(6, *) "Git branch : ", __GIT_BRANCH__
#endif
#ifdef __GIT_COMMIT_HASH__
    write(6, *) "Git commit : ", __GIT_COMMIT_HASH__
#endif

    !!... Input file : first argument of the command line, input.nml by default
    inputFile = "input.nml"
    if ( command_argument_count() >= 1 ) Call get_command_argument(1, inputFile)
    write(6, *) "Input file : ", trim(inputFile)

    open(newunit = iInp, file = trim(inputFile), status = "old", action = "read", iostat = ios)
    if ( ios /= 0 ) stop "Cannot open the input file"
    read(iInp, nml = section, iostat = ios)
    if ( ios /= 0 ) stop "Error in namelist &section"
    read(iInp, nml = waves, iostat = ios)
    if ( ios /= 0 ) stop "Error in namelist &waves"
    read(iInp, nml = output, iostat = ios)
    if ( ios /= 0 ) stop "Error in namelist &output"
    close(iInp)

    !!... Checks
    if ( nb < 2 .or. mod(nb, 2) /= 0 ) stop "nb must be even and >= 2"
    if ( nTPlus < 0 ) stop "nTPlus must be >= 0"
    if ( nK < 1 ) stop "nK must be >= 1"

    !!... Body : number of panels, B/2D, area coefficients right/left
    write(6, 600) nb, h0, sig1, sig2

    !!... Extra points on the waterline (irregular frequencies)
    nt = nb + nTPlus

    Call body%Init( nb, nt, h0, sig1, sig2, ogd, kzzb, nPrint )
    Call bem%Init( body )

    Call sea%Init()

    !!... Wave number range K*B/2
    dk = 0.0d0
    if ( nK > 1 ) dk = (kEnd - kStart) / ( nK - 1.d0 )
    akb = kStart
    loopWaveNumber: do iK = 1, nK
        Call bem%Solve ( body, akb )
        Call bem%Kochin( body, akb, nPrint )
        Call sea%Force ( body, bem, akb, iPrint )
        Call sea%Motion( body, akb, iPrint )
        Call sea%TrCoef( bem, akb, iPrint )
        akb = akb + dk
    end do loopWaveNumber

    Call sea%Destroy()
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

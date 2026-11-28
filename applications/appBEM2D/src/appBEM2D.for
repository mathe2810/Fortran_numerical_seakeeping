      ! File : appBEM2D.for
      ! Description: Main program for 2-D radiation and diffraction problems of a general-shaped 2-D body by integral-equation method
      ! Author : Y. T. CHEN, 1990
      ! Modified by : M. LEON, 2026 
      
      PROGRAM MAIN
      IMPLICIT DOUBLE PRECISION (A-H,K,O-Z)
      COMMON /PAI/ PI,PI05,PI2
      COMMON /FILEOUT/ IRAO,IDIF,IRAD
      Integer :: nTPlus
      Double Precision :: kStart, kEnd, dk, akb
      Integer :: nK, iK

      PI  =3.14159265358979D0
      PI05=PI*0.5D0
      PI2 =PI*2.0D0
      IPRINT=1
      NPRINT=0
      
      write(6,*) "INPUT NB,H0,SIG1,SIG2: "

      READ(5,*)    NB,H0,SIG1,SIG2
      WRITE(6,600) NB,H0,SIG1,SIG2
      OGD =0.05D0
      KZZB=0.35D0
      
      write(*,*) "NT plus value:"
      read(5, *) nTPlus
      NT=NB + nTPlus
      
      !NT=NB+3
      CALL OFFSET(NB,NT,H0,SIG1,SIG2,OGD,KZZB,NPRINT)
      
      open(newunit=IRAO,file="MotionRAO.dat",status="replace")
      open(newunit=IDIF,file="DiffForce.dat",status="replace")
      open(newunit=IRAD,file="RadiationForce.dat",status="replace")

    !  WRITE(6,*) "INPUT AKB: "
    !1 READ(5,*,END=9) AKB
      WRITE(6,*) "KB Start, KB End, nK: "
      read(5,*) kStart, kEnd, nK
      
      dk = (kEnd - kStart) / ( nK - 1.D0 )
      akb = kStart
      do iK = 1, nK      

          CALL SOLVE (NB,NT,AKB)
          CALL KOCHIN(NB,AKB,NPRINT)
          CALL FORCE (NB,AKB,IPRINT)

          CALL MOTION(AKB,IPRINT)
          CALL TRCOEF(AKB,IPRINT)
          akb = akb + dk
      end do      
      
      !GOTO 1
      
      close(IRAO)
      close(IDIF)
      close(IRAD)
      
    9 STOP

  600 FORMAT(//14X,48('*')
     &   /19X,'2-D RADIATION AND DIFFRACTION PROBLEMS',
     &   /19X,'    OF A GENERAL-SHAPED 2-D BODY',
     &   /19X,'     BY INTEGRAL-EQUATION METHOD',/14X,48('*'),
     &  //15X,'NUMBER OF PANELS OVER THE WHOLE BODY---(NB)=',I4,
     &   /15X,'HALF-BEAM TO DRAFT RATIO---------H0(=B/2/D)=',F8.4,
     &   /15X,'SECTIONAL AREA RATIO FOR RIGHT-SIG1(=S/B/D)=',F8.4,
     &   /15X,'SECTIONAL AREA RATIO FOR LEFT--SIG2(=S/B/D)=',F8.4/)
      END

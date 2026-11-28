      ! File : kochin.for
      ! Description: Subroutine to compute Kochin function and accuracy check for 2-D radiation and diffraction problems of a general-shaped 2-D body by integral-equation method
      ! Author : Y. T. CHEN, 1990
      ! Modified by : M. LEON, 2026
      
      SUBROUTINE KOCHIN(NB,AK,IPRINT)
      IMPLICIT DOUBLE PRECISION (A-H,O-Y)
      IMPLICIT COMPLEX*16 (Z)

      PARAMETER (MX=105,NP=100,NQ=101)
      DIMENSION ABAR(3),EPS(3)
      COMMON /PAI/ PI,PI05,PI2
    	COMMON /ELM/ XP(MX),YP(MX),XQ(NQ),YQ(NQ)
      COMMON /VN2/ VN(3,NP)
      COMMON /FAI/ ZFI(4,NP)
      COMMON /KCH/ ZHA(4),ZHB(4)

      Z0=(0.0D0,0.0D0)
      ZI=(0.0D0,1.0D0)
      DO 10 M=1,4
      ZHA(M)=Z0
      ZHB(M)=Z0
   10 CONTINUE

      ZETA=-AK*(YQ(1)-ZI*XQ(1))
      ZEOLD=CDEXP(ZETA)
      DO 100 J=1,NB
      DX=XQ(J+1)-XQ(J)
      DY=YQ(J+1)-YQ(J)
      D =DSQRT(DX*DX+DY*DY)
      CDEL=DX/D
      SDEL=DY/D
      ZSUB=-(SDEL+ZI*CDEL)/AK
      ZETA=-AK*(YQ(J+1)-ZI*XQ(J+1))
      ZENEW=CDEXP(ZETA)
      ZFFA =ZSUB*(ZENEW-ZEOLD)
      ZFGA =-ZI*(ZENEW-ZEOLD)
      ZFFB =DCONJG(ZFFA)
      ZFGB =DCONJG(ZFGA)
      ZEOLD=ZENEW

      DO 110 M=1,3
      ZHA(M)=ZHA(M)+VN(M,J)*ZFFA-ZFI(M,J)*ZFGA
      ZHB(M)=ZHB(M)+VN(M,J)*ZFFB-ZFI(M,J)*ZFGB
  110 CONTINUE
      ZHA(4)=ZHA(4)-ZFI(4,J)*ZFGA
      ZHB(4)=ZHB(4)-ZFI(4,J)*ZFGB
  100 CONTINUE

      DO 200 I=1,3
      ABAR(I)=AK*CDABS(ZHA(I))
      EPS (I)=DATAN2(-DREAL(ZHA(I)),DIMAG(ZHA(I)))
  200 CONTINUE
      ZSYM=CDEXP(ZI*EPS(2))*DCOS(EPS(2))*ZI
      ZANT=CDEXP(ZI*EPS(1))*DSIN(EPS(1))
      ZHRA=ZSYM-ZANT
      ZHRB=ZSYM+ZANT

      IF(IPRINT.EQ.0) RETURN
      RTD=180.0D0/PI
      WRITE(6,600) AK,(ABAR(I),EPS(I)*RTD,I=1,3)
      WRITE(6,610) ZHA(4),ZHRA,ZHB(4),ZHRB
  600 FORMAT(/6X,'******* KOCHIN FUNCTION & ACCURACY CHECK ( ',
     &  'K*B/2=',F8.4,' ) *******',//5X,2(15X,'A-BAR',6X,'EPS(DEG)'),
     &   /9X,'SWAY: ',E12.5,2X,F9.3,4X,'HEAVE: ',E12.5,2X,F9.3,
     &   /9X,'ROLL: ',E12.5,2X,F9.3)
  610 FORMAT(/27X,'DIRECT CALCULATION',7X,'COMPUTED FROM RADIATION',
     &   /5X,'DIFFRACTION (+) ',2E13.4,2X,2E13.4,
     &   /5X,'DIFFRACTION (-) ',2E13.4,2X,2E13.4)
      RETURN
      END

      
      ! File : trcoef.for
      ! Description: Subroutine to compute the transmission and reflection coefficients for a general-shaped 2-D body
      ! Author : Y. T. CHEN, 1990
      ! Modified by : M. LEON, 2026

      SUBROUTINE TRCOEF(AK,IPRINT)
      IMPLICIT DOUBLE PRECISION (A-H,O-Y)
      IMPLICIT COMPLEX*16 (Z)

      COMMON /KCH/ ZHA(4),ZHB(4)
      COMMON /MTN/ ZMTN(3)

      ZI=(0.0D0,1.0D0)

      ZTDIF=1.0D0+ZI*ZHB(4)
      ZRDIF=ZI*ZHA(4)
      TT   =CDABS(ZTDIF)
      RR   =CDABS(ZRDIF)
      CDIF =TT**2+RR**2

      ZTFRE=ZTDIF
      ZRFRE=ZRDIF
      S=1.0D0
      DO 100 I=1,3
      S=-S
      ZTFRE=ZTFRE-ZI*AK*ZMTN(I)*ZHB(I)
      ZRFRE=ZRFRE-ZI*AK*ZMTN(I)*ZHA(I)
  100 CONTINUE
      CT   =CDABS(ZTFRE)
      CR   =CDABS(ZRFRE)
      CFRE =CT**2+CR**2

      IF(IPRINT.EQ.0) RETURN
      WRITE(6,600) AK,TT,RR,CDIF,CT,CR,CFRE
  600 FORMAT(//5X,'******* TRANSMISSION & REFLECTION COEFF. ( K*',
     &  'B/2=',F8.4,' ) *******',/29X,'CT',12X,'CR',8X,'CT**2+CR**2',
     &   /10X,'DIFFRACTION',2X,E11.4,3X,E11.4,3X,E12.5,
     &   /10X,'MOTION FREE',2X,E11.4,3X,E11.4,3X,E12.5)
      RETURN
      END

!! ---------------------------------------------------------------------
!! File : kochin.F90
!! Description: Kochin functions H+ (zha) and H- (zhb) : complex amplitude
!!              of the waves radiated/diffracted towards x -> +inf / -inf.
!!                H(+/-) = int ( dphi/dn - phi d/dn ) exp(-K y +/- i K x) ds
!!              Also prints an accuracy check (diffraction computed
!!              directly vs reconstructed from the radiation phases).
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine KOCHIN( nb, ak, iPrint )
    Implicit None
    Integer, intent(in) :: nb, iPrint
    Real(8), intent(in) :: ak
    !!... Dimensions
    Integer, parameter :: MX = 105, NP = 100, NQ = 101
    !!... Shared data
    Real(8) :: pi, pi05, pi2
    Common /PAI/ pi, pi05, pi2
    Real(8) :: xp(MX), yp(MX), xq(NQ), yq(NQ)
    Common /ELM/ xp, yp, xq, yq
    Real(8) :: vn(3, NP)
    Common /VN2/ vn
    Complex(8) :: zfi(4, NP)
    Common /FAI/ zfi
    Complex(8) :: zha(4), zhb(4)
    Common /KCH/ zha, zhb
    !!... Local variables
    Integer    :: i, j, m
    Real(8)    :: aBar(3), eps(3), dx, dy, d, cDel, sDel, rtd
    Complex(8) :: z0, zi, zeta, zeOld, zeNew, zSub
    Complex(8) :: zffa, zfga, zffb, zfgb, zSym, zAnt, zhra, zhrb

    z0 = (0.0d0, 0.0d0)
    zi = (0.0d0, 1.0d0)
    do m = 1, 4
        zha(m) = z0
        zhb(m) = z0
    end do

    zeta  = -ak * (yq(1) - zi * xq(1))
    zeOld = exp(zeta)
    loopPanel: do j = 1, nb
        dx = xq(j + 1) - xq(j)
        dy = yq(j + 1) - yq(j)
        d  = sqrt(dx * dx + dy * dy)
        cDel = dx / d
        sDel = dy / d

        !!... Exact integrals of exp(zeta) and of its normal derivative on the panel
        zSub  = -(sDel + zi * cDel) / ak
        zeta  = -ak * (yq(j + 1) - zi * xq(j + 1))
        zeNew = exp(zeta)
        zffa  = zSub * (zeNew - zeOld)
        zfga  = -zi * (zeNew - zeOld)
        zffb  = conjg(zffa)
        zfgb  = conjg(zfga)
        zeOld = zeNew

        !!... Radiation (dphi/dn = n_m)
        do m = 1, 3
            zha(m) = zha(m) + vn(m, j) * zffa - zfi(m, j) * zfga
            zhb(m) = zhb(m) + vn(m, j) * zffb - zfi(m, j) * zfgb
        end do
        !!... Scattering (dphi/dn = 0)
        zha(4) = zha(4) - zfi(4, j) * zfga
        zhb(4) = zhb(4) - zfi(4, j) * zfgb
    end do loopPanel

    !!... Amplitude ratio and phase of the radiated waves
    do i = 1, 3
        aBar(i) = ak * abs(zha(i))
        eps(i)  = atan2(-real(zha(i)), aimag(zha(i)))
    end do
    zSym = exp(zi * eps(2)) * cos(eps(2)) * zi
    zAnt = exp(zi * eps(1)) * sin(eps(1))
    zhra = zSym - zAnt
    zhrb = zSym + zAnt

    if ( iPrint == 0 ) return
    rtd = 180.0d0 / pi
    write(6, 600) ak, (aBar(i), eps(i) * rtd, i = 1, 3)
    write(6, 610) zha(4), zhra, zhb(4), zhrb
600 format(/6X,'******* KOCHIN FUNCTION & ACCURACY CHECK ( ', &
        &  'K*B/2=',F8.4,' ) *******',//5X,2(15X,'A-BAR',6X,'EPS(DEG)'), &
        &   /9X,'SWAY: ',E12.5,2X,F9.3,4X,'HEAVE: ',E12.5,2X,F9.3, &
        &   /9X,'ROLL: ',E12.5,2X,F9.3)
610 format(/27X,'DIRECT CALCULATION',7X,'COMPUTED FROM RADIATION', &
        &   /5X,'DIFFRACTION (+) ',2E13.4,2X,2E13.4, &
        &   /5X,'DIFFRACTION (-) ',2E13.4,2X,2E13.4)

End Subroutine

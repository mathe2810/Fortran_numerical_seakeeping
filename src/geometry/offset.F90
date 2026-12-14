!! ---------------------------------------------------------------------
!! File : offset.F90
!! Description: Builds the body section (Lewis form, two half sections
!!              with their own area coefficient), the panels, the
!!              generalized normal vector (n_x, n_y, x n_y - y n_x),
!!              the extra points on the waterline and the hydrostatics
!!              (mass, heave restoring coefficient, metacentric height).
!!              All lengths are nondimensionalized by B/2, y downward.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine OFFSET( nb, nt, h0, sig1, sig2, ogd, kzzb, iPrint )
    Implicit None
    Integer, intent(in) :: nb, nt, iPrint
    Real(8), intent(in) :: h0, sig1, sig2, ogd, kzzb
    !!... Dimensions
    Integer, parameter :: MX = 105, NP = 100, NQ = 101
    !!... Shared data
    Real(8) :: pi, pi05, pi2
    Common /PAI/ pi, pi05, pi2
    Real(8) :: cMas, c22, og, kzz, gm
    Common /MDT/ cMas, c22, og, kzz, gm
    Real(8) :: xp(MX), yp(MX), xq(NQ), yq(NQ)
    Common /ELM/ xp, yp, xq, yq
    Real(8) :: vn(3, NP)
    Common /VN2/ vn
    !!... Local variables
    Integer :: i, j, ii, iad, iOff
    Real(8) :: dth, sigma, rSub, amd, a1, a3, amb, th
    Real(8) :: dx, dy, d, ds, s1, s2, s3, sumMoment, obm

    open(newunit = iOff, file = "Offset.dat", status = "replace")

    iad = nt - nb
    dth = pi / dble(nb)

    !!... Right half section (Lewis form coefficients from H0 and sigma)
    sigma = sig1
    rSub = (h0 + 1.0d0)**2 + 8.0d0 * h0 * (1.0d0 - 4.0d0 * sigma / pi)
    amd  = 0.25d0 * (3.0d0 * (h0 + 1.0d0) - sqrt(rSub))
    a1   = 0.5d0 * (h0 - 1.0d0) / amd
    a3   = 0.5d0 * (h0 + 1.0d0) / amd - 1.0d0
    amb  = amd / h0

    do j = 1, nb / 2 + 1
        th = pi05 - dth * dble(j - 1)
        xq(j) = amb * ( (1.0d0 + a1) * sin(th) - a3 * sin(3.0d0 * th) )
        yq(j) = amb * ( (1.0d0 - a1) * cos(th) + a3 * cos(3.0d0 * th) )
    end do

    !!... Left half section
    sigma = sig2
    rSub = (h0 + 1.0d0)**2 + 8.0d0 * h0 * (1.0d0 - 4.0d0 * sigma / pi)
    amd  = 0.25d0 * (3.0d0 * (h0 + 1.0d0) - sqrt(rSub))
    a1   = 0.5d0 * (h0 - 1.0d0) / amd
    a3   = 0.5d0 * (h0 + 1.0d0) / amd - 1.0d0
    amb  = amd / h0

    do j = nb / 2 + 2, nb + 1
        th = pi05 - dth * dble(j - 1)
        xq(j) = amb * ((1.0d0 + a1) * sin(th) - a3 * sin(3.0d0 * th))
        yq(j) = amb * ((1.0d0 - a1) * cos(th) + a3 * cos(3.0d0 * th))
    end do

    do j = 1, nb + 1
        write(iOff, "(i5,99(1pe15.6))") j, xq(j), yq(j)
    end do
    close(iOff)

    !!... Collocation points and generalized normal vector
    do i = 1, nb
        xp(i) = (xq(i + 1) + xq(i)) / 2.0d0
        yp(i) = (yq(i + 1) + yq(i)) / 2.0d0
        dx = xq(i + 1) - xq(i)
        dy = yq(i + 1) - yq(i)
        d  = sqrt(dx * dx + dy * dy)
        vn(1, i) =  dy / d
        vn(2, i) = -dx / d
        vn(3, i) = xp(i) * vn(2, i) - yp(i) * vn(1, i)
    end do

    !!... Extra points on the waterline, inside the body
    if ( iad /= 0 ) then
        ds = (xq(1) - xq(nb + 1)) / dble(iad + 1)
        do i = 1, iad
            ii = nb + i
            xp(ii) = xq(nb + 1) + ds * dble(i)
            yp(ii) = 0.0d0
        end do
    end if

    !!... Hydrostatics
    cMas = (sig1 + sig2) / h0
    c22  = (xq(1) - xq(nb + 1)) / xq(1)
    og   = ogd / h0
    kzz  = kzzb
    sumMoment = 0.0d0
    do j = 1, nb
        s1 = yq(j + 1) - yq(j)
        s2 = xq(j    ) * (2.0d0 * yq(j    ) + yq(j + 1))
        s3 = xq(j + 1) * (2.0d0 * yq(j + 1) + yq(j    ))
        sumMoment = sumMoment + s1 * (s2 + s3)
    end do
    obm = sumMoment / 6.0d0
    gm  = (2.0d0 / 3.0d0 - obm) / cMas + og

    write(6, 600) cMas, c22, ogd, kzz, gm
    if ( iPrint == 0 ) return
    write(6, 610)
    do j = 1, nb + 1
        write(6, 620) j, xq(j), yq(j), xp(j), yp(j)
    end do
600 format( &
        &    15X,'NONDIMENSIONAL MASS------- S/(B/2)**2=',F8.5, &
        &   /15X,'HEAVE RESTORING FORCE COEFF--AW/(B/2)=',F8.5, &
        &   /15X,'CENTER OF GRAVITY----------------OG/D=',F8.5, &
        &   /15X,'GYRATIONAL RADIUS-----------KZZ/(B/2)=',F8.5, &
        &   /15X,'METACENTRIC HEIGHT-----------GM/(B/2)=',F8.5/)
610 format(/15X,'***** CHECK OF ORDINATES *****' &
        &   /8X,'J',6X,'XQ',8X,'YQ',10X,'XP',8X,'YP')
620 format(7X,I2,1X,2F10.5,2X,2F10.5)

End Subroutine

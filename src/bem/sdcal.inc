!! ---------------------------------------------------------------------
!! File : sdcal.inc
!! Description: Free-surface (wave) part of the Green function,
!!              integrated over each panel for one collocation point.
!!                2 pi G = ln r - ln r1 - 2 GF(Z),  Z = K(y+eta) + iK|x-xi|
!!                GF  = Re[ exp(-Z) E1(-Z) ] - i pi exp(-Z)
!!              The integral along a straight panel is a primitive
!!              evaluated at both nodes (difference node j+1 - node j).
!!                zs(j) : contribution to the source matrix S
!!                zd(j) : contribution to the dipole matrix D
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine SDCAL( body, xpi, ypi, ak, zs, zd )
    Use modCom, only : pi
    Use modMathPack, only : EZE1Z
    Use modGeometry, only : typLewisSection
    Implicit None
    Type(typLewisSection), intent(in) :: body
    Real(8), intent(in)     :: xpi, ypi, ak
    Complex(8), intent(out) :: zs(body%nb), zd(body%nb)
    !!... Local variables
    Integer    :: j
    Real(8)    :: xx, yy, sgnX, xe, ye, ec, es
    Real(8)    :: rfl1, rft1, rfl2, rft2
    Real(8)    :: dx, dy, d, cDel, sDel, sub
    Complex(8) :: z0, zi, zeta, zfc1, zfs1, zfc2, zfs2, zSub

    Associate( nb => body%nb, xq => body%xq, yq => body%yq )

    z0 = (0.0d0, 0.0d0)
    zi = (0.0d0, 1.0d0)
    do j = 1, nb
        zs(j) = z0
        zd(j) = z0
    end do

    !!... First node of the body
    xx = xpi - xq(1)
    yy = ypi + yq(1)
    sgnX = sign(1.0d0, xx)
    if ( abs(xx) < 1.0d-10 ) sgnX = 0.0d0
    xe = -ak * yy
    ye = -ak * abs(xx)
    zeta = cmplx(xe, ye, kind = 8)
    Call EZE1Z( xe, ye, ec, es )
    rfl1 = 0.5d0 * log(xx**2 + yy**2)
    rft1 = atan2(yy, xx)
    zfc1 = ec - pi * exp(zeta) * zi
    zfs1 = (es - pi * exp(zeta)) * sgnX

    loopPanel: do j = 1, nb

        !!... Node j+1 (end of panel j)
        xx = xpi - xq(j + 1)
        yy = ypi + yq(j + 1)
        sgnX = sign(1.0d0, xx)
        if ( abs(xx) < 1.0d-10 ) sgnX = 0.0d0
        xe = -ak * yy
        ye = -ak * abs(xx)
        zeta = cmplx(xe, ye, kind = 8)
        Call EZE1Z( xe, ye, ec, es )
        rfl2 = 0.5d0 * log(xx**2 + yy**2)
        rft2 = atan2(yy, xx)
        zfc2 = ec - pi * exp(zeta) * zi
        zfs2 = (es - pi * exp(zeta)) * sgnX

        !!... Panel direction
        dx = xq(j + 1) - xq(j)
        dy = yq(j + 1) - yq(j)
        d  = sqrt(dx * dx + dy * dy)
        cDel = dx / d
        sDel = dy / d

        !!... Primitive evaluated between the two nodes
        sub  = sDel * (rfl2 - rfl1) + cDel * (rft2 - rft1)
        zSub = sDel * (zfc2 - zfc1) - cDel * (zfs2 - zfs1)
        zs(j) = zs(j) + 2.0d0 / ak * (sub + zSub)
        zd(j) = zd(j) - 2.0d0 * (zfs2 - zfs1)

        !!... Node j+1 becomes node j of the next panel
        rfl1 = rfl2
        rft1 = rft2
        zfc1 = zfc2
        zfs1 = zfs2
    end do loopPanel

    End Associate

End Subroutine

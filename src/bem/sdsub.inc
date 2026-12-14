!! ---------------------------------------------------------------------
!! File : sdsub.inc
!! Description: Rankine part of the Green function (source + image source
!!              mirrored about the free surface), integrated analytically
!!              over each panel for one collocation point (xpi, ypi).
!!                ss(j) : integral of  ln r - ln r1          (source)
!!                dd(j) : integral of  d/dn ( ln r - ln r1 )  (dipole)
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine SDSUB( body, xpi, ypi, ss, dd )
    Use modGeometry, only : typLewisSection
    Implicit None
    Type(typLewisSection), intent(in) :: body
    Real(8), intent(in)  :: xpi, ypi
    Real(8), intent(out) :: ss(body%nb), dd(body%nb)
    !!... Local variables
    Integer :: j, l
    Real(8) :: swa, dwa, dx, dy, d, cDel, sDel
    Real(8) :: xa, xb, ya, yb, sl, subA, subB, coef, absC
    Real(8) :: wa1, wa2, wa3

    Associate( nb => body%nb, xq => body%xq, yq => body%yq )

    loopPanel: do j = 1, nb
        swa = 0.0d0
        dwa = 0.0d0

        !!... Field point on the free surface : source and image cancel
        if ( abs(ypi) >= 1.0d-8 ) then

            dx = xq(j + 1) - xq(j)
            dy = yq(j + 1) - yq(j)
            d  = sqrt(dx * dx + dy * dy)
            cDel = dx / d
            sDel = dy / d
            xa = xpi - xq(j)
            xb = xpi - xq(j + 1)

            !!... l = 1 : source (sl = +1),  l = 2 : image source (sl = -1)
            sl = -1.0d0
            loopImage: do l = 1, 2
                sl = -sl
                ya = sl * ypi - yq(j)
                yb = sl * ypi - yq(j + 1)
                subA = xa * cDel + ya * sDel
                subB = xb * cDel + yb * sDel
                coef = xa * sDel - ya * cDel
                absC = abs(coef)
                wa1 = 0.5d0 * (subB * log(xb * xb + yb * yb) - subA * log(xa * xa + ya * ya))
                if ( absC < 1.0d-10 ) then
                    wa2 = 0.0d0
                    wa3 = 0.0d0
                else
                    wa2 = absC * (atan(subB / absC) - atan(subA / absC))
                    wa3 = wa2 / coef
                end if
                swa = swa - (wa1 + wa2) * sl
                dwa = dwa + wa3 * sl
            end do loopImage

        end if

        ss(j) = swa
        dd(j) = dwa
    end do loopPanel

    End Associate

End Subroutine

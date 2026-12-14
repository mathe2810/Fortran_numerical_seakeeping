!! ---------------------------------------------------------------------
!! File : lewisSection.inc
!! Description: Class functions of typLewisSection. Builds the body
!!              section (Lewis form, two half sections with their own
!!              area coefficient), the panels, the generalized normal
!!              vector (n_x, n_y, x n_y - y n_x), the extra points on the
!!              waterline and the hydrostatics (mass, heave restoring
!!              coefficient, metacentric height).
!!              All lengths are nondimensionalized by B/2, y downward.
!! Author : Y. T. CHEN, 1990 (subroutine OFFSET)
!! Modified by : M. LEON, 2026 (free form, class)
!! ---------------------------------------------------------------------
Subroutine Init_typLewisSection( this, nb, nt, h0, sig1, sig2, ogd, kzzb, iPrint )
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    Integer, intent(in) :: nb, nt, iPrint
    Real(8), intent(in) :: h0, sig1, sig2, ogd, kzzb

    Call this%Destroy()

    !!... Set Class data
    this%nb   = nb
    this%nt   = nt
    this%h0   = h0
    this%sig1 = sig1
    this%sig2 = sig2
    this%ogd  = ogd
    this%kzzb = kzzb

    !!... Allocation (xp, yp also hold the extra points ; at least nb + 1 for the print)
    allocate( this%xq(nb + 1), this%yq(nb + 1), this%vn(3, nb) )
    allocate( this%xp(max(nt, nb + 1)), this%yp(max(nt, nb + 1)) )
    this%xp = 0.0d0
    this%yp = 0.0d0

    Call this%SetNodes()
    Call this%SetPanels()
    Call this%SetExtraPoints()
    Call this%SetHydrostatics()
    Call this%Print( iPrint )

End Subroutine

Subroutine Destroy_typLewisSection( this )
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    if ( allocated(this%xq) ) deallocate( this%xq, this%yq, this%xp, this%yp, this%vn )
    this%nb = 0
    this%nt = 0
End Subroutine

!! ---------------------------------------------------------------------
!!... Nodes of the contour : Lewis form, right half then left half
!!    (written in Offset.dat)
!! ---------------------------------------------------------------------
Subroutine SetNodes_typLewisSection( this )
    Use modCom, only : pi, pi05
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    !!... Local variables
    Integer :: j, iOff
    Real(8) :: dth, sigma, rSub, amd, a1, a3, amb, th

    Associate( nb => this%nb, h0 => this%h0, xq => this%xq, yq => this%yq )

    dth = pi / dble(nb)

    !!... Right half section (Lewis form coefficients from H0 and sigma)
    sigma = this%sig1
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
    sigma = this%sig2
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

    open(newunit = iOff, file = "Offset.dat", status = "replace")
    do j = 1, nb + 1
        write(iOff, "(i5,99(1pe15.6))") j, xq(j), yq(j)
    end do
    close(iOff)

    End Associate

End Subroutine

!! ---------------------------------------------------------------------
!!... Collocation points (middle of the panels) and generalized normal
!! ---------------------------------------------------------------------
Subroutine SetPanels_typLewisSection( this )
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    !!... Local variables
    Integer :: i
    Real(8) :: dx, dy, d

    Associate( xq => this%xq, yq => this%yq, xp => this%xp, yp => this%yp, vn => this%vn )

    do i = 1, this%nb
        xp(i) = (xq(i + 1) + xq(i)) / 2.0d0
        yp(i) = (yq(i + 1) + yq(i)) / 2.0d0
        dx = xq(i + 1) - xq(i)
        dy = yq(i + 1) - yq(i)
        d  = sqrt(dx * dx + dy * dy)
        vn(1, i) =  dy / d
        vn(2, i) = -dx / d
        vn(3, i) = xp(i) * vn(2, i) - yp(i) * vn(1, i)
    end do

    End Associate

End Subroutine

!! ---------------------------------------------------------------------
!!... Extra points on the waterline, inside the body
!!    (against the irregular frequencies)
!! ---------------------------------------------------------------------
Subroutine SetExtraPoints_typLewisSection( this )
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    !!... Local variables
    Integer :: i, ii, iad
    Real(8) :: ds

    Associate( nb => this%nb, xq => this%xq, xp => this%xp, yp => this%yp )

    iad = this%nt - nb
    if ( iad /= 0 ) then
        ds = (xq(1) - xq(nb + 1)) / dble(iad + 1)
        do i = 1, iad
            ii = nb + i
            xp(ii) = xq(nb + 1) + ds * dble(i)
            yp(ii) = 0.0d0
        end do
    end if

    End Associate

End Subroutine

!! ---------------------------------------------------------------------
!!... Hydrostatics : mass, heave restoring coefficient, OG, kzz, GM
!! ---------------------------------------------------------------------
Subroutine SetHydrostatics_typLewisSection( this )
    Implicit None
    Class(typLewisSection), intent(inout) :: this
    !!... Local variables
    Integer :: j
    Real(8) :: s1, s2, s3, sumMoment, obm

    Associate( nb => this%nb, xq => this%xq, yq => this%yq )

    this%cMas = (this%sig1 + this%sig2) / this%h0
    this%c22  = (xq(1) - xq(nb + 1)) / xq(1)
    this%og   = this%ogd / this%h0
    this%kzz  = this%kzzb
    sumMoment = 0.0d0
    do j = 1, nb
        s1 = yq(j + 1) - yq(j)
        s2 = xq(j    ) * (2.0d0 * yq(j    ) + yq(j + 1))
        s3 = xq(j + 1) * (2.0d0 * yq(j + 1) + yq(j    ))
        sumMoment = sumMoment + s1 * (s2 + s3)
    end do
    obm = sumMoment / 6.0d0
    this%gm = (2.0d0 / 3.0d0 - obm) / this%cMas + this%og

    End Associate

End Subroutine

!! ---------------------------------------------------------------------
!!... Print the hydrostatics, and the ordinates if iPrint /= 0
!! ---------------------------------------------------------------------
Subroutine Print_typLewisSection( this, iPrint )
    Implicit None
    Class(typLewisSection), intent(in) :: this
    Integer, intent(in) :: iPrint
    !!... Local variables
    Integer :: j

    write(6, 600) this%cMas, this%c22, this%ogd, this%kzz, this%gm
    if ( iPrint == 0 ) return
    write(6, 610)
    do j = 1, this%nb + 1
        write(6, 620) j, this%xq(j), this%yq(j), this%xp(j), this%yp(j)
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

!! ---------------------------------------------------------------------
!! File : force.inc
!! Description: Hydrodynamic forces from the pressure integration on the
!!              body surface :
!!                zab(i,j) = - int phi_j n_i ds  ->  A = Re (added mass)
!!                                                  B = -Im (damping)
!!                zexf(i)  =   int phi_S n_i ds  ->  wave exciting force
!!              Checks : damping from the energy radiated to infinity
!!              (Kochin functions) and Haskind-Newman relation.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, method of typSeakeeping)
!! ---------------------------------------------------------------------
Subroutine Force_typSeakeeping( this, body, bem, ak, iPrint )
    Use modCom, only : pi
    Use modGeometry, only : typLewisSection
    Use modBEM, only : typBEM2D
    Implicit None
    Class(typSeakeeping), intent(inout) :: this
    Type(typLewisSection), intent(in) :: body
    Type(typBEM2D), intent(in)        :: bem
    Integer, intent(in) :: iPrint
    Real(8), intent(in) :: ak
    !!... Local variables
    Integer    :: i, j, k
    Real(8)    :: a(3, 3), b(3, 3), be(3, 3), eAmp(3), ePha(3)
    Real(8)    :: dx, dy, d, c1, c2, chk
    Complex(8) :: z0, zi

    Associate( xq => body%xq, yq => body%yq, vn => body%vn, &
        &      zfi => bem%zfi, zha => bem%zha, zhb => bem%zhb, &
        &      zab => this%zab, zexf => this%zexf, iDif => this%iDif, iRad => this%iRad )

    z0 = (0.0d0, 0.0d0)
    zi = (0.0d0, 1.0d0)
    do i = 1, 3
        do j = 1, 3
            zab(i, j) = z0
        end do
        zexf(i) = z0
    end do

    !!... Pressure integration over the panels
    loopPanel: do k = 1, body%nb
        dx = xq(k + 1) - xq(k)
        dy = yq(k + 1) - yq(k)
        d  = sqrt(dx * dx + dy * dy)
        do i = 1, 3
            do j = 1, 3
                zab(i, j) = zab(i, j) - zfi(j, k) * vn(i, k) * d
            end do
            zexf(i) = zexf(i) + zfi(4, k) * vn(i, k) * d
        end do
    end do loopPanel

    !!... Added mass, damping, damping from energy, exciting force amplitude/phase
    do i = 1, 3
        do j = 1, 3
            a (i, j) =  real(zab(i, j))
            b (i, j) = -aimag(zab(i, j))
            be(i, j) = real( 0.5d0 * (zha(i) * conjg(zha(j)) + zhb(i) * conjg(zhb(j))) )
        end do
        eAmp(i) = abs(zexf(i))
        ePha(i) = atan2(aimag(zexf(i)), real(zexf(i))) * 180.0d0 / pi
    end do

    write(iDif, 650) ak, (eAmp(i), i = 1, 3), (ePha(i), i = 1, 3)
    write(iRad, 650) ak
    do i = 1, 3
        write(iRad, 650) (a(i, j), j = 1, 3)
    end do
    do i = 1, 3
        write(iRad, 650) (b(i, j), j = 1, 3)
    end do

    if ( iPrint == 0 ) return
    write(6, 600) body%nb, ak
    do i = 1, 3
        c1  = b (i, i)
        c2  = be(i, i)
        chk = abs(c1 - c2) / abs(c1 + c2) * 200.0d0
        write(6, 610) i, i, a(i, i), b(i, i), be(i, i), chk
    end do
    write(6, 615)
    do i = 1, 3
        do j = 1, 3
            if ( i == j ) cycle
            write(6, 610) i, j, a(i, j), b(i, j), be(i, j)
        end do
    end do
    write(6, 630)
    do i = 1, 3
        write(6, 640) i, zexf(i), zha(i), eAmp(i), ePha(i)
    end do

600 format(//5X,'++++++++ ADDED-MASS & DAMPING COEFF. ( ', &
        &    'NB=',I3,', K*B/2=',F8.4,' )  +++++++',//10X, &
        &    'I  J',8X,'ADDED-MASS',6X,'DAMPING',9X, &
        &    'ENERGY',8X,'ERROR(%)')
610 format(8X,'(',I2,',',I2,')',3X,E13.4,3(2X,E13.4))
615 format(' ')
630 format(//5X,'+++++ WAVE EXCITING FORCE +++++', &
        &  //17X,'PRESSURE INTEGRAL',13X,'HASKIND-NEWMAN',/9X,'J', &
        &   2(7X,'REAL',9X,'IMAG',4X),7X,'AMP',5X,'PHASE(DEG)')
640 format(8X,I2,2E13.4,2X,2E13.4,3X,E11.4,2X,F9.3)
650 format(99(1pe15.6))

    End Associate

End Subroutine

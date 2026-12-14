!! ---------------------------------------------------------------------
!! File : solve.inc
!! Description: Assembles and solves the discretized boundary integral
!!              equation for the 4 problems at once :
!!                ( C delta_ij + D_ij ) phi_j = S_ij (dphi/dn)_j
!!              m = 1, 2, 3 : radiation (sway, heave, roll), dphi/dn = n_m
!!              m = 4       : scattering potential (incident + diffraction)
!!              NT >= NB rows (extra points on the waterline against
!!              irregular frequencies) -> least squares (normal equations).
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form, method of typBEM2D)
!! ---------------------------------------------------------------------
Subroutine Solve_typBEM2D( this, body, ak )
    Use modCom, only : pi, pi2
    Use modMathPack, only : ZSweep
    Use modGeometry, only : typLewisSection
    Implicit None
    Class(typBEM2D), intent(inout)    :: this
    Type(typLewisSection), intent(in) :: body
    Real(8), intent(in) :: ak
    !!... Dimensions
    Integer, parameter :: NEQ = 4
    Real(8), parameter :: SML = 1.0d-14
    !!... Local variables
    Integer    :: i, j, k, m
    Complex(8), allocatable :: zsa(:, :), zsb(:, :), zaa(:, :), zbb(:, :)
    Complex(8), allocatable :: zs(:), zd(:)
    Real(8), allocatable    :: ss(:), dd(:)
    Complex(8) :: z0, zi

    Associate( nb => body%nb, nt => body%nt, xp => body%xp, yp => body%yp, vn => body%vn, &
        &      zfi => this%zfi )

    !!... Allocation (local arrays are deallocated automatically at the end,
    !!    zfi is allocated in Init)
    allocate( zsa(nt, nb), zsb(nt, NEQ), zaa(nb, nb), zbb(nb, NEQ) )
    allocate( zs(nb), zd(nb), ss(nb), dd(nb) )

    z0 = (0.0d0, 0.0d0)
    zi = (0.0d0, 1.0d0)
    do i = 1, nb
        do j = 1, nb
            zaa(i, j) = z0
        end do
        do m = 1, NEQ
            zbb(i, m) = z0
        end do
    end do

    !!... C(P) = 1/2 on the body (x 2 pi = pi), 0 for the extra points
    do i = 1, nt
        do j = 1, nb
            zsa(i, j) = z0
        end do
        do m = 1, NEQ
            zsb(i, m) = z0
        end do
        if ( i <= nb ) zsa(i, i) = cmplx(pi, 0.0d0, kind = 8)
    end do

    !!... Influence coefficients for each collocation point
    loopCollocation: do i = 1, nt
        Call SDSUB( body, xp(i), yp(i), ss, dd )
        Call SDCAL( body, xp(i), yp(i), ak, zs, zd )

        do j = 1, nb
            zsa(i, j) = zsa(i, j) + dd(j) + zd(j)
        end do

        !!... Radiation : dphi/dn = n_m
        do m = 1, 3
            do j = 1, nb
                zsb(i, m) = zsb(i, m) + (ss(j) + zs(j)) * vn(m, j)
            end do
        end do

        !!... Scattering : right-hand side = 2 pi * incident wave potential
        zsb(i, 4) = pi2 * exp(-ak * (yp(i) - zi * xp(i)))
    end do loopCollocation

    !!... Normal equations : zaa = zsa^T zsa,  zbb = zsa^T zsb
    do i = 1, nb
        do j = 1, nb
            do k = 1, nt
                zaa(i, j) = zaa(i, j) + zsa(k, i) * zsa(k, j)
            end do
        end do
        do m = 1, NEQ
            do k = 1, nt
                zbb(i, m) = zbb(i, m) + zsa(k, i) * zsb(k, m)
            end do
        end do
    end do

    Call ZSWEEP( nb, nb, zaa, zbb, NEQ, SML )
    if ( abs(zaa(1, 1)) < SML ) write(6, 600)
600 format(//10X,'*** ERROR: ZSWEEP IN SUBROUTINE (SOLVE)', &
        &    ' WAS ABNORMALLY DONE.',/23X,'PLEASE CHECK!'///)

    !!... Potentials on the panels
    do m = 1, NEQ
        do i = 1, nb
            zfi(m, i) = zbb(i, m)
        end do
    end do

    End Associate

End Subroutine

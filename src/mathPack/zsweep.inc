!! ---------------------------------------------------------------------
!! File : zsweep.inc
!! Description: Complex linear solver, Gauss-Jordan elimination with
!!              partial pivoting and several right-hand sides.
!!              On exit zb contains the solution and za(1,1) is used as
!!              a status flag : 1 if success, |pivot| (< eps) if singular.
!! Author : Y. T. CHEN, 1990
!! Modified by : M. LEON, 2026 (free form)
!! ---------------------------------------------------------------------
Subroutine ZSweep( nDim, n, za, zb, nEq, eps )
    Implicit None
    Integer, intent(in)       :: nDim, n, nEq
    Complex(8), intent(inout) :: za(nDim, nDim), zb(nDim, nEq)
    Real(8), intent(in)       :: eps
    !!... Local variables
    Integer    :: i, j, k, ip
    Real(8)    :: p
    Complex(8) :: zw

    ip = 0
    loopPivot: do k = 1, n

        !!... Search the largest element in column k (partial pivoting)
        p = 0.0d0
        do i = k, n
            if ( p >= abs( za(i, k) ) ) cycle
            p  = abs( za(i, k) )
            ip = i
        end do

        !!... Singular matrix
        if ( p <= eps ) then
            za(1, 1) = cmplx( abs(p), 0.0d0, kind = 8 )
            return
        end if

        !!... Swap rows k and ip
        if ( ip /= k ) then
            do j = k, n
                zw        = za(k, j)
                za(k, j)  = za(ip, j)
                za(ip, j) = zw
            end do
            do j = 1, nEq
                zw        = zb(k, j)
                zb(k, j)  = zb(ip, j)
                zb(ip, j) = zw
            end do
        end if

        !!... Normalize row k
        if ( k /= n ) then
            do j = k + 1, n
                za(k, j) = za(k, j) / za(k, k)
            end do
        end if
        do j = 1, nEq
            zb(k, j) = zb(k, j) / za(k, k)
        end do

        !!... Eliminate column k in all the other rows (Jordan)
        loopRow: do i = 1, n
            if ( i == k ) cycle loopRow
            if ( k /= n ) then
                do j = k + 1, n
                    za(i, j) = za(i, j) - za(i, k) * za(k, j)
                end do
            end if
            do j = 1, nEq
                zb(i, j) = zb(i, j) - za(i, k) * zb(k, j)
            end do
        end do loopRow

    end do loopPivot

    za(1, 1) = ( 1.0d0, 0.0d0 )

End Subroutine

!! ---------------------------------------------------------------------
!! File : modGeometry.F90
!! Description: Body geometry and hydrostatics
!!              (replaces COMMON /ELM/, /VN2/ and /MDT/)
!!                xq, yq : nodes of the body contour (nb + 1)
!!                xp, yp : collocation points (nb panels + extra points)
!!                vn     : generalized normal vector (n_x, n_y, x n_y - y n_x)
!!                cMas, c22, og, kzz, gm : mass, heave restoring
!!                coefficient, OG, gyration radius, metacentric height
!!              All lengths nondimensionalized by B/2, y downward.
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modGeometry
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

    !!... Maximum dimensions (nb <= NP, nt <= MX)
    Integer, parameter :: MX = 105, NP = 100, NQ = 101

    !!... Panels
    Real(8) :: xp(MX), yp(MX), xq(NQ), yq(NQ)
    Real(8) :: vn(3, NP)

    !!... Hydrostatics
    Real(8) :: cMas, c22, og, kzz, gm

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Lewis form section, panels, normal vectors and hydrostatics
#include "offset.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

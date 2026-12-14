!! ---------------------------------------------------------------------
!! File : modBEM.F90
!! Description: Boundary element method for the 2-D radiation and
!!              diffraction problems (replaces COMMON /FAI/ and /KCH/)
!!                zfi(m, j)  : potential of problem m on panel j
!!                             m = 1, 2, 3 radiation (sway, heave, roll)
!!                             m = 4 scattering (incident + diffraction)
!!                zha, zhb   : Kochin functions H+ and H-
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modBEM
!! ---------------------------------------------------------------------
    Use modGeometry, only : NP
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

    !!... Potentials on the panels
    Complex(8) :: zfi(4, NP)

    !!... Kochin functions
    Complex(8) :: zha(4), zhb(4)

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Rankine source + image part of the Green function
#include "sdsub.inc"

!!... Free-surface wave part of the Green function
#include "sdcal.inc"

!!... Assembly and solution of the boundary integral equation
#include "solve.inc"

!!... Kochin functions (far field)
#include "kochin.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

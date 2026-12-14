!! ---------------------------------------------------------------------
!! File : modBEM.F90
!! Description: Boundary element method for the 2-D radiation and
!!              diffraction problems
!!                SDSUB, SDCAL : panel integrals of the Green function
!!                typBEM2D     : solver (potentials, Kochin functions)
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modBEM
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

!!... Class data: BEM solver
#include "bem2d/bem2d.typ"

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Rankine source + image part of the Green function
#include "sdsub.inc"

!!... Free-surface wave part of the Green function
#include "sdcal.inc"

!!... Class functions: BEM solver
#include "bem2d/bem2d.inc"

!!... Assembly and solution of the boundary integral equation
#include "bem2d/solve.inc"

!!... Kochin functions (far field)
#include "bem2d/kochin.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

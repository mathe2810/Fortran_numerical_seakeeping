!! ---------------------------------------------------------------------
!! File : modHydro.F90
!! Description: Hydrodynamic forces, motions and transmission/reflection
!!              coefficients (replaces COMMON /FCE/, /MTN/ and /FILEOUT/)
!!                zab   : complex hydrodynamic coefficients (A - iB)
!!                zexf  : wave exciting forces
!!                zMtnO : complex motions about O (waterline)
!!                iRao, iDif, iRad : units of the result files
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modHydro
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

    !!... Forces
    Complex(8) :: zab(3, 3), zexf(3)

    !!... Motions about O
    Complex(8) :: zMtnO(3)

    !!... Output files
    Integer :: iRao, iDif, iRad

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Added mass, damping and wave exciting forces
#include "force.inc"

!!... Equation of motion and RAO
#include "motion.inc"

!!... Transmission and reflection coefficients
#include "trcoef.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

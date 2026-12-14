!! ---------------------------------------------------------------------
!! File : modHydro.F90
!! Description: Hydrodynamic forces, motions and transmission/reflection
!!              coefficients
!!                typSeakeeping : results of one wave number and the
!!                                result files
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modHydro
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

!!... Class data: seakeeping results
#include "seakeeping/seakeeping.typ"

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Class functions: seakeeping results
#include "seakeeping/seakeeping.inc"

!!... Added mass, damping and wave exciting forces
#include "seakeeping/force.inc"

!!... Equation of motion and RAO
#include "seakeeping/motion.inc"

!!... Transmission and reflection coefficients
#include "seakeeping/trcoef.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

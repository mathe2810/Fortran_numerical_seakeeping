!! ---------------------------------------------------------------------
!! File : modMathPack.F90
!! Description: Mathematical routines used by the BEM solver
!!                - ZSweep : complex linear solver (Gauss-Jordan)
!!                - EZE1Z  : exp(z) E1(z), exponential integral function
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modMathPack
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Complex linear solver
#include "zsweep.inc"

!!... Exponential integral function
#include "eze1z.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

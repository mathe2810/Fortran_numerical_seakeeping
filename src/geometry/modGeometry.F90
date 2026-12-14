!! ---------------------------------------------------------------------
!! File : modGeometry.F90
!! Description: Body geometry and hydrostatics
!!                typLewisSection : section of Lewis form, its panels,
!!                                  normal vectors and hydrostatics
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Module modGeometry
!! ---------------------------------------------------------------------
Implicit None
!! ---------------------------------------------------------------------

!!... Class data: Lewis form section
#include "lewisSection/lewisSection.typ"

!! ---------------------------------------------------------------------
Contains
!! ---------------------------------------------------------------------

!!... Class functions: Lewis form section
#include "lewisSection/lewisSection.inc"

!! ---------------------------------------------------------------------
End Module
!! ---------------------------------------------------------------------

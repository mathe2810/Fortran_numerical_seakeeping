!! ---------------------------------------------------------------------
!! File : bem2d.typ
!! Description: Class data of the 2-D boundary element solver.
!!              Results of one wave number :
!!                zfi(m, j) : potential of problem m on panel j
!!                            m = 1, 2, 3 radiation (sway, heave, roll)
!!                            m = 4 scattering (incident + diffraction)
!!                zha, zhb  : Kochin functions H+ and H-
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Type :: typBEM2D

    !!... Number of panels of the body
    Integer :: nb = 0

    !!... Potentials on the panels (4, nb)
    Complex(8), allocatable :: zfi(:, :)

    !!... Kochin functions
    Complex(8) :: zha(4), zhb(4)

Contains

    !!... Initialize from a body section
    Procedure :: Init => Init_typBEM2D

    !!... Destroyer
    Procedure :: Destroy => Destroy_typBEM2D

    !!... Assemble and solve the boundary integral equation
    Procedure :: Solve => Solve_typBEM2D

    !!... Kochin functions (far field)
    Procedure :: Kochin => Kochin_typBEM2D

End Type

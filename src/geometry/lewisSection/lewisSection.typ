!! ---------------------------------------------------------------------
!! File : lewisSection.typ
!! Description: Class data of a 2-D body section of Lewis form
!!              (two half sections, each with its own area coefficient).
!!              All lengths nondimensionalized by B/2, y downward.
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Type :: typLewisSection

    !!... Inputs
    Integer :: nb = 0            !! number of panels over the whole body
    Integer :: nt = 0            !! nb + extra points on the waterline
    Real(8) :: h0                !! half-beam to draft ratio B/2/D
    Real(8) :: sig1, sig2        !! sectional area ratio right / left
    Real(8) :: ogd               !! OG/D
    Real(8) :: kzzb              !! kzz/(B/2)

    !!... Panels
    Real(8), allocatable :: xq(:), yq(:)     !! nodes of the contour (nb + 1)
    Real(8), allocatable :: xp(:), yp(:)     !! collocation points (nt)
    Real(8), allocatable :: vn(:, :)         !! (n_x, n_y, x n_y - y n_x)

    !!... Hydrostatics
    Real(8) :: cMas              !! mass S/(B/2)**2
    Real(8) :: c22               !! heave restoring coefficient AW/(B/2)
    Real(8) :: og                !! OG/(B/2)
    Real(8) :: kzz               !! gyration radius kzz/(B/2)
    Real(8) :: gm                !! metacentric height GM/(B/2)

Contains

    !!... Initialize : section, panels and hydrostatics
    Procedure :: Init => Init_typLewisSection

    !!... Destroyer
    Procedure :: Destroy => Destroy_typLewisSection

    !!... Steps of the initialization
    Procedure, Private :: SetNodes        => SetNodes_typLewisSection
    Procedure, Private :: SetPanels       => SetPanels_typLewisSection
    Procedure, Private :: SetExtraPoints  => SetExtraPoints_typLewisSection
    Procedure, Private :: SetHydrostatics => SetHydrostatics_typLewisSection

    !!... Print
    Procedure :: Print => Print_typLewisSection

End Type

!! ---------------------------------------------------------------------
!! File : seakeeping.typ
!! Description: Class data of the seakeeping results of one wave number
!!                zab   : complex hydrodynamic coefficients (A - iB)
!!                zexf  : wave exciting forces
!!                zMtnO : complex motions about O (waterline)
!!              and of the result files (MotionRAO.dat, DiffForce.dat,
!!              RadiationForce.dat).
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Type :: typSeakeeping

    !!... Forces
    Complex(8) :: zab(3, 3), zexf(3)

    !!... Motions about O
    Complex(8) :: zMtnO(3)

    !!... Units of the result files (0 : not opened)
    Integer :: iRao = 0, iDif = 0, iRad = 0

Contains

    !!... Initialize : open the result files
    Procedure :: Init => Init_typSeakeeping

    !!... Destroyer : close the result files
    Procedure :: Destroy => Destroy_typSeakeeping

    !!... Added mass, damping and wave exciting forces
    Procedure :: Force => Force_typSeakeeping

    !!... Equation of motion and RAO
    Procedure :: Motion => Motion_typSeakeeping

    !!... Transmission and reflection coefficients
    Procedure :: TrCoef => TrCoef_typSeakeeping

End Type

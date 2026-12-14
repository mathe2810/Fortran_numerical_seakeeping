!! ---------------------------------------------------------------------
!! File : seakeeping.inc
!! Description: Constructor and destroyer of typSeakeeping
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Subroutine Init_typSeakeeping( this )
    Implicit None
    Class(typSeakeeping), intent(inout) :: this

    Call this%Destroy()

    this%zab   = (0.0d0, 0.0d0)
    this%zexf  = (0.0d0, 0.0d0)
    this%zMtnO = (0.0d0, 0.0d0)

    open(newunit = this%iRao, file = "MotionRAO.dat",      status = "replace")
    open(newunit = this%iDif, file = "DiffForce.dat",      status = "replace")
    open(newunit = this%iRad, file = "RadiationForce.dat", status = "replace")

End Subroutine

Subroutine Destroy_typSeakeeping( this )
    Implicit None
    Class(typSeakeeping), intent(inout) :: this
    if ( this%iRao /= 0 ) close(this%iRao)
    if ( this%iDif /= 0 ) close(this%iDif)
    if ( this%iRad /= 0 ) close(this%iRad)
    this%iRao = 0
    this%iDif = 0
    this%iRad = 0
End Subroutine

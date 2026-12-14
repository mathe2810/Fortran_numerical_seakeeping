!! ---------------------------------------------------------------------
!! File : bem2d.inc
!! Description: Constructor and destroyer of typBEM2D
!! Author : M. LEON, 2026
!! ---------------------------------------------------------------------
Subroutine Init_typBEM2D( this, body )
    Use modGeometry, only : typLewisSection
    Implicit None
    Class(typBEM2D), intent(inout)    :: this
    Type(typLewisSection), intent(in) :: body

    Call this%Destroy()

    this%nb = body%nb
    allocate( this%zfi(4, body%nb) )
    this%zfi = (0.0d0, 0.0d0)
    this%zha = (0.0d0, 0.0d0)
    this%zhb = (0.0d0, 0.0d0)

End Subroutine

Subroutine Destroy_typBEM2D( this )
    Implicit None
    Class(typBEM2D), intent(inout) :: this
    if ( allocated(this%zfi) ) deallocate( this%zfi )
    this%nb = 0
End Subroutine

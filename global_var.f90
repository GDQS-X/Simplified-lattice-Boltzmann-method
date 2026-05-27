module global_var
    
    implicit none
    
    real*8,parameter :: PI=acos(-1.d0)
!----------------------------------------------------------------
    real*8 :: Re,mu,Cs2,Cspeed,Uinf,deltat,tau_v
!----------------------------------------------------------------
    integer :: imax,jmax
    real*8,allocatable :: ex(:),ey(:)
    real*8,allocatable :: x(:),y(:)
!---------------------------------------------------------------- 
    real*8,allocatable :: W(:,:,:)

end module global_var
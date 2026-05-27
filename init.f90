subroutine init
    
    use global_var
    implicit none
    
    integer,parameter :: Dim=2
    integer :: i,j
    real*8 :: d0,u0,v0
    
    Re = 400.d0
    Uinf = 0.1d0

    Cspeed = sqrt(real(Dim)/3.d0)
    Cs2 = Cspeed*Cspeed/real(Dim)
    mu = Uinf/Re
    deltat = 1.d0/(imax-1)
    tau_v = 0.5d0 + mu/Cs2/deltat
    
    ex(0:8) = [0, 1, 0, -1, 0, 1, -1, -1, 1]
    ey(0:8) = [0, 0, 1, 0, -1, 1, 1, -1, -1]
    
    !open(104,file="flow2d.plt")
    !read(104,*)
    !read(104,*)
    !read(104,*)
    !read(104,*) ((tmp,i=1,imax),j=1,jmax)
    !read(104,*) ((tmp,i=1,imax),j=1,jmax)
    !read(104,*) ((W(i,j,1),i=1,imax-1),j=1,jmax-1)
    !read(104,*) ((W(i,j,2),i=1,imax-1),j=1,jmax-1)
    !read(104,*) ((W(i,j,3),i=1,imax-1),j=1,jmax-1)
    !close(104)
    !
    !do j = 1,jmax-1
    !    do i = 1,imax-1  
    !        W(i,j,2) = W(i,j,2)*W(i,j,1)*Uinf
    !        W(i,j,3) = W(i,j,3)*W(i,j,1)*Uinf
    !    end do
    !end do
    
    write(*,*) "Init from Zero..."
    d0 = 1.d0
    u0 = 0.d0
    v0 = 0.d0
    do j = 1,jmax
        do i = 1,imax        
            W(i,j,1) = d0
            W(i,j,2) = d0*u0      
            W(i,j,3) = d0*v0
        end do
    end do
    
    do i = 1,imax
        W(i,jmax,2) = Uinf*1.d0
    end do
    
    return
end subroutine init
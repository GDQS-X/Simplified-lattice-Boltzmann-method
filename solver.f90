subroutine solver
    
    use global_var
    implicit none
    
    integer :: i,j,m
    integer :: it,iter,step_show,step_save
    real*8 :: u0,u1,v0,v1,tt
    real*8 :: resU0,resU1,ResU
    real*8,allocatable :: W0(:,:,:)
    
    allocate(W0(1:imax,1:jmax,3))
    
    step_show = 200
    step_save = 5000
    
    open(103,file='Residual.dat')
    iter = 100000000!nint(1000.d0/dt)
    do it = 1,iter
        
        if(mod(it,step_show)==0)then
            do j = 1,jmax
                do i = 1,imax
                    do m = 1,3
                        W0(i,j,m) = W(i,j,m)
	                end do
                end do
            end do
        end if
!---------------------------------------------------------
        call D2Q9
        call wgrads
        
        if (mod(it,step_show)==0) then
            
            resU1 = 0.d0
            resU0 = 0.d0
            do j = 1,jmax
                do i = 1,imax
                    u0 = W0(i,j,2)/W0(i,j,1)
                    v0 = W0(i,j,3)/W0(i,j,1)
                    u1 = W(i,j,2)/W(i,j,1)
                    v1 = W(i,j,3)/W(i,j,1)
                    resU1 = resU1+abs(sqrt(u1*u1+v1*v1)-sqrt(u0*u0+v0*v0))
                    resU0 = resU0+sqrt(u1*u1+v1*v1)
                end do
            end do
            tt = real(it)*deltat
            ResU = log10(resU1/resU0)
            write(*,*) "---------------------------------------------------------"
            write(*,"(A,I8,4X,A,F10.5)") " Steps = ",it,"Time = ",tt
            write(*,"(A)") " Residuals = "
            write(*,"(A,F20.10)") " Res_U:",ResU
            write(103,"(I8,F10.5,F20.10)") it,tt,ResU
            
            if(ResU<-8.d0) then
                write(*,*) "Write final data file..."
                call output
                exit
            end if
        end if
            
        if (mod(it,step_save)==0) then
            write(*,*) "Write data file..."
            call output
        end if
        
    end do
    close(103)
        
    deallocate(W0)
    
    return
end subroutine solver
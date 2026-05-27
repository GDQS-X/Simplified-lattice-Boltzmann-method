subroutine wgrads

    use global_var
	implicit none
    
    call boundary_wall

	return
end subroutine wgrads
    
subroutine boundary_wall

    use global_var
    implicit none
    
    integer :: i,j
  
    !left boundary no-slip
    do j = 1,jmax
        W(1,j,1) = (4.0*W(2,j,1) - W(3,j,1)) / 3.0
        W(1,j,2) = 0.d0
        W(1,j,3) = 0.d0
    end do

    !bottom boundary no-slip
    do i = 1,imax
        W(i,1,1) = (4.0*W(i,2,1) - W(i,3,1)) / 3.0
        W(i,1,2) = 0.d0
        W(i,1,3) = 0.d0
    end do

    !right boundary no-slip
    do j = 1,jmax
        W(imax,j,1) = (4.0*W(imax-1,j,1) - W(imax-2,j,1)) / 3.0
        W(imax,j,2) = 0.d0
        W(imax,j,3) = 0.d0          
    end do
    
    !top boundary lid-driven
    do i = 1,imax
        W(i,jmax,1) = (4.0*W(i,jmax-1,1) - W(i,jmax-2,1)) / 3.0
        W(i,jmax,2) = Uinf * W(i,jmax,1)
        W(i,jmax,3) = 0.d0
    end do

    return
end subroutine boundary_wall
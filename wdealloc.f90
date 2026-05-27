subroutine wdealloc
    
    use global_var
    implicit none
    
    deallocate(x,y)
!-----------------------------------
    deallocate(ex,ey)
    deallocate(W)
    
    return
end subroutine wdealloc
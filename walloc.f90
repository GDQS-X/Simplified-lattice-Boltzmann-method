subroutine walloc
    
    use global_var
    implicit none
    
    allocate(ex(0:8),ey(0:8))
    allocate(W(1:imax,1:jmax,3))
    
    return
end subroutine walloc
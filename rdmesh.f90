subroutine rdmesh
    
    use global_var
    implicit none
    
    integer :: i,j,nnode
    
    nnode = 201
    
    imax = nnode
    jmax = nnode
    
    allocate(x(1:imax),y(1:jmax))
     
    x(1) = 0.d0
    y(1) = 0.d0
    do i = 2,imax
        x(i) = x(i-1)+1.d0/real(nnode-1)
    end do
    do j = 2,jmax
        y(j) = y(j-1)+1.d0/real(nnode-1)
    end do

    open(101,file='grid.dat')
    write(101,*) 'Variables="x","y"'
    write(101,*) 'zone i=',imax,'j=',jmax
    do j = 1,jmax
        do i = 1,imax
            write(101,"(2F20.10)") x(i),y(j)
        end do
    end do
    close(101)
    write(*,*) "mesh completed"
    
    return
end subroutine rdmesh
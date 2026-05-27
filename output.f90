subroutine output
    
    use global_var
    implicit none
    
    integer :: i,j
    
    open(104, file="flow2d.plt")
    write(104,*) 'VARIABLES = X, Y, D, U, V'
    write(104,*) 'ZONE I=', imax, ', J=', jmax, ', DATAPACKING=BLOCK'
    write(104,"(F20.10)") ((x(i), i=1, imax), j=1, jmax)
    write(104,"(F20.10)") ((y(j), i=1, imax), j=1, jmax)
    write(104,"(F20.10)") ((W(i,j,1), i=1, imax), j=1, jmax)
    write(104,"(F20.10)") ((W(i,j,2)/W(i,j,1)/Uinf, i=1, imax), j=1, jmax)
    write(104,"(F20.10)") ((W(i,j,3)/W(i,j,1)/Uinf, i=1, imax), j=1, jmax)
    close(104)
    
    open(527,file='U-Y.dat')
    write(527,*) 'Variables="U","Y"'
    do j = 1,jmax
        i = (imax - 1)/2 + 1
        write(527,"(2F20.10)") W(i,j,2)/W(i,j,1)/Uinf,y(j)
    end do
    close(527)
    
    open(528,file='X-V.dat')
    write(528,*) 'Variables="X","V"'
    do i = 1,imax
        j = (jmax - 1)/2 + 1
        write(528,"(2F20.10)") x(i),W(i,j,3)/W(i,j,1)/Uinf
    end do
    close(528)
    
    return
end subroutine output
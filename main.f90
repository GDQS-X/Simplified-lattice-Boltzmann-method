program main
    
    use global_var
    implicit none
    
    write(*,*) "Create the mesh..."
    call rdmesh
    call walloc
    call init
    write(*,*) "Initialization is completed!"
    
    call solver
    
    call wdealloc
    write(*,*) "END"
    
end program main
subroutine D2Q9
    use global_var
    implicit none
    integer :: i,j
    real*8 :: rho, u, v, usq, rho_star, rho_u_star, rho_v_star, sum_u, sum_v
    real*8, allocatable :: feq0(:,:,:), feq1(:,:,:)
    real*8, allocatable :: rho_mid(:,:), u_mid(:,:), v_mid(:,:)

    allocate(feq0(1:imax,1:jmax,0:8))
    allocate(feq1(1:imax,1:jmax,0:8))
    allocate(rho_mid(1:imax,1:jmax),u_mid(1:imax,1:jmax),v_mid(1:imax,1:jmax))
    
    ! Apply D2Q9 model
    do j = 1, jmax
        do i = 1, imax
            rho = W(i,j,1)
            u = W(i,j,2) / W(i,j,1)
            v = W(i,j,3) / W(i,j,1)
            usq = u*u + v*v ! u square
        
            ! Equilibrium density distribution function at time t-deltat
            feq0(i,j,0) = rho * (4.0/9.0) * (1.0 - 1.5*usq)
            feq0(i,j,1) = rho * (1.0/9.0) * (1.0 + 3.0*u + 4.5*u*u - 1.5*usq)
            feq0(i,j,2) = rho * (1.0/9.0) * (1.0 + 3.0*v + 4.5*v*v - 1.5*usq)
            feq0(i,j,3) = rho * (1.0/9.0) * (1.0 - 3.0*u + 4.5*u*u - 1.5*usq)
            feq0(i,j,4) = rho * (1.0/9.0) * (1.0 - 3.0*v + 4.5*v*v - 1.5*usq)
            feq0(i,j,5) = rho * (1.0/36.0) * (1.0 + 3.0*(u+v) + 4.5*(u+v)**2 - 1.5*usq)
            feq0(i,j,6) = rho * (1.0/36.0) * (1.0 + 3.0*(-u+v) + 4.5*(-u+v)**2 - 1.5*usq)
            feq0(i,j,7) = rho * (1.0/36.0) * (1.0 + 3.0*(-u-v) + 4.5*(-u-v)**2 - 1.5*usq)
            feq0(i,j,8) = rho * (1.0/36.0) * (1.0 + 3.0*(u-v) + 4.5*(u-v)**2 - 1.5*usq)
        end do
    end do
    ! Predictor step
    do j = 2,jmax-1
        do i = 2,imax-1
            rho_star = 0.d0
            rho_u_star = 0.d0
            rho_v_star = 0.d0
            ! Alpha = 0
            rho_star = rho_star + feq0(i, j, 0)
            rho_u_star = rho_u_star + ex(0) * feq0(i, j, 0)
            rho_v_star = rho_v_star + ey(0) * feq0(i, j, 0)
            ! Alpha = 1
            rho_star = rho_star + feq0(i-1, j, 1)
            rho_u_star = rho_u_star + ex(1) * feq0(i-1, j, 1)
            rho_v_star = rho_v_star + ey(1) * feq0(i-1, j, 1)
            ! Alpha = 2
            rho_star = rho_star + feq0(i, j-1, 2)
            rho_u_star = rho_u_star + ex(2) * feq0(i, j-1, 2)
            rho_v_star = rho_v_star + ey(2) * feq0(i, j-1, 2)
            ! Alpha = 3
            rho_star = rho_star + feq0(i+1, j, 3)
            rho_u_star = rho_u_star + ex(3) * feq0(i+1, j, 3)
            rho_v_star = rho_v_star + ey(3) * feq0(i+1, j, 3)
            ! Alpha = 4
            rho_star = rho_star + feq0(i, j+1, 4)
            rho_u_star = rho_u_star + ex(4) * feq0(i, j+1, 4)
            rho_v_star = rho_v_star + ey(4) * feq0(i, j+1, 4)
            ! Alpha = 5
            rho_star = rho_star + feq0(i-1, j-1, 5)
            rho_u_star = rho_u_star + ex(5) * feq0(i-1, j-1, 5)
            rho_v_star = rho_v_star + ey(5) * feq0(i-1, j-1, 5)
            ! Alpha = 6
            rho_star = rho_star + feq0(i+1, j-1, 6)
            rho_u_star = rho_u_star + ex(6) * feq0(i+1, j-1, 6)
            rho_v_star = rho_v_star + ey(6) * feq0(i+1, j-1, 6)
            ! Alpha = 7
            rho_star = rho_star + feq0(i+1, j+1, 7)
            rho_u_star = rho_u_star + ex(7) * feq0(i+1, j+1, 7)
            rho_v_star = rho_v_star + ey(7) * feq0(i+1, j+1, 7)
            ! Alpha = 8
            rho_star = rho_star + feq0(i-1, j+1, 8)
            rho_u_star = rho_u_star + ex(8) * feq0(i-1, j+1, 8)
            rho_v_star = rho_v_star + ey(8) * feq0(i-1, j+1, 8)

            rho_mid(i,j) = rho_star
            u_mid(i,j) = rho_u_star / rho_star
            v_mid(i,j) = rho_v_star / rho_star
        end do
    end do
    ! Determine boundary values of rho_mid, u_mid, and v_mid
    ! Left boundary (i=1)
    do j = 2,jmax-1
        rho_mid(1,j) = (4.d0*rho_mid(2,j)-rho_mid(3,j))/3.d0
        u_mid(1,j) = 0.0
        v_mid(1,j) = 0.0
    end do

    ! Right boundary (i=imax)
    do j = 2,jmax-1
        rho_mid(imax,j) = (4.d0*rho_mid(imax-1,j)-rho_mid(imax-2,j))/3.d0
        u_mid(imax,j) = 0.0
        v_mid(imax,j) = 0.0
    end do

    ! Bottom boundary (j=1)
    do i = 2,imax-1
        rho_mid(i,1) = (4.d0*rho_mid(i,2) - rho_mid(i,3))/3.d0
        u_mid(i,1) = 0.0
        v_mid(i,1) = 0.0
    end do

    ! Top boundary (j=jmax)  Lid-driven
    do i = 2, imax-1
        rho_mid(i,jmax) = (4.d0*rho_mid(i,jmax-1)-rho_mid(i,jmax-2))/3.d0
        u_mid(i,jmax) = Uinf
        v_mid(i,jmax) = 0.0
    end do

    ! Corner points
    rho_mid(1,1) = rho_mid(2,2)
    u_mid(1,1) = 0.0
    v_mid(1,1) = 0.0
    rho_mid(imax,1) = rho_mid(imax-1,2)
    u_mid(imax,1) = 0.0
    v_mid(imax,1) = 0.0
    rho_mid(1,jmax) = rho_mid(2,jmax-1)
    u_mid(1,jmax) = Uinf
    v_mid(1,jmax) = 0.0
    rho_mid(imax,jmax) = rho_mid(imax-1,jmax-1)
    u_mid(imax,jmax) = Uinf
    v_mid(imax,jmax) = 0.0
    
    !Apply D2Q9 model again
    do j = 1,jmax
        do i = 1,imax
            rho = rho_mid(i,j)
            u = u_mid(i,j)
            v = v_mid(i,j)
            usq = u*u + v*v ! u square
        
            ! Equilibrium density distribution function at time t by intermediate variables
            feq1(i,j,0) = rho * (4.0/9.0) * (1.0 - 1.5*usq)
            feq1(i,j,1) = rho * (1.0/9.0) * (1.0 + 3.0*u + 4.5*u*u - 1.5*usq)
            feq1(i,j,2) = rho * (1.0/9.0) * (1.0 + 3.0*v + 4.5*v*v - 1.5*usq)
            feq1(i,j,3) = rho * (1.0/9.0) * (1.0 - 3.0*u + 4.5*u*u - 1.5*usq)
            feq1(i,j,4) = rho * (1.0/9.0) * (1.0 - 3.0*v + 4.5*v*v - 1.5*usq)
            feq1(i,j,5) = rho * (1.0/36.0) * (1.0 + 3.0*(u+v) + 4.5*(u+v)**2 - 1.5*usq)
            feq1(i,j,6) = rho * (1.0/36.0) * (1.0 + 3.0*(-u+v) + 4.5*(-u+v)**2 - 1.5*usq)
            feq1(i,j,7) = rho * (1.0/36.0) * (1.0 + 3.0*(-u-v) + 4.5*(-u-v)**2 - 1.5*usq)
            feq1(i,j,8) = rho * (1.0/36.0) * (1.0 + 3.0*(u-v) + 4.5*(u-v)**2 - 1.5*usq)
        end do
    end do
    ! Corrector step
    do j = 2,jmax-1
        do i = 2,imax-1
            W(i,j,1) = rho_mid(i,j)
            sum_u = 0.d0
            sum_v = 0.d0
            ! Alpha = 0
            sum_u = sum_u + ex(0) * feq1(i,j,0)
            sum_v = sum_v + ey(0) * feq1(i,j,0)
            ! Alpha = 1
            sum_u = sum_u + ex(1) * feq1(i+1,j,1)
            sum_v = sum_v + ey(1) * feq1(i+1,j,1)
            ! Alpha = 2
            sum_u = sum_u + ex(2) * feq1(i,j+1,2)
            sum_v = sum_v + ey(2) * feq1(i,j+1,2)
            ! Alpha = 3
            sum_u = sum_u + ex(3) * feq1(i-1,j,3)
            sum_v = sum_v + ey(3) * feq1(i-1,j,3)
            ! Alpha = 4
            sum_u = sum_u + ex(4) * feq1(i,j-1,4)
            sum_v = sum_v + ey(4) * feq1(i,j-1,4)
            ! Alpha = 5
            sum_u = sum_u + ex(5) * feq1(i+1,j+1,5)
            sum_v = sum_v + ey(5) * feq1(i+1,j+1,5)
            ! Alpha = 6
            sum_u = sum_u + ex(6) * feq1(i-1,j+1,6)
            sum_v = sum_v + ey(6) * feq1(i-1,j+1,6)
            ! Alpha = 7
            sum_u = sum_u + ex(7) * feq1(i-1,j-1,7)
            sum_v = sum_v + ey(7) * feq1(i-1,j-1,7)
            ! Alpha = 8
            sum_u = sum_u + ex(8) * feq1(i+1,j-1,8)
            sum_v = sum_v + ey(8) * feq1(i+1,j-1,8)

            W(i,j,2) = rho_mid(i,j) * u_mid(i,j) + (tau_v-1.d0) * sum_u - (tau_v-1.d0) * W(i,j,2)
            W(i,j,3) = rho_mid(i,j) * v_mid(i,j) + (tau_v-1.d0) * sum_v - (tau_v-1.d0) * W(i,j,3)
        end do
    end do

    deallocate(feq0, feq1, rho_mid, u_mid, v_mid)

    return
end subroutine D2Q9
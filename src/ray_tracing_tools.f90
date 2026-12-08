module ray_tracing_tools
implicit none

contains

subroutine deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  use definitions
  implicit none
  real (kind=RPRE), intent(inout)            :: x0, z0
  real (kind=RPRE), intent(in)               :: dg1, dg2
  real (kind=RPRE), dimension(2), intent(in) :: xLim, zLim

  if (x0 <= xLim(1)) x0=xLim(1)+dg2
  if (x0 >= xLim(2)) x0=xLim(2)
  if (z0 <= zLim(1)) z0=zLim(1)+dg1
  if (z0 >= zLim(2)) z0=zLim(2)

end subroutine deflim_rt

subroutine deflim_rt_lim(x0, z0, xLim, zLim, dg1, dg2)
  ! Clamps a ray point to the model box for the velocity evaluation. The clamp is
  ! continuous (the previous version moved points beyond the far edges one grid
  ! cell inside, which made the traced rays discontinuous). Positions exactly on
  ! the far edges are valid for interp2d_bsplines_core.
  use definitions
  implicit none
  real (kind=RPRE), intent(inout)            :: x0, z0
  real (kind=RPRE), intent(in)               :: dg1, dg2
  real (kind=RPRE), dimension(2), intent(in) :: xLim, zLim

  x0 = min(max(x0, xLim(1)), xLim(2))
  z0 = min(max(z0, zLim(1)), zLim(2))

end subroutine deflim_rt_lim

subroutine ray_tracer_t(dt,tmax,r0,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt,tray,dray,nt,flag_t)
  use definitions
  implicit none
  integer, intent(in)                            :: nz, nx
  integer, intent(in)                            :: nt, flag_t
  real (kind=RPRE), intent(in)                   :: dt, tmax, dg1, dg2
  real (kind=RPRE), dimension(2), intent(in)     :: xLim, zLim
  real (kind=RPRE), dimension(4), intent(in)     :: r0
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(4), intent(out)    :: dray
  real (kind=RPRE), intent(out)                  :: tray
  real (kind=RPRE), dimension(nt,4), intent(out) :: rt

  real (kind=RPRE), dimension(4) :: rtnow, rtold
  real (kind=RPRE) :: xt, zt, dt_last
  real (kind=RPRE) :: v, vx, vz, vxx, vzz, vxz
  integer          :: ii

  tray = 0.0
  rt(1,:)  = r0

  do ii=2,nt-1
    tray = tray + dt
    !2nd order runge kutta for ray tracing
    rtold = rt(ii-1,:)
    call rk2_ray(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt, rtnow)
    rt(ii,:) = rtnow
  end do

  if (flag_t .eq. 1) then
    dt_last = tmax - tray
    tray = tray + dt_last
    rtold = rt(nt-1,:)
    call rk2_ray(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt_last, rtnow)
    rt(nt,:) = rtnow
  else
    tray = tray + dt
    rtold = rt(nt-1,:)
    call rk2_ray(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt, rtnow)
    rt(nt,:) = rtnow
  end if

  !determine derivatives at tf
  !(same clamping as in rk2_ray, so that dray is the derivative of the traced ray;
  ! deflim_rt moved points at or above the surface one grid cell down)
  xt=rt(nt,1);
  zt=rt(nt,2);
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  dray(1) = (v**2)*rt(nt,3)
  dray(2) = (v**2)*rt(nt,4)
  dray(3) = -(1.0/v)*vx
  dray(4) = -(1.0/v)*vz

end subroutine ray_tracer_t

subroutine adstate_solver_t(dt,tf,rf,lambdaf,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt,tray,v0,nt,flag_t)
  use definitions
  implicit none
  integer, intent(in)                            :: nz, nx
  integer, intent(in)                            :: nt, flag_t
  real (kind=RPRE), intent(in)                   :: dt, tf, dg1, dg2
  real (kind=RPRE), dimension(2), intent(in)     :: xLim, zLim
  real (kind=RPRE), dimension(4), intent(in)     :: rf, lambdaf
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                  :: tray, v0
  real (kind=RPRE), dimension(nt,8), intent(out) :: rt

  real (kind=RPRE), dimension(8) :: rtnow, rtold
  real (kind=RPRE) :: xt, zt, dt_first
  real (kind=RPRE) :: v, vx, vz, vxx, vzz, vxz, dt_m
  integer          :: ii

  tray=tf
  rt(1,1:4) = rf
  rt(1,5:8) = lambdaf
  dt_m=-1.0*dt

  if (flag_t .eq. 1) then
    dt_first=(real(nt)-2.0)*dt-tf
    tray=tray+dt_first
    rtold = rt(1,:)
    call rk2_adjoint(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt_first, rtnow)
    rt(2,:) = rtnow
  else
    tray=tray+dt_m
    rtold = rt(1,:)
    call rk2_adjoint(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt_m, rtnow)
    rt(2,:) = rtnow
  end if

  do ii=3,nt
    tray=tray+dt_m
    !2nd order runge kutta for ray tracing and adjoint state
    rtold = rt(ii-1,:)
    call rk2_adjoint(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt_m, rtnow)
    rt(ii,:) = rtnow
  end do

  !determine v0
  xt=rt(nt,1);
  zt=rt(nt,2);
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  v0 = v

end subroutine adstate_solver_t

subroutine rk2_ray(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt, rtnow)
  use definitions
  implicit none
  integer, intent(in)                            :: nt, nx, nz
  real (kind=RPRE), intent(in)                   :: dt, dg1, dg2
  real (kind=RPRE), dimension(2), intent(in)     :: xLim, zLim
  real (kind=RPRE), dimension(4), intent(in)     :: rtold
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(4), intent(out)    :: rtnow

  real (kind=RPRE)  :: xt, zt
  real (kind=RPRE)  :: v, vx, vz, vxx, vzz, vxz
  real (kind=RPRE), dimension(4) :: k1, k2, rk

  !k1
  xt=rtold(1)
  zt=rtold(2)
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  k1(1) = dt*( (v**2)*rtold(3) )
  k1(2) = dt*( (v**2)*rtold(4) )
  k1(3) = dt*( -(1.0/v)*vx )
  k1(4) = dt*( -(1.0/v)*vz )

  !k2
  rk = rtold + 0.5*k1
  xt=rk(1)
  zt=rk(2)
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  k2(1) = dt*( (v**2)*rk(3) )
  k2(2) = dt*( (v**2)*rk(4) )
  k2(3) = dt*( -(1.0/v)*vx )
  k2(4) = dt*( -(1.0/v)*vz )

  !solve ray
  rtnow  = rtold + k2

end subroutine rk2_ray

subroutine rk2_adjoint(rtold, nt, xLim, zLim, coeffs_mirror, nx, nz, dg1, dg2, dt, rtnow)
  use definitions
  implicit none
  integer, intent(in)                            :: nt, nx, nz
  real (kind=RPRE), intent(in)                   :: dt, dg1, dg2
  real (kind=RPRE), dimension(2), intent(in)     :: xLim, zLim
  real (kind=RPRE), dimension(8), intent(in)     :: rtold
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(8), intent(out)    :: rtnow

  real (kind=RPRE)  :: xt, zt
  real (kind=RPRE)  :: v, vx, vz, vxx, vzz, vxz
  real (kind=RPRE)  :: x, z, px, pz
  real (kind=RPRE)  :: lambda1, lambda2, lambda3, lambda4, fx, fz
  real (kind=RPRE), dimension(8) :: k1, k2, rk

  !k1
  xt=rtold(1)
  zt=rtold(2)
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  ! outside the box the velocity is evaluated at the clamped point, so the
  ! right-hand side does not depend on the clamped coordinate
  fx = 1.0_RPRE
  fz = 1.0_RPRE
  if (xt /= rtold(1)) fx = 0.0_RPRE
  if (zt /= rtold(2)) fz = 0.0_RPRE

  x  = (v**2)*rtold(3)
  z  = (v**2)*rtold(4)
  px = -(1.0/v)*vx
  pz = -(1.0/v)*vz
  lambda1 = fx*( -rtold(5)*rtold(3)*2.0*v*vx -rtold(6)*rtold(4)*2.0*v*vx&
            &+rtold(7)*( (1.0/v)*vxx - (1.0/(v**2))*vx*vx )&
            &+rtold(8)*( (1.0/v)*vxz - (1.0/(v**2))*vx*vz ) )
  lambda2 = fz*( -rtold(5)*rtold(3)*2.0*v*vz -rtold(6)*rtold(4)*2.0*v*vz&
            &+rtold(7)*( (1.0/v)*vxz - (1.0/(v**2))*vx*vz )&
            &+rtold(8)*( (1.0/v)*vzz - (1.0/(v**2))*vz*vz ) )
  lambda3 = -rtold(5)*(v**2)
  lambda4 = -rtold(6)*(v**2)

  k1(1) = dt*x
  k1(2) = dt*z
  k1(3) = dt*px
  k1(4) = dt*pz
  k1(5) = dt*lambda1
  k1(6) = dt*lambda2
  k1(7) = dt*lambda3
  k1(8) = dt*lambda4

  !k2
  rk = rtold + 0.5*k1

  xt=rk(1)
  zt=rk(2)
  call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)

  call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  ! outside the box the velocity is evaluated at the clamped point, so the
  ! right-hand side does not depend on the clamped coordinate
  fx = 1.0_RPRE
  fz = 1.0_RPRE
  if (xt /= rk(1)) fx = 0.0_RPRE
  if (zt /= rk(2)) fz = 0.0_RPRE

  x  = (v**2)*rk(3)
  z  = (v**2)*rk(4)
  px = -(1.0/v)*vx
  pz = -(1.0/v)*vz
  lambda1 = fx*( -rk(5)*rk(3)*2.0*v*vx -rk(6)*rk(4)*2.0*v*vx&
            &+rk(7)*( (1.0/v)*vxx - (1.0/(v**2))*vx*vx )&
            &+rk(8)*( (1.0/v)*vxz - (1.0/(v**2))*vx*vz ) )
  lambda2 = fz*( -rk(5)*rk(3)*2.0*v*vz -rk(6)*rk(4)*2.0*v*vz&
            &+rk(7)*( (1.0/v)*vxz - (1.0/(v**2))*vx*vz )&
            &+rk(8)*( (1.0/v)*vzz - (1.0/(v**2))*vz*vz ) )
  lambda3 = -rk(5)*(v**2)
  lambda4 = -rk(6)*(v**2)

  k2(1) = dt*x
  k2(2) = dt*z
  k2(3) = dt*px
  k2(4) = dt*pz
  k2(5) = dt*lambda1
  k2(6) = dt*lambda2
  k2(7) = dt*lambda3
  k2(8) = dt*lambda4

  !solve ray
  rtnow  = rtold + k2

end subroutine rk2_adjoint

subroutine defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)
  use definitions
  use bsplines_interp_tools
  implicit none

  integer, intent(in)                            :: nx, nz
  real (kind=RPRE), intent(in)                   :: xt, zt, dg1, dg2
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                  :: v, vx, vz, vxx, vzz, vxz

  real (kind=RPRE)  :: row, col

  row = zt/dg1
  col = xt/dg2

  call interp2d_bsplines_core(coeffs_mirror, row, col, v, nx, nz)
  call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx, nx, nz, dg1, dg2)
  call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz, nx, nz, dg1, dg2)
  call interp2d_dxdx_bsplines_core(coeffs_mirror, row, col, vxx, nx, nz, dg1, dg2)
  call interp2d_dzdz_bsplines_core(coeffs_mirror, row, col, vzz, nx, nz, dg1, dg2)
  call interp2d_dxdz_bsplines_core(coeffs_mirror, row, col, vxz, nx, nz, dg1, dg2)

end subroutine defvel

subroutine interp2d_dx_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                     &nx, nz, dg1, dg2)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col, dg1, dg2
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col
  real(kind=RPRE)                                    :: interp_value_aux

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = bspline(row-k+1)
  bsp_row(2) = bspline(row-k+0)
  bsp_row(3) = bspline(row-k-1)
  bsp_row(4) = bspline(row-k-2)
  bsp_col(1) = d1bspline(col-l+1)
  bsp_col(2) = d1bspline(col-l+0)
  bsp_col(3) = d1bspline(col-l-1)
  bsp_col(4) = d1bspline(col-l-2)

  interp_value_aux = &
  &coeffs_mirror(kc+0,lc+0)*bsp_row(1)*bsp_col(1)+&
  &coeffs_mirror(kc+1,lc+0)*bsp_row(2)*bsp_col(1)+&
  &coeffs_mirror(kc+2,lc+0)*bsp_row(3)*bsp_col(1)+&
  &coeffs_mirror(kc+3,lc+0)*bsp_row(4)*bsp_col(1)+&
  !
  &coeffs_mirror(kc+0,lc+1)*bsp_row(1)*bsp_col(2)+&
  &coeffs_mirror(kc+1,lc+1)*bsp_row(2)*bsp_col(2)+&
  &coeffs_mirror(kc+2,lc+1)*bsp_row(3)*bsp_col(2)+&
  &coeffs_mirror(kc+3,lc+1)*bsp_row(4)*bsp_col(2)+&
  !
  &coeffs_mirror(kc+0,lc+2)*bsp_row(1)*bsp_col(3)+&
  &coeffs_mirror(kc+1,lc+2)*bsp_row(2)*bsp_col(3)+&
  &coeffs_mirror(kc+2,lc+2)*bsp_row(3)*bsp_col(3)+&
  &coeffs_mirror(kc+3,lc+2)*bsp_row(4)*bsp_col(3)+&
  !
  &coeffs_mirror(kc+0,lc+3)*bsp_row(1)*bsp_col(4)+&
  &coeffs_mirror(kc+1,lc+3)*bsp_row(2)*bsp_col(4)+&
  &coeffs_mirror(kc+2,lc+3)*bsp_row(3)*bsp_col(4)+&
  &coeffs_mirror(kc+3,lc+3)*bsp_row(4)*bsp_col(4)

  interp_value = (1.0/dg2)*interp_value_aux

end subroutine interp2d_dx_bsplines_core

subroutine interp2d_dz_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                     &nx, nz, dg1, dg2)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col, dg1, dg2
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col
  real(kind=RPRE)                                    :: interp_value_aux

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = d1bspline(row-k+1)
  bsp_row(2) = d1bspline(row-k+0)
  bsp_row(3) = d1bspline(row-k-1)
  bsp_row(4) = d1bspline(row-k-2)
  bsp_col(1) = bspline(col-l+1)
  bsp_col(2) = bspline(col-l+0)
  bsp_col(3) = bspline(col-l-1)
  bsp_col(4) = bspline(col-l-2)

  interp_value_aux = &
  &coeffs_mirror(kc+0,lc+0)*bsp_row(1)*bsp_col(1)+&
  &coeffs_mirror(kc+1,lc+0)*bsp_row(2)*bsp_col(1)+&
  &coeffs_mirror(kc+2,lc+0)*bsp_row(3)*bsp_col(1)+&
  &coeffs_mirror(kc+3,lc+0)*bsp_row(4)*bsp_col(1)+&
  !
  &coeffs_mirror(kc+0,lc+1)*bsp_row(1)*bsp_col(2)+&
  &coeffs_mirror(kc+1,lc+1)*bsp_row(2)*bsp_col(2)+&
  &coeffs_mirror(kc+2,lc+1)*bsp_row(3)*bsp_col(2)+&
  &coeffs_mirror(kc+3,lc+1)*bsp_row(4)*bsp_col(2)+&
  !
  &coeffs_mirror(kc+0,lc+2)*bsp_row(1)*bsp_col(3)+&
  &coeffs_mirror(kc+1,lc+2)*bsp_row(2)*bsp_col(3)+&
  &coeffs_mirror(kc+2,lc+2)*bsp_row(3)*bsp_col(3)+&
  &coeffs_mirror(kc+3,lc+2)*bsp_row(4)*bsp_col(3)+&
  !
  &coeffs_mirror(kc+0,lc+3)*bsp_row(1)*bsp_col(4)+&
  &coeffs_mirror(kc+1,lc+3)*bsp_row(2)*bsp_col(4)+&
  &coeffs_mirror(kc+2,lc+3)*bsp_row(3)*bsp_col(4)+&
  &coeffs_mirror(kc+3,lc+3)*bsp_row(4)*bsp_col(4)

  interp_value = (1.0/dg1)*interp_value_aux

end subroutine interp2d_dz_bsplines_core

subroutine interp2d_dxdx_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                       &nx, nz, dg1, dg2)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col, dg1, dg2
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col
  real(kind=RPRE)                                    :: interp_value_aux

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = bspline(row-k+1)
  bsp_row(2) = bspline(row-k+0)
  bsp_row(3) = bspline(row-k-1)
  bsp_row(4) = bspline(row-k-2)
  bsp_col(1) = d2bspline(col-l+1)
  bsp_col(2) = d2bspline(col-l+0)
  bsp_col(3) = d2bspline(col-l-1)
  bsp_col(4) = d2bspline(col-l-2)

  interp_value_aux = &
  &coeffs_mirror(kc+0,lc+0)*bsp_row(1)*bsp_col(1)+&
  &coeffs_mirror(kc+1,lc+0)*bsp_row(2)*bsp_col(1)+&
  &coeffs_mirror(kc+2,lc+0)*bsp_row(3)*bsp_col(1)+&
  &coeffs_mirror(kc+3,lc+0)*bsp_row(4)*bsp_col(1)+&
  !
  &coeffs_mirror(kc+0,lc+1)*bsp_row(1)*bsp_col(2)+&
  &coeffs_mirror(kc+1,lc+1)*bsp_row(2)*bsp_col(2)+&
  &coeffs_mirror(kc+2,lc+1)*bsp_row(3)*bsp_col(2)+&
  &coeffs_mirror(kc+3,lc+1)*bsp_row(4)*bsp_col(2)+&
  !
  &coeffs_mirror(kc+0,lc+2)*bsp_row(1)*bsp_col(3)+&
  &coeffs_mirror(kc+1,lc+2)*bsp_row(2)*bsp_col(3)+&
  &coeffs_mirror(kc+2,lc+2)*bsp_row(3)*bsp_col(3)+&
  &coeffs_mirror(kc+3,lc+2)*bsp_row(4)*bsp_col(3)+&
  !
  &coeffs_mirror(kc+0,lc+3)*bsp_row(1)*bsp_col(4)+&
  &coeffs_mirror(kc+1,lc+3)*bsp_row(2)*bsp_col(4)+&
  &coeffs_mirror(kc+2,lc+3)*bsp_row(3)*bsp_col(4)+&
  &coeffs_mirror(kc+3,lc+3)*bsp_row(4)*bsp_col(4)

  interp_value = (1.0/dg2)*(1.0/dg2)*interp_value_aux

end subroutine interp2d_dxdx_bsplines_core

subroutine interp2d_dzdz_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                       &nx, nz, dg1, dg2)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col, dg1, dg2
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col
  real(kind=RPRE)                                    :: interp_value_aux

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = d2bspline(row-k+1)
  bsp_row(2) = d2bspline(row-k+0)
  bsp_row(3) = d2bspline(row-k-1)
  bsp_row(4) = d2bspline(row-k-2)
  bsp_col(1) = bspline(col-l+1)
  bsp_col(2) = bspline(col-l+0)
  bsp_col(3) = bspline(col-l-1)
  bsp_col(4) = bspline(col-l-2)

  interp_value_aux = &
  &coeffs_mirror(kc+0,lc+0)*bsp_row(1)*bsp_col(1)+&
  &coeffs_mirror(kc+1,lc+0)*bsp_row(2)*bsp_col(1)+&
  &coeffs_mirror(kc+2,lc+0)*bsp_row(3)*bsp_col(1)+&
  &coeffs_mirror(kc+3,lc+0)*bsp_row(4)*bsp_col(1)+&
  !
  &coeffs_mirror(kc+0,lc+1)*bsp_row(1)*bsp_col(2)+&
  &coeffs_mirror(kc+1,lc+1)*bsp_row(2)*bsp_col(2)+&
  &coeffs_mirror(kc+2,lc+1)*bsp_row(3)*bsp_col(2)+&
  &coeffs_mirror(kc+3,lc+1)*bsp_row(4)*bsp_col(2)+&
  !
  &coeffs_mirror(kc+0,lc+2)*bsp_row(1)*bsp_col(3)+&
  &coeffs_mirror(kc+1,lc+2)*bsp_row(2)*bsp_col(3)+&
  &coeffs_mirror(kc+2,lc+2)*bsp_row(3)*bsp_col(3)+&
  &coeffs_mirror(kc+3,lc+2)*bsp_row(4)*bsp_col(3)+&
  !
  &coeffs_mirror(kc+0,lc+3)*bsp_row(1)*bsp_col(4)+&
  &coeffs_mirror(kc+1,lc+3)*bsp_row(2)*bsp_col(4)+&
  &coeffs_mirror(kc+2,lc+3)*bsp_row(3)*bsp_col(4)+&
  &coeffs_mirror(kc+3,lc+3)*bsp_row(4)*bsp_col(4)

  interp_value = (1.0/dg1)*(1.0/dg1)*interp_value_aux

end subroutine interp2d_dzdz_bsplines_core

subroutine interp2d_dxdz_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                       &nx, nz, dg1, dg2)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col, dg1, dg2
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col
  real(kind=RPRE)                                    :: interp_value_aux

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = d1bspline(row-k+1)
  bsp_row(2) = d1bspline(row-k+0)
  bsp_row(3) = d1bspline(row-k-1)
  bsp_row(4) = d1bspline(row-k-2)
  bsp_col(1) = d1bspline(col-l+1)
  bsp_col(2) = d1bspline(col-l+0)
  bsp_col(3) = d1bspline(col-l-1)
  bsp_col(4) = d1bspline(col-l-2)

  interp_value_aux = &
  &coeffs_mirror(kc+0,lc+0)*bsp_row(1)*bsp_col(1)+&
  &coeffs_mirror(kc+1,lc+0)*bsp_row(2)*bsp_col(1)+&
  &coeffs_mirror(kc+2,lc+0)*bsp_row(3)*bsp_col(1)+&
  &coeffs_mirror(kc+3,lc+0)*bsp_row(4)*bsp_col(1)+&
  !
  &coeffs_mirror(kc+0,lc+1)*bsp_row(1)*bsp_col(2)+&
  &coeffs_mirror(kc+1,lc+1)*bsp_row(2)*bsp_col(2)+&
  &coeffs_mirror(kc+2,lc+1)*bsp_row(3)*bsp_col(2)+&
  &coeffs_mirror(kc+3,lc+1)*bsp_row(4)*bsp_col(2)+&
  !
  &coeffs_mirror(kc+0,lc+2)*bsp_row(1)*bsp_col(3)+&
  &coeffs_mirror(kc+1,lc+2)*bsp_row(2)*bsp_col(3)+&
  &coeffs_mirror(kc+2,lc+2)*bsp_row(3)*bsp_col(3)+&
  &coeffs_mirror(kc+3,lc+2)*bsp_row(4)*bsp_col(3)+&
  !
  &coeffs_mirror(kc+0,lc+3)*bsp_row(1)*bsp_col(4)+&
  &coeffs_mirror(kc+1,lc+3)*bsp_row(2)*bsp_col(4)+&
  &coeffs_mirror(kc+2,lc+3)*bsp_row(3)*bsp_col(4)+&
  &coeffs_mirror(kc+3,lc+3)*bsp_row(4)*bsp_col(4)

  interp_value = (1.0/dg1)*(1.0/dg2)*interp_value_aux

end subroutine interp2d_dxdz_bsplines_core

end module ray_tracing_tools

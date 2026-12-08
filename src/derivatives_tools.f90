module derivatives_tools

implicit none

contains

subroutine pre_cond_inv(mi, di, nz, nx, nmi, end_m, dg1, dg2, zLim,&
                        &mi_tilde, di_tilde, P_vec)

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none

  integer, intent(in)                                :: end_m
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nmi
  real (kind=RPRE), intent(in)                       :: dg1, dg2
  real (kind=RPRE), dimension(2), intent(in)         :: zLim
  real (kind=RPRE), dimension(nmi), intent(in)       :: mi, di
  real (kind=RPRE), dimension(nmi), intent(out)      :: P_vec, mi_tilde, di_tilde

  real (kind=RPRE), dimension(nz)        :: z, P, Pminus
  real (kind=RPRE)                       :: delta_z
  integer                                :: i
  real (kind=RPRE), dimension(nmi)       :: Pminus_vec
  real (kind=RPRE), dimension(nz,nx)     :: P_aux, Pminus_aux

  delta_z = 0.001
  z(1) = zLim(1)
  do i=2,nz
    z(i) = (z(i-1)+dg1)
  end do
  z = z**1

  P = z+delta_z
  Pminus = 1.0/P

  do i=1,nx
    P_aux(:,i) = P
    Pminus_aux(:,i) = Pminus
  end do

  P_vec(1:end_m)          = 1.0
  P_vec(end_m+1:nmi)      = [P_aux]
  Pminus_vec(1:end_m)     = 1.0
  Pminus_vec(end_m+1:nmi) = [Pminus_aux]
  mi_tilde                = Pminus_vec*mi
  di_tilde                = P_vec*di

end subroutine pre_cond_inv

subroutine determine_nt(ts, tr, dt,&
                        &nt_s, nt_r, flag_t_s, flag_t_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  real (kind=RPRE), intent(in)   :: ts, tr, dt
  integer, intent(out)           :: nt_s, nt_r
  integer, intent(out)           :: flag_t_s, flag_t_r

  real (kind=RPRE)               :: rate_t_s, kte_t_s
  real (kind=RPRE)               :: rate_t_r, kte_t_r
  integer                        :: nt_fix_s, nt_fix_r

  !Determinte nt for the source
  rate_t_s = ts/dt
  nt_fix_s = floor(rate_t_s)
  kte_t_s  = rate_t_s-real(nt_fix_s)
  flag_t_s = 0

  if (kte_t_s .ne. 0.0) then
    nt_s=nt_fix_s+2
    flag_t_s=1
  else
    nt_s=nt_fix_s+1
  end if

  !Determinte nt for the receiver
  rate_t_r = tr/dt
  nt_fix_r = floor(rate_t_r)
  kte_t_r  = rate_t_r-real(nt_fix_r)
  flag_t_r = 0

  if (kte_t_r .ne. 0.0) then
    nt_r=nt_fix_r+2
    flag_t_r=1
  else
    nt_r=nt_fix_r+1
  end if

end subroutine determine_nt

subroutine determine_nt_1ray(ts, dt,&
                             &nt_s, flag_t_s)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  real (kind=RPRE), intent(in)   :: ts, dt
  integer, intent(out)           :: nt_s
  integer, intent(out)           :: flag_t_s

  real (kind=RPRE)               :: rate_t_s, kte_t_s
  integer                        :: nt_fix_s

  !Determinte nt for the source
  rate_t_s = ts/dt
  nt_fix_s = floor(rate_t_s)
  kte_t_s  = rate_t_s-real(nt_fix_s)
  flag_t_s = 0

  if (kte_t_s .ne. 0.0) then
    nt_s=nt_fix_s+2
    flag_t_s=1
  else
    nt_s=nt_fix_s+1
  end if

end subroutine determine_nt_1ray

subroutine interp2d_bsplines_coeffs(rate1, rate2, nx, nz, M, N, coeffs,&
                                    &s_interp)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                             :: rate1, rate2, nx, nz, M, N
  real (kind=RPRE), dimension(nz,nx),intent(in)   :: coeffs
  real (kind=RPRE), dimension(M,N), intent(out)   :: s_interp

  real (kind=RPRE), dimension(:,:), allocatable   :: coeffs_mirror
  real (kind=RPRE)                                :: s_interp_out, row, col
  integer                                         :: m1, n1

  allocate(coeffs_mirror(nz+3,nx+3))
  call mirrorW2d(coeffs, coeffs_mirror, nx, nz)

  do m1=1,M
    row = (real(m1)-1.0)/real(rate1)
    do n1=1,N
      col = (real(n1)-1.0)/real(rate2)
      call interp2d_bsplines_core(coeffs_mirror, row, col, &
                                  &s_interp_out, nx, nz)
      s_interp(m1,n1) = s_interp_out
    end do
  end do
  deallocate(coeffs_mirror)

end subroutine interp2d_bsplines_coeffs

subroutine interp2d_bsplines_coeffs_full(rate1, rate2, nx, nz, nz_vmodel, nx_vmodel, coeffs,&
                                         &s_interp)
  use definitions
  use bsplines_interp_tools
  implicit none
  integer, intent(in)                                           :: rate1, rate2, nx, nz
  integer, intent(in)                                           :: nz_vmodel, nx_vmodel
  real (kind=RPRE), dimension(nz,nx),intent(in)                 :: coeffs
  real (kind=RPRE), dimension(nz_vmodel,nx_vmodel), intent(out) :: s_interp

  real (kind=RPRE), dimension(:,:), allocatable   :: coeffs_mirror
  real (kind=RPRE)                                :: s_interp_out, row, col
  integer                                         :: m1, n1

  allocate(coeffs_mirror(nz+3,nx+3))
  call mirrorW2d(coeffs, coeffs_mirror, nx, nz)

  do m1=1,nz_vmodel
    row = (real(m1)-1.0)/real(rate1)
    do n1=1,nx_vmodel
      col = (real(n1)-1.0)/real(rate2)
      call interp2d_bsplines_core(coeffs_mirror, row, col, &
                                  &s_interp_out, nx, nz)
      s_interp(m1,n1) = s_interp_out
    end do
  end do
  deallocate(coeffs_mirror)

end subroutine interp2d_bsplines_coeffs_full

subroutine Jeval_2rays(d_pick,d_calc,C,&
                       &fcost)

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  real (kind=RPRE), dimension(9), intent(in)         :: d_pick, d_calc, C

  real (kind=RPRE) :: x_s, z_s, x_r, z_r, px_s, pz_s, px_r, pz_r, tsr_p
  real (kind=RPRE) :: xf_s, zf_s, xf_r, zf_r, pxf_s, pzf_s, pxf_r, pzf_r, tsr

  real (kind=RPRE), intent(out) :: fcost

  x_s    = d_pick(1)
  z_s    = d_pick(2)
  x_r    = d_pick(3)
  z_r    = d_pick(4)
  px_s   = d_pick(5)
  pz_s   = d_pick(6)
  px_r   = d_pick(7)
  pz_r   = d_pick(8)
  tsr_p  = d_pick(9)

  xf_s   = d_calc(1)
  zf_s   = d_calc(2)
  xf_r   = d_calc(3)
  zf_r   = d_calc(4)
  pxf_s  = d_calc(5)
  pzf_s  = d_calc(6)
  pxf_r  = d_calc(7)
  pzf_r  = d_calc(8)
  tsr    = d_calc(9)

  fcost =  0.5*C(1)*((xf_s-x_s)**2)   + 0.5*C(2)*((zf_s-z_s)**2) &
           &+ 0.5*C(3)*((xf_r-x_r)**2)   + 0.5*C(4)*((zf_r-z_r)**2) &
           &+ 0.5*C(5)*((pxf_s-px_s)**2) + 0.5*C(6)*((pzf_s-pz_s)**2) &
           &+ 0.5*C(7)*((pxf_r-px_r)**2) + 0.5*C(8)*((pzf_r-pz_r)**2) &
           &+ 0.5*C(9)*((tsr-tsr_p)**2)

end subroutine Jeval_2rays

subroutine Jeval_tikhonov_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                                &fcost_tk)

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), intent(out)                         :: fcost_tk

  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
  real (kind=RPRE)                                      :: Ixz1, Ixz2
  real (kind=RPRE)                                      :: x_int, z_int
  integer                                               :: i1, i2
  real (kind=RPRE)                                      :: len_xh, len_zh
  integer                                               :: nx_h, nz_h
  real (kind=RPRE)                                      :: vx, vz
  real (kind=RPRE)                                      :: row, col

  xlim1        = xLim(1)
  xlim2        = xLim(2)
  zlim1        = zLim(1)
  zlim2        = zLim(2)

  call reg_grid(xLim, zLim, h, nx_h, nz_h)

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

  Ixz1=0.0
  Ixz2=0.0
  do i1=1,nz_h
    z_int = zlim1 + h*(i1-1)
    row   = z_int/dg1

    do i2=1,nx_h
      x_int = xlim1 + h*(i2-1)
      col   = x_int/dg2

      call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx, nx, nz, dg1, dg2)
      call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz, nx, nz, dg1, dg2)

      Ixz1  = Ixz1 + h*h*(vx*vx)
      Ixz2  = Ixz2 + h*h*(vz*vz)

    end do
  end do
  fcost_tk = 0.5 * (Ixz1 + Ixz2)

end subroutine Jeval_tikhonov_all_h

subroutine Jeval_tv_norm_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                               &fcost_tk)
  ! Anisotropic total variation of the velocity, R = 1/2 sum h^2 (|dv/dx| + |dv/dz|),
  ! on a grid of spacing h. The derivatives are those of the B-spline velocity
  ! (spacing dg1, dg2, mirrored coefficients). The previous version used B-splines
  ! of spacing h instead of dg, i.e. it regularised a different function, and read
  ! an uninitialised array.
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), intent(out)                         :: fcost_tk

  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
  real (kind=RPRE)                                      :: x_int, z_int, vx, vz
  integer                                               :: i1, i2, nx_h, nz_h

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)
  call reg_grid(xLim, zLim, h, nx_h, nz_h)
  fcost_tk = 0.0_RPRE
  do i1=1,nz_h
    z_int = zLim(1) + h*(i1-1)
    do i2=1,nx_h
      x_int = xLim(1) + h*(i2-1)
      call interp2d_dx_bsplines_core(coeffs_mirror, z_int/dg1, x_int/dg2, vx, nx, nz, dg1, dg2)
      call interp2d_dz_bsplines_core(coeffs_mirror, z_int/dg1, x_int/dg2, vz, nx, nz, dg1, dg2)
      fcost_tk = fcost_tk + h*h*(abs(vx) + abs(vz))
    end do
  end do
  fcost_tk = 0.5_RPRE*fcost_tk

end subroutine Jeval_tv_norm_all_h

subroutine reg_grid(xLim, zLim, h, nx_h, nz_h)
  ! number of points of the regularisation grid (robust to round-off)
  use definitions
  implicit none
  real (kind=RPRE), dimension(2), intent(in) :: xLim, zLim
  real (kind=RPRE), intent(in)               :: h
  integer, intent(out)                       :: nx_h, nz_h

  nx_h = floor((xLim(2)-xLim(1))/h + 1.0e-9_RPRE) + 1
  nz_h = floor((zLim(2)-zLim(1))/h + 1.0e-9_RPRE) + 1

end subroutine reg_grid

subroutine Jeval_borehole(d_pick,d_calc,C,&
                          &fcost)

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  real (kind=RPRE), dimension(5), intent(in)         :: d_pick, d_calc, C

  real (kind=RPRE) :: x_s, z_s, px_s, pz_s, t_s
  real (kind=RPRE) :: xf_s, zf_s, pxf_s, pzf_s, ts

  real (kind=RPRE), intent(out) :: fcost

  x_s    = d_pick(1)
  z_s    = d_pick(2)
  px_s   = d_pick(3)
  pz_s   = d_pick(4)
  t_s    = d_pick(5)

  xf_s   = d_calc(1)
  zf_s   = d_calc(2)
  pxf_s  = d_calc(3)
  pzf_s  = d_calc(4)
  ts     = d_calc(5)

  fcost =  0.5*C(1)*((xf_s-x_s)**2)   + 0.5*C(2)*((zf_s-z_s)**2) &
           &+ 0.5*C(3)*((pxf_s-px_s)**2) + 0.5*C(4)*((pzf_s-pz_s)**2) &
           &+ 0.5*C(5)*((t_s-ts)**2)

end subroutine Jeval_borehole

subroutine def_limits_2rays(m0, nm0, Lmin, Lmax, dg1, dg2, dt, npicks,&
                            &mk)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nm0, npicks
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(nm0), intent(in)       :: m0
  real (kind=RPRE), dimension(4), intent(in)         :: Lmin, Lmax
  real (kind=RPRE), dimension(nm0), intent(out)      :: mk

  real (kind=RPRE), dimension(6,npicks) :: m0_in, m0_out
  integer                                     :: ncoeffs
  real (kind=RPRE), dimension(:), allocatable :: coeffs_in, coeffs_out

  ncoeffs = size(m0(6*npicks+1:nm0),1)
  allocate(coeffs_in(ncoeffs))
  allocate(coeffs_out(ncoeffs))

  m0_in     = reshape(m0(1:6*npicks), (/6,npicks/), order=(/1, 2/))
  coeffs_in = m0(6*npicks+1:nm0)

  call limits_2rays(m0_in, Lmin, Lmax, dg1, dg2, dt, npicks,&
                    &m0_out)

  call limits_coeffs(ncoeffs, coeffs_in,&
                     &coeffs_out)

  ! output
  mk = (/ [m0_out], coeffs_out /)

  deallocate(coeffs_in)
  deallocate(coeffs_out)

end subroutine def_limits_2rays

subroutine limits_2rays(m0_in, Lmin, Lmax, dg1, dg2, dt, npicks,&
                        &m0_out)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: npicks
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(6,npicks), intent(in)  :: m0_in
  real (kind=RPRE), dimension(4), intent(in)         :: Lmin, Lmax

  real (kind=RPRE), dimension(6,npicks), intent(out) :: m0_out

  real (kind=RPRE) :: xMin, xMax, zMin, zMax, tSMin, tSMax, tRMin, tRMax
  real (kind=RPRE) :: x0, z0, theta_s, theta_r, ts, tr
  integer          :: ii

  xMin=Lmin(1)
  xMax=Lmax(1)
  zMin=Lmin(2)
  zMax=Lmax(2)
  tSMin=Lmin(4)
  tSMax=Lmax(4)
  tRMin=Lmin(4)
  tRMax=Lmax(4)

  do ii=1,npicks
    x0      = m0_in(1,ii)
    z0      = m0_in(2,ii)
    theta_s = m0_in(3,ii)
    theta_r = m0_in(4,ii)
    ts      = m0_in(5,ii)
    tr      = m0_in(6,ii)

    ! x0
    if (x0 <= xMin) then
      if (x0<=0.0) then
        x0=xMin+dg2
      else
        x0=xMin
      end if
    elseif (x0 > xMax) then
      x0=xMax
    end if

    ! z0
    if (z0 <= zMin) then
      if (z0<=0.0) then
        z0=zMin+dg1
      else
        z0=zMin
      end if
    elseif (z0 > zMax) then
      z0=zMax
    end if

    ! ts
    if (ts <= tSMin) then
      if (ts<=0.0) then
          ts=dt
      else
          ts=tSMin
      end if
    elseif (ts>=tSMax) then
      ts=tSMax
    end if

    ! tr
    if (tr <= tRMin) then
      if (tr<=0.0) then
          tr=dt
      else
          tr=tRMin
      end if
    elseif (tr>=tRMax) then
      tr=tRMax
    end if

    m0_out(:,ii) = [x0, z0, theta_s, theta_r, ts, tr]
  end do

end subroutine limits_2rays

subroutine limits_1ray(m0_in, Lmin, Lmax, dg1, dg2, dt, npicks,&
                       &m0_out)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: npicks
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(4,npicks), intent(in)  :: m0_in
  real (kind=RPRE), dimension(4), intent(in)         :: Lmin, Lmax

  real (kind=RPRE), dimension(4,npicks), intent(out) :: m0_out

  real (kind=RPRE) :: xMin, xMax, zMin, zMax, tSMin, tSMax, tRMin, tRMax
  real (kind=RPRE) :: x0, z0, theta_s, ts
  integer          :: ii

  xMin=Lmin(1)
  xMax=Lmax(1)
  zMin=Lmin(2)
  zMax=Lmax(2)
  tSMin=Lmin(4)
  tSMax=Lmax(4)
  tRMin=Lmin(4)
  tRMax=Lmax(4)

  do ii=1,npicks
    x0      = m0_in(1,ii)
    z0      = m0_in(2,ii)
    theta_s = m0_in(3,ii)
    ts      = m0_in(4,ii)

    ! x0
    if (x0 <= xMin) then
      if (x0<=0.0) then
        x0=xMin+dg2
      else
        x0=xMin
      end if
    elseif (x0 > xMax) then
      x0=xMax
    end if

    ! z0
    if (z0 <= zMin) then
      if (z0<=0.0) then
          z0=zMin+dg1
      else
          z0=zMin
      end if
    elseif (z0 > zMax) then
      z0=zMax
    end if

    ! ts
    if (ts <= tSMin) then
      if (ts<=0.0) then
        ts=dt
      else
        ts=tSMin
      end if
    elseif (ts>=tSMax) then
      ts=tSMax
    end if

    m0_out(:,ii) = [x0, z0, theta_s, ts]
  end do

end subroutine limits_1ray

subroutine limits_coeffs(ncoeffs, coeffs_in,&
                         &coeffs_out)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: ncoeffs
  real (kind=RPRE), dimension(ncoeffs), intent(in)   :: coeffs_in
  real (kind=RPRE), dimension(ncoeffs), intent(out)  :: coeffs_out

  integer                                            :: ii
  real (kind=RPRE)                                   :: c_min, c_max

  c_min = 0.6
  c_max = 6.0

  coeffs_out = coeffs_in
  do ii=1,ncoeffs
    if (coeffs_in(ii) >= c_max) then
      coeffs_out(ii) = c_max
    else if (coeffs_in(ii) <= c_min) then
      coeffs_out(ii) = c_min
    end if
  end do

end subroutine limits_coeffs

subroutine raytracer_2rays_store(mk, nz, nx, coeffs_v, dg1, dg2, dt,&
                                 & xLim, zLim, nt_s, nt_r, flag_t_s, flag_t_r,&
                                 & d_calc, rt_s, rt_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt_s, nt_r
  integer, intent(in)                                :: flag_t_s, flag_t_r
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(6), intent(in)         :: mk
  real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim

  real (kind=RPRE)                       :: x0, z0, theta0s, theta0r, ts, tr, v0
  real (kind=RPRE), dimension(4)         :: r0_s, r0_r
  real (kind=RPRE)                       :: tray_s, tray_r
  real (kind=RPRE), dimension(4)         :: dray_s, dray_r
  real (kind=RPRE)                       :: tf_s, xf_s, zf_s, pxf_s, pzf_s, tf_r, xf_r, zf_r, pxf_r, pzf_r
  real (kind=RPRE), dimension(nz+3,nx+3) :: coeffs_mirror

  real (kind=RPRE), dimension(nt_s,4), intent(out) :: rt_s
  real (kind=RPRE), dimension(nt_r,4), intent(out) :: rt_r
  real (kind=RPRE), dimension(9), intent(out)      :: d_calc

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

  x0      = mk(1)
  z0      = mk(2)
  theta0s = mk(3)
  theta0r = mk(4)
  ts      = mk(5)
  tr      = mk(6)

  call deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  call interp2d_bsplines_core(coeffs_mirror, z0/dg1, x0/dg2, v0, nx, nz)

  ! Ray from the model to the source
  r0_s = (/ x0, z0, sin(theta0s)/v0, cos(theta0s)/v0 /)
  call ray_tracer_t(dt,ts,r0_s,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_s,tray_s,dray_s,nt_s,flag_t_s)

  ! Ray from the model to the receiver
  r0_r = (/ x0, z0, sin(theta0r)/v0, cos(theta0r)/v0 /)
  call ray_tracer_t(dt,tr,r0_r,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_r,tray_r,dray_r,nt_r,flag_t_r)

  ! Data vector
  tf_s  = tray_s
  xf_s  = rt_s(nt_s,1)
  zf_s  = rt_s(nt_s,2)
  pxf_s = rt_s(nt_s,3)
  pzf_s = rt_s(nt_s,4)

  tf_r  = tray_r
  xf_r  = rt_r(nt_r,1)
  zf_r  = rt_r(nt_r,2)
  pxf_r = rt_r(nt_r,3)
  pzf_r = rt_r(nt_r,4)

  d_calc = (/xf_s, zf_s, xf_r, zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tf_s+tf_r/)

end subroutine raytracer_2rays_store

subroutine raytracer_2rays(mk, nz, nx, coeffs_v, dg1, dg2, dt, xLim, zLim,&
                           &d_calc)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(6), intent(in)         :: mk
  real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim

  real (kind=RPRE)                       :: x0, z0, theta0s, theta0r, ts, tr, v0
  real (kind=RPRE), dimension(4)         :: r0_s, r0_r
  real (kind=RPRE)                       :: tray_s, tray_r
  real (kind=RPRE), dimension(4)         :: dray_s, dray_r
  real (kind=RPRE)                       :: tf_s, xf_s, zf_s, pxf_s, pzf_s, tf_r, xf_r, zf_r, pxf_r, pzf_r
  real (kind=RPRE), dimension(nz+3,nx+3) :: coeffs_mirror

  integer                                :: nt_s, flag_t_s
  integer                                :: nt_r, flag_t_r

  real (kind=RPRE), dimension(:,:), allocatable :: rt_s, rt_r
  real (kind=RPRE), dimension(9), intent(out)   :: d_calc

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

  x0      = mk(1)
  z0      = mk(2)
  theta0s = mk(3)
  theta0r = mk(4)
  ts      = mk(5)
  tr      = mk(6)

  call determine_nt(ts, tr, dt, nt_s, nt_r, flag_t_s, flag_t_r)
  allocate(rt_s(nt_s,4))
  allocate(rt_r(nt_r,4))

  call deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  call interp2d_bsplines_core(coeffs_mirror, z0/dg1, x0/dg2, v0, nx, nz)

  ! Ray from the model to the source
  r0_s = (/ x0, z0, sin(theta0s)/v0, cos(theta0s)/v0 /)

  call ray_tracer_t(dt,ts,r0_s,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_s,tray_s,dray_s,nt_s,flag_t_s)

  ! Ray from the model to the receiver
  r0_r = (/ x0, z0, sin(theta0r)/v0, cos(theta0r)/v0 /)

  call ray_tracer_t(dt,tr,r0_r,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_r,tray_r,dray_r,nt_r,flag_t_r)

  ! Data vector
  tf_s  = tray_s
  xf_s  = rt_s(nt_s,1)
  zf_s  = rt_s(nt_s,2)
  pxf_s = rt_s(nt_s,3)
  pzf_s = rt_s(nt_s,4)

  tf_r  = tray_r
  xf_r  = rt_r(nt_r,1)
  zf_r  = rt_r(nt_r,2)
  pxf_r = rt_r(nt_r,3)
  pzf_r = rt_r(nt_r,4)

  d_calc = (/xf_s, zf_s, xf_r, zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tf_s+tf_r/)

  deallocate(rt_s)
  deallocate(rt_r)

end subroutine raytracer_2rays

subroutine raytracer_1ray(mk, nz, nx, coeffs_v, dg1, dg2, dt, xLim, zLim,&
                          &d_calc)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(4), intent(in)         :: mk
  real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim

  real (kind=RPRE)                       :: x0, z0, theta0s, ts, v0
  real (kind=RPRE), dimension(4)         :: r0_s
  real (kind=RPRE)                       :: tray_s
  real (kind=RPRE), dimension(4)         :: dray_s
  real (kind=RPRE)                       :: tf_s, xf_s, zf_s, pxf_s, pzf_s
  real (kind=RPRE), dimension(nz+3,nx+3) :: coeffs_mirror

  integer                                :: nt_s, flag_t_s

  real (kind=RPRE), dimension(:,:), allocatable :: rt_s
  real (kind=RPRE), dimension(5), intent(out)   :: d_calc

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

  x0      = mk(1)
  z0      = mk(2)
  theta0s = mk(3)
  ts      = mk(4)

  call determine_nt_1ray(ts, dt, nt_s, flag_t_s)
  allocate(rt_s(nt_s,4))

  call deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  call interp2d_bsplines_core(coeffs_mirror, z0/dg1, x0/dg2, v0, nx, nz)

  ! Ray from the model to the source
  r0_s = (/ x0, z0, sin(theta0s)/v0, cos(theta0s)/v0 /)
  call ray_tracer_t(dt,ts,r0_s,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_s,tray_s,dray_s,nt_s,flag_t_s)

  ! Data vector
  tf_s  = tray_s
  xf_s  = rt_s(nt_s,1)
  zf_s  = rt_s(nt_s,2)
  pxf_s = rt_s(nt_s,3)
  pzf_s = rt_s(nt_s,4)

  d_calc = (/xf_s, zf_s, pxf_s, pzf_s, tf_s/)

  deallocate(rt_s)

end subroutine raytracer_1ray

subroutine tworays_grad(mk_2, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_2,&
                        &nt_s, nt_r, flag_t_s, flag_t_r,&
                        &dJdw, gk, d_calc, rt_ray_s, rt_ray_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt_s, nt_r, flag_t_s, flag_t_r
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(6), intent(in)         :: mk_2
  real (kind=RPRE), dimension(9), intent(in)         :: C
  real (kind=RPRE), dimension(9), intent(in)         :: d_pick_2
  real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim

  real (kind=RPRE)                              :: x0_p, z0_p, theta_ps, theta_pr, ts_p, tr_p
  real (kind=RPRE)                              :: x_s, z_s, x_r, z_r, px_s, pz_s, px_r, pz_r, tsr_p

  real (kind=RPRE), dimension(4)                :: mk_s, d_pick_s, C_s
  real (kind=RPRE), dimension(nz,nx)            :: dJdw_s
  real (kind=RPRE), dimension(4)                :: gk_s
  real (kind=RPRE), dimension(5)                :: d_calc_s
  real (kind=RPRE)                              :: dJdx0_s, dJdz0_s, dJdtheta0_s, xf_s, zf_s, pxf_s, pzf_s, ts

  real (kind=RPRE), dimension(4)                :: mk_r, d_pick_r, C_r
  real (kind=RPRE), dimension(nz,nx)            :: dJdw_r
  real (kind=RPRE), dimension(4)                :: gk_r
  real (kind=RPRE), dimension(5)                :: d_calc_r
  real (kind=RPRE)                              :: dJdx0_r, dJdz0_r, dJdtheta0_r, xf_r, zf_r, pxf_r, pzf_r, tr

  real (kind=RPRE)                                 :: tsr, dJdts, dJdtr
  real (kind=RPRE), dimension(nz,nx), intent(out)  :: dJdw
  real (kind=RPRE), dimension(6), intent(out)      :: gk
  real (kind=RPRE), dimension(9), intent(out)      :: d_calc
  real (kind=RPRE), dimension(nt_s,4), intent(out) :: rt_ray_s
  real (kind=RPRE), dimension(nt_r,4), intent(out) :: rt_ray_r
  real (kind=RPRE), dimension(nt_s,8)              :: rt_ad_s
  real (kind=RPRE), dimension(nt_r,8)              :: rt_ad_r

  x0_p     = mk_2(1)
  z0_p     = mk_2(2)
  theta_ps = mk_2(3)
  theta_pr = mk_2(4)
  ts_p     = mk_2(5)
  tr_p     = mk_2(6)

  x_s      = d_pick_2(1)
  z_s      = d_pick_2(2)
  x_r      = d_pick_2(3)
  z_r      = d_pick_2(4)
  px_s     = d_pick_2(5)
  pz_s     = d_pick_2(6)
  px_r     = d_pick_2(7)
  pz_r     = d_pick_2(8)
  tsr_p    = d_pick_2(9)

  mk_s     = [x0_p, z0_p, theta_ps, ts_p]
  d_pick_s = [x_s, z_s, px_s, pz_s]
  C_s      = [C(1), C(2), C(5), C(6)]

  call oneray_grad(mk_s,coeffs_v,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_s,d_pick_s,nt_s,flag_t_s,&
                   &gk_s,d_calc_s,rt_ray_s,rt_ad_s,dJdw_s)

  dJdx0_s     = gk_s(1)
  dJdz0_s     = gk_s(2)
  dJdtheta0_s = gk_s(3)
  xf_s        = d_calc_s(1)
  zf_s        = d_calc_s(2)
  pxf_s       = d_calc_s(3)
  pzf_s       = d_calc_s(4)
  ts          = d_calc_s(5)


  mk_r     = (/x0_p, z0_p, theta_pr, tr_p/)
  d_pick_r = (/x_r, z_r, px_r, pz_r/)
  C_r      = (/C(3), C(4), C(7), C(8)/)

  call oneray_grad(mk_r,coeffs_v,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_r,d_pick_r,nt_r,flag_t_r,&
                   &gk_r,d_calc_r,rt_ray_r,rt_ad_r,dJdw_r)

  dJdx0_r     = gk_r(1)
  dJdz0_r     = gk_r(2)
  dJdtheta0_r = gk_r(3)
  xf_r        = d_calc_r(1)
  zf_r        = d_calc_r(2)
  pxf_r       = d_calc_r(3)
  pzf_r       = d_calc_r(4)
  tr          = d_calc_r(5)

  tsr    = ts+tr
  dJdts  = gk_s(4) + C(9)*(tsr-tsr_p)
  dJdtr  = gk_r(4) + C(9)*(tsr-tsr_p)
  dJdw   = dJdw_s+dJdw_r
  gk = (/dJdx0_s+dJdx0_r, dJdz0_s+dJdz0_r, &
        &dJdtheta0_s, dJdtheta0_r, dJdts, dJdtr/)

  d_calc = (/xf_s,  zf_s,  xf_r,  zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tsr/)

end subroutine tworays_grad

subroutine tworays_grad_picks(mk_2, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_2,&
                              &nt_s, nt_r, flag_t_s, flag_t_r,&
                              &gk, d_calc, rt_ray_s, rt_ray_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt_s, nt_r, flag_t_s, flag_t_r
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(6), intent(in)         :: mk_2
  real (kind=RPRE), dimension(9), intent(in)         :: C
  real (kind=RPRE), dimension(9), intent(in)         :: d_pick_2
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim

  real (kind=RPRE)                              :: x0_p, z0_p, theta_ps, theta_pr, ts_p, tr_p
  real (kind=RPRE)                              :: x_s, z_s, x_r, z_r, px_s, pz_s, px_r, pz_r, tsr_p

  real (kind=RPRE), dimension(4)                :: mk_s, d_pick_s, C_s
  real (kind=RPRE), dimension(4)                :: gk_s
  real (kind=RPRE), dimension(5)                :: d_calc_s
  real (kind=RPRE)                              :: dJdx0_s, dJdz0_s, dJdtheta0_s, xf_s, zf_s, pxf_s, pzf_s, ts

  real (kind=RPRE), dimension(4)                :: mk_r, d_pick_r, C_r
  real (kind=RPRE), dimension(4)                :: gk_r
  real (kind=RPRE), dimension(5)                :: d_calc_r
  real (kind=RPRE)                              :: dJdx0_r, dJdz0_r, dJdtheta0_r, xf_r, zf_r, pxf_r, pzf_r, tr

  real (kind=RPRE)                                 :: tsr, dJdts, dJdtr
  real (kind=RPRE), dimension(6), intent(out)      :: gk
  real (kind=RPRE), dimension(9), intent(out)      :: d_calc
  real (kind=RPRE), dimension(nt_s,4), intent(out) :: rt_ray_s
  real (kind=RPRE), dimension(nt_r,4), intent(out) :: rt_ray_r
  real (kind=RPRE), dimension(nt_s,8)              :: rt_ad_s
  real (kind=RPRE), dimension(nt_r,8)              :: rt_ad_r

  x0_p     = mk_2(1)
  z0_p     = mk_2(2)
  theta_ps = mk_2(3)
  theta_pr = mk_2(4)
  ts_p     = mk_2(5)
  tr_p     = mk_2(6)

  x_s      = d_pick_2(1)
  z_s      = d_pick_2(2)
  x_r      = d_pick_2(3)
  z_r      = d_pick_2(4)
  px_s     = d_pick_2(5)
  pz_s     = d_pick_2(6)
  px_r     = d_pick_2(7)
  pz_r     = d_pick_2(8)
  tsr_p    = d_pick_2(9)

  mk_s     = [x0_p, z0_p, theta_ps, ts_p]
  d_pick_s = [x_s, z_s, px_s, pz_s]
  C_s      = [C(1), C(2), C(5), C(6)]

  call oneray_grad_picks(mk_s,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_s,d_pick_s,nt_s,flag_t_s,&
                         &gk_s,d_calc_s,rt_ray_s,rt_ad_s)

  dJdx0_s     = gk_s(1)
  dJdz0_s     = gk_s(2)
  dJdtheta0_s = gk_s(3)
  xf_s        = d_calc_s(1)
  zf_s        = d_calc_s(2)
  pxf_s       = d_calc_s(3)
  pzf_s       = d_calc_s(4)
  ts          = d_calc_s(5)


  mk_r     = (/x0_p, z0_p, theta_pr, tr_p/)
  d_pick_r = (/x_r, z_r, px_r, pz_r/)
  C_r      = (/C(3), C(4), C(7), C(8)/)

  call oneray_grad_picks(mk_r,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_r,d_pick_r,nt_r,flag_t_r,&
                         &gk_r,d_calc_r,rt_ray_r,rt_ad_r)

  dJdx0_r     = gk_r(1)
  dJdz0_r     = gk_r(2)
  dJdtheta0_r = gk_r(3)
  xf_r        = d_calc_r(1)
  zf_r        = d_calc_r(2)
  pxf_r       = d_calc_r(3)
  pzf_r       = d_calc_r(4)
  tr          = d_calc_r(5)

  tsr    = ts+tr
  dJdts  = gk_s(4) + C(9)*(tsr-tsr_p)
  dJdtr  = gk_r(4) + C(9)*(tsr-tsr_p)
  gk = (/dJdx0_s+dJdx0_r, dJdz0_s+dJdz0_r, &
        &dJdtheta0_s, dJdtheta0_r, dJdts, dJdtr/)

  d_calc = (/xf_s,  zf_s,  xf_r,  zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tsr/)

end subroutine tworays_grad_picks

subroutine oneray_grad(mk,coeffs_v,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_1,d_pick,nt,flag_t,&
                       &gk,d_calc,rt_ray,rt_ad,dJdw)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt, flag_t
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(4), intent(in)         :: C_1
  real (kind=RPRE), dimension(4), intent(in)         :: mk
  real (kind=RPRE), dimension(4), intent(in)         :: d_pick
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
  real (kind=RPRE), dimension(4), intent(out)        :: gk
  real (kind=RPRE), dimension(5), intent(out)        :: d_calc
  real (kind=RPRE), dimension(nt,4), intent(out)     :: rt_ray
  real (kind=RPRE), dimension(nt,8), intent(out)     :: rt_ad
  real (kind=RPRE), dimension(nz,nx), intent(out)    :: dJdw

  real (kind=RPRE)                            :: x0, z0, theta0, tf_tomo
  real (kind=RPRE)                            :: x_s, z_s, px_s, pz_s
  real (kind=RPRE)                            :: xf, zf, pxf, pzf, tf
  real (kind=RPRE)                            :: mu1, mu2, mu3, mu4
  real (kind=RPRE)                            :: dJdtheta0, dJdx0, dJdz0, dJdtf
  real (kind=RPRE)                            :: row, col, v0_tomo, tray, tad, v0_ad
  real (kind=RPRE)                            :: vx0_tomo, vz0_tomo, A
  real (kind=RPRE), dimension(4)              :: r0_tomo, rf_ad, lambdaf_ad, dray

  x0      = mk(1)
  z0      = mk(2)
  theta0  = mk(3)
  tf_tomo = mk(4)

  x_s  = d_pick(1)
  z_s  = d_pick(2)
  px_s = d_pick(3)
  pz_s = d_pick(4)

  call deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  row = z0/dg1
  col = x0/dg2
  call interp2d_bsplines_core(coeffs_mirror, row, col, v0_tomo, nx, nz)
  call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx0_tomo, nx, nz, dg1, dg2)
  call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz0_tomo, nx, nz, dg1, dg2)

  r0_tomo(1) = x0
  r0_tomo(2) = z0
  r0_tomo(3) = sin(theta0)/v0_tomo
  r0_tomo(4) = cos(theta0)/v0_tomo
  call ray_tracer_t(dt,tf_tomo,r0_tomo,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_ray,tray,dray,nt,flag_t)

  ! Adjoint state method
  rf_ad = rt_ray(nt,:)
  tf    = tray
  xf    = rt_ray(nt,1)
  zf    = rt_ray(nt,2)
  pxf   = rt_ray(nt,3)
  pzf   = rt_ray(nt,4)

  lambdaf_ad(1) = -C_1(1)*(xf-x_s)
  lambdaf_ad(2) = -C_1(2)*(zf-z_s)
  lambdaf_ad(3) = -C_1(3)*(pxf-px_s)
  lambdaf_ad(4) = -C_1(4)*(pzf-pz_s)
  call adstate_solver_t(dt,tf,rf_ad,lambdaf_ad,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_ad,tad,v0_ad,nt,flag_t)

  ! Derivatives
  mu1=rt_ad(nt,5)
  mu2=rt_ad(nt,6)
  mu3=rt_ad(nt,7)
  mu4=rt_ad(nt,8)

  ! Term for the derivative near to the source
  A = (mu3 * sin(theta0) + mu4 * cos(theta0))

  ! exact initial slowness (the back-integrated ray differs from it by O(dt^2))
  dJdtheta0=(mu4*sin(theta0)-mu3*cos(theta0))/v0_tomo
  !dJdx0=-mu1
  !dJdz0=-mu2
  dJdx0 = -mu1 + (A / (v0_tomo ** 2))*vx0_tomo
  dJdz0 = -mu2 + (A / (v0_tomo ** 2))*vz0_tomo

  dJdtf=(C_1(1)*(xf-x_s)*dray(1)+&
         &C_1(2)*(zf-z_s)*dray(2)+&
         &C_1(3)*(pxf-px_s)*dray(3)+&
         &C_1(4)*(pzf-pz_s)*dray(4))

  gk     = (/dJdx0, dJdz0, dJdtheta0, dJdtf/)
  d_calc = (/xf, zf, pxf, pzf, tf/)

  ! (the number of coefficients is nz x nx; it was previously recomputed from
  !  xLim/dg2, which can be truncated by round-off and give a wrong array shape)
  call derivative_bsplines_coeffs(rt_ad, nt, dg1, dg2, mu3, mu4, &
                                  &x0, z0, theta0, v0_tomo, dt, tf, coeffs_mirror, nz, nx, &
                                  &xLim, zLim, dJdw)

end subroutine oneray_grad

subroutine oneray_grad_picks(mk,coeffs_mirror,nx,nz,dg1,dg2,dt,xLim,zLim,C_1,d_pick,nt,flag_t,&
                             &gk,d_calc,rt_ray,rt_ad)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt, flag_t
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
  real (kind=RPRE), dimension(4), intent(in)         :: C_1
  real (kind=RPRE), dimension(4), intent(in)         :: mk
  real (kind=RPRE), dimension(4), intent(in)         :: d_pick
  real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), dimension(4), intent(out)        :: gk
  real (kind=RPRE), dimension(5), intent(out)        :: d_calc
  real (kind=RPRE), dimension(nt,4), intent(out)     :: rt_ray
  real (kind=RPRE), dimension(nt,8), intent(out)     :: rt_ad

  real (kind=RPRE)                            :: x0, z0, theta0, tf_tomo
  real (kind=RPRE)                            :: x_s, z_s, px_s, pz_s
  real (kind=RPRE)                            :: xf, zf, pxf, pzf, tf
  real (kind=RPRE)                            :: mu1, mu2, mu3, mu4
  real (kind=RPRE)                            :: dJdtheta0, dJdx0, dJdz0, dJdtf
  real (kind=RPRE)                            :: row, col, v0_tomo, tray, tad, v0_ad
  real (kind=RPRE)                            :: vx0_tomo, vz0_tomo, A
  real (kind=RPRE), dimension(4)              :: r0_tomo, rf_ad, lambdaf_ad, dray

  x0      = mk(1)
  z0      = mk(2)
  theta0  = mk(3)
  tf_tomo = mk(4)

  x_s  = d_pick(1)
  z_s  = d_pick(2)
  px_s = d_pick(3)
  pz_s = d_pick(4)

  call deflim_rt(x0, z0, xLim, zLim, dg1, dg2)
  row = z0/dg1
  col = x0/dg2
  call interp2d_bsplines_core(coeffs_mirror, row, col, v0_tomo, nx, nz)
  call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx0_tomo, nx, nz, dg1, dg2)
  call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz0_tomo, nx, nz, dg1, dg2)

  r0_tomo(1) = x0
  r0_tomo(2) = z0
  r0_tomo(3) = sin(theta0)/v0_tomo
  r0_tomo(4) = cos(theta0)/v0_tomo
  call ray_tracer_t(dt,tf_tomo,r0_tomo,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_ray,tray,dray,nt,flag_t)

  ! Adjoint state method
  rf_ad = rt_ray(nt,:)
  tf    = tray
  xf    = rt_ray(nt,1)
  zf    = rt_ray(nt,2)
  pxf   = rt_ray(nt,3)
  pzf   = rt_ray(nt,4)

  lambdaf_ad(1) = -C_1(1)*(xf-x_s)
  lambdaf_ad(2) = -C_1(2)*(zf-z_s)
  lambdaf_ad(3) = -C_1(3)*(pxf-px_s)
  lambdaf_ad(4) = -C_1(4)*(pzf-pz_s)
  call adstate_solver_t(dt,tf,rf_ad,lambdaf_ad,xLim,zLim,coeffs_mirror,nz,nx,dg1,dg2,rt_ad,tad,v0_ad,nt,flag_t)

  ! Derivatives
  mu1=rt_ad(nt,5)
  mu2=rt_ad(nt,6)
  mu3=rt_ad(nt,7)
  mu4=rt_ad(nt,8)

  ! Term for the derivative near to the source
  A = (mu3 * sin(theta0) + mu4 * cos(theta0))

  ! exact initial slowness (the back-integrated ray differs from it by O(dt^2))
  dJdtheta0=(mu4*sin(theta0)-mu3*cos(theta0))/v0_tomo
  !dJdx0=-mu1
  !dJdz0=-mu2
  dJdx0 = -mu1 + (A / (v0_tomo ** 2))*vx0_tomo
  dJdz0 = -mu2 + (A / (v0_tomo ** 2))*vz0_tomo

  dJdtf=(C_1(1)*(xf-x_s)*dray(1)+&
         &C_1(2)*(zf-z_s)*dray(2)+&
         &C_1(3)*(pxf-px_s)*dray(3)+&
         &C_1(4)*(pzf-pz_s)*dray(4))

  gk     = (/dJdx0, dJdz0, dJdtheta0, dJdtf/)
  d_calc = (/xf, zf, pxf, pzf, tf/)

end subroutine oneray_grad_picks

subroutine derivative_bsplines_coeffs(rt, len_ray, dg1, dg2, mu3, mu4, &
                                      &x0, z0, theta0, v0, dt, tf, coeffs_mirror, nz, nx, &
                                      &xLim, zLim, dJdw)
  ! Gradient of the misfit of one ray with respect to the B-spline coefficients:
  !   dJ/dw_kl = I0 + int_0^tf [ -2 v (l1 px + l2 pz) Bk Bl
  !                              + l3 (dBk Bl / v - vx Bk Bl / v^2)
  !                              + l4 (Bk dBl / v - vz Bk Bl / v^2) ] dt
  ! with I0 = (mu3 sin(theta0) + mu4 cos(theta0)) Bk(x0) Bl(z0) / v0^2.
  !
  ! rt holds the adjoint integration, from t = tf (index 1) to t = 0 (index len_ray).
  ! The integral uses the trapezoidal rule on the actual time grid (fixed step dt
  ! and a last, shorter step that ends at tf). Only the 4x4 coefficients whose
  ! support contains each ray sample are visited, and the derivatives with respect
  ! to the coefficients repeated in the ghost nodes of mirrorW2d are included
  ! (folded_basis). The velocity is evaluated with the same clamping as in the
  ! ray tracing (deflim_rt_lim).
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx, len_ray
  real (kind=RPRE), intent(in)                          :: dg1, dg2, dt, tf, mu3, mu4, x0, z0, theta0, v0
  real (kind=RPRE), dimension(len_ray,8), intent(in)    :: rt
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in)    :: coeffs_mirror
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dJdw

  real (kind=RPRE)               :: A, xt, zt, v, vx, vz, vxx, vzz, vxz, wq, dt_last, h1
  real (kind=RPRE)               :: c00, c10, c01
  real (kind=RPRE), dimension(4) :: Bk, dBk, Bl, dBl
  integer, dimension(4)          :: ik, il
  integer                        :: nn, mm, a1, b1

  dJdw = 0.0_RPRE

  ! steps of the forward time grid
  dt_last = tf - real(len_ray-2, RPRE)*dt
  if (len_ray > 2) then
    h1 = dt
  else
    h1 = dt_last
  end if

  do nn = 1, len_ray
    mm = len_ray + 1 - nn                     ! forward sample index (1 = t0, len_ray = tf)
    ! trapezoidal weights
    if (mm == 1) then
      wq = 0.5_RPRE*h1
    else if (mm == len_ray) then
      wq = 0.5_RPRE*dt_last
    else if (mm == len_ray-1) then
      wq = 0.5_RPRE*(dt + dt_last)
    else
      wq = dt
    end if

    xt = rt(nn,1)
    zt = rt(nn,2)
    call deflim_rt_lim(xt, zt, xLim, zLim, dg1, dg2)
    call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v,vx,vz,vxx,vzz,vxz)

    ! integrand = c00 Bk Bl + c10 dBk Bl + c01 Bk dBl
    c00 = wq*( -2.0_RPRE*v*(rt(nn,5)*rt(nn,3) + rt(nn,6)*rt(nn,4)) &
             & - (rt(nn,7)*vx + rt(nn,8)*vz)/(v*v) )
    c10 = wq*rt(nn,7)/v
    c01 = wq*rt(nn,8)/v

    call folded_basis(xt, nx, dg2, ik, Bk, dBk)
    call folded_basis(zt, nz, dg1, il, Bl, dBl)
    do a1 = 1, 4
      if (ik(a1) == 0) cycle
      do b1 = 1, 4
        if (il(b1) == 0) cycle
        dJdw(il(b1),ik(a1)) = dJdw(il(b1),ik(a1)) + c00*Bk(a1)*Bl(b1) &
                            & + c10*dBk(a1)*Bl(b1) + c01*Bk(a1)*dBl(b1)
      end do
    end do
  end do

  ! term due to the dependence of the initial slowness on v(x0, z0)
  A = (mu3*sin(theta0) + mu4*cos(theta0))/(v0**2)
  call folded_basis(x0, nx, dg2, ik, Bk, dBk)
  call folded_basis(z0, nz, dg1, il, Bl, dBl)
  do a1 = 1, 4
    if (ik(a1) == 0) cycle
    do b1 = 1, 4
      if (il(b1) == 0) cycle
      dJdw(il(b1),ik(a1)) = dJdw(il(b1),ik(a1)) + A*Bk(a1)*Bl(b1)
    end do
  end do

end subroutine derivative_bsplines_coeffs

subroutine derivative_tikhonov_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                                 &dRdw)
  ! Gradient of R = 1/2 sum h^2 (vx^2 + vz^2) with respect to the coefficients.
  ! The velocity derivatives are computed once per integration point and scattered
  ! to the 4x4 coefficients of its support, including the coefficients repeated in
  ! the ghost nodes (folded_basis). The previous version looped over all
  ! integration points for every coefficient (and rebuilt the mirrored array each
  ! time) and missed the ghost-node contributions.
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dRdw

  call reg_gradient(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, 2, dRdw)

end subroutine derivative_tikhonov_h

subroutine derivative_tv_norm_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                                &dRdw)
  ! Gradient of R = 1/2 sum h^2 (|vx| + |vz|) (see Jeval_tv_norm_all_h).
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dRdw

  call reg_gradient(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, 1, dRdw)

end subroutine derivative_tv_norm_h

subroutine reg_gradient(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, kind_reg, dRdw)
  ! kind_reg = 2: Tikhonov, 1: total variation
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx, kind_reg
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dRdw

  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
  real (kind=RPRE)                                      :: x_int, z_int, vx, vz, gx, gz
  real (kind=RPRE), dimension(4)                        :: Bk, dBk, Bl, dBl
  integer, dimension(4)                                 :: ik, il
  integer                                               :: i1, i2, nx_h, nz_h, a1, b1

  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)
  call reg_grid(xLim, zLim, h, nx_h, nz_h)
  dRdw = 0.0_RPRE
  do i1=1,nz_h
    z_int = zLim(1) + h*(i1-1)
    call folded_basis(z_int, nz, dg1, il, Bl, dBl)
    do i2=1,nx_h
      x_int = xLim(1) + h*(i2-1)
      call interp2d_dx_bsplines_core(coeffs_mirror, z_int/dg1, x_int/dg2, vx, nx, nz, dg1, dg2)
      call interp2d_dz_bsplines_core(coeffs_mirror, z_int/dg1, x_int/dg2, vz, nx, nz, dg1, dg2)
      if (kind_reg == 2) then
        gx = h*h*vx
        gz = h*h*vz
      else
        gx = 0.5_RPRE*h*h*sign(1.0_RPRE, vx)
        gz = 0.5_RPRE*h*h*sign(1.0_RPRE, vz)
        if (vx == 0.0_RPRE) gx = 0.0_RPRE
        if (vz == 0.0_RPRE) gz = 0.0_RPRE
      end if
      call folded_basis(x_int, nx, dg2, ik, Bk, dBk)
      do a1 = 1, 4
        if (ik(a1) == 0) cycle
        do b1 = 1, 4
          if (il(b1) == 0) cycle
          dRdw(il(b1),ik(a1)) = dRdw(il(b1),ik(a1)) + gx*dBk(a1)*Bl(b1) + gz*Bk(a1)*dBl(b1)
        end do
      end do
    end do
  end do

end subroutine reg_gradient

end module derivatives_tools

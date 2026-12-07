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

  len_xh = floor((xlim2-xlim1)/h) + 1.0
  len_zh = floor((zlim2-zlim1)/h) + 1.0
  nx_h = int(len_xh)
  nz_h = int(len_zh)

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

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), intent(out)                         :: fcost_tk

  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
  real (kind=RPRE)                                      :: Ixz1, Ixz2, w_acc1, w_acc2
  real (kind=RPRE)                                      :: x_int, z_int
  integer                                               :: i1, i2
  real (kind=RPRE)                                      :: len_xh, len_zh
  integer                                               :: nx_h, nz_h
  real (kind=RPRE)                                      :: row, col, vx, vz
  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror

  xlim1        = xLim(1)
  xlim2        = xLim(2)
  zlim1        = zLim(1)
  zlim2        = zLim(2)

  len_xh = floor((xlim2-xlim1)/h) + 1.0
  len_zh = floor((zlim2-zlim1)/h) + 1.0
  nx_h = int(len_xh)
  nz_h = int(len_zh)

  Ixz1=0.0
  Ixz2=0.0

  do i1=1,nz_h
    z_int = zlim1 + h*(i1-1)
    row = z_int/dg1

    do i2=1,nx_h
      x_int = xlim1 + h*(i2-1)
      col = x_int/dg2

      call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx, nx, nz, dg1, dg2)
      call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz, nx, nz, dg1, dg2)
      
      call sum_wij_tv_norm(coeffs_v, nz, nx, xlim1, zlim1, x_int, z_int, dg1, dg2, h,&
                           &w_acc1, w_acc2)

      Ixz1  = Ixz1 + h*h*(abs(w_acc1))
      Ixz2  = Ixz2 + h*h*(abs(w_acc2))

    end do
  end do

  fcost_tk = 0.5 * (Ixz1 + Ixz2)

end subroutine Jeval_tv_norm_all_h

subroutine sum_wij_tv_norm(coeffs_v, nz, nx, xlim1, zlim1, x_int, z_int, dg1, dg2, h,&
                           &w_acc1, w_acc2)

  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h, x_int, z_int
  real (kind=RPRE), intent(in)                          :: xlim1, zlim1
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), intent(out)                         :: w_acc1, w_acc2

  real (kind=RPRE)                                      :: xi, zj, wij
  real (kind=RPRE)                                      :: arg_i, arg_j
  real (kind=RPRE)                                      :: Bi, d1Bi, Bj, d1Bj
  integer                                               :: ii, jj

  w_acc1 = 0.0
  w_acc2 = 0.0

  do ii=1,nx
    xi=xlim1 + dg2*(ii-1)
    arg_i = (x_int-xi)/h
    Bi    = bspline(arg_i)
    d1Bi  = d1bspline(arg_i)/h

    do jj=1,nz
      zj=zlim1 + dg1*(jj-1)
      arg_j = (z_int-zj)/h
      Bj    = bspline(arg_j)
      d1Bj  = d1bspline(arg_j)/h

      wij = coeffs_v(jj,ii)

      w_acc1 = w_acc1 + wij*d1Bi*Bj
      w_acc2 = w_acc2 + wij*Bi*d1Bj
    end do
  end do

end subroutine sum_wij_tv_norm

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

subroutine tworays_grad_tikhonov(mk_2, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_2,&
                                 &nt_s, nt_r, flag_t_s, flag_t_r, h, lambda,&
                                 &dJdw, gk, d_calc, rt_ray_s, rt_ray_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt_s, nt_r, flag_t_s, flag_t_r
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt, h, lambda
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
  real (kind=RPRE), dimension(nz,nx)            :: dRdw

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

  call derivative_tikhonov_h(xLim,zLim,dg1,dg2,coeffs_v,nz,nx,h,dRdw)

  tsr    = ts+tr
  dJdts  = gk_s(4) + C(9)*(tsr-tsr_p)
  dJdtr  = gk_r(4) + C(9)*(tsr-tsr_p)
  dJdw   = dJdw_s + dJdw_r + lambda*dRdw
  
  gk = (/dJdx0_s+dJdx0_r, dJdz0_s+dJdz0_r, &
        &dJdtheta0_s, dJdtheta0_r, dJdts, dJdtr/)

  d_calc = (/xf_s,  zf_s,  xf_r,  zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tsr/)

end subroutine tworays_grad_tikhonov

subroutine tworays_grad_tv_norm(mk_2, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_2,&
                                &nt_s, nt_r, flag_t_s, flag_t_r, h, lambda,&
                                &dJdw, gk, d_calc, rt_ray_s, rt_ray_r)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                :: nz, nx
  integer, intent(in)                                :: nt_s, nt_r, flag_t_s, flag_t_r
  real (kind=RPRE), intent(in)                       :: dg1, dg2, dt, h, lambda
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
  real (kind=RPRE), dimension(nz,nx)            :: dRdw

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

  call derivative_tv_norm_h(xLim,zLim,dg1,dg2,coeffs_v,nz,nx,h,dRdw)

  tsr    = ts+tr
  dJdts  = gk_s(4) + C(9)*(tsr-tsr_p)
  dJdtr  = gk_r(4) + C(9)*(tsr-tsr_p)
  dJdw   = dJdw_s + dJdw_r + lambda*dRdw

  gk = (/dJdx0_s+dJdx0_r, dJdz0_s+dJdz0_r, &
        &dJdtheta0_s, dJdtheta0_r, dJdts, dJdtr/)

  d_calc = (/xf_s,  zf_s,  xf_r,  zf_r, &
            &pxf_s, pzf_s, pxf_r, pzf_r, &
            &tsr/)

end subroutine tworays_grad_tv_norm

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
  real (kind=RPRE), dimension(:), allocatable :: x_in, z_in
  integer                                     :: n_x, n_z, xx, zz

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

  dJdtheta0=mu4*rt_ad(nt,3)-mu3*rt_ad(nt,4)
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

  n_x = (xLim(2)-xLim(1))/dg2+1
  n_z = (zLim(2)-zLim(1))/dg1+1

  allocate(x_in(n_x))
  allocate(z_in(n_z))

  x_in(1)=xLim(1)
  do xx=2,n_x
    x_in(xx) = x_in(xx-1)+dg2
  end do

  z_in(1)=zLim(1)
  do zz=2,n_z
    z_in(zz) = z_in(zz-1)+dg1
  end do

  call derivative_bsplines_coeffs(rt_ad, nt, x_in, z_in, n_x, n_z, dg1, dg2, mu3, mu4, &
                                  &x0, z0, theta0, v0_tomo, dt, coeffs_v, nz, nx, dJdw)

  deallocate(x_in)
  deallocate(z_in)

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

  dJdtheta0=mu4*rt_ad(nt,3)-mu3*rt_ad(nt,4)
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

subroutine derivative_bsplines_coeffs(rt, len_ray, x_w, z_w, len_x, len_z, dg1, dg2, mu3, mu4, &
                                      &x0, z0, theta0, v0, dt, coeffs_v, nz, nx, &
                                      &dJdw)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  integer, intent(in)                                   :: len_ray, len_x, len_z
  real (kind=RPRE), intent(in)                          :: dg1, dg2, dt, mu3, mu4, x0, z0, theta0, v0
  real (kind=RPRE), dimension(len_ray,8), intent(in)    :: rt
  real (kind=RPRE), dimension(len_x), intent(in)        :: x_w
  real (kind=RPRE), dimension(len_z), intent(in)        :: z_w
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(len_z,len_x), intent(out) :: dJdw

  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2, xt, zt
  real (kind=RPRE)                                      :: A
  real (kind=RPRE)                                      :: v_aux,vx_aux,vz_aux,vxx_aux,vzz_aux,vxz_aux
  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
  real (kind=RPRE), dimension(len_ray)                  :: x_t, z_t, px_t, pz_t
  real (kind=RPRE), dimension(len_ray)                  :: lambda1_t, lambda2_t, lambda3_t, lambda4_t
  real (kind=RPRE), dimension(len_ray)                  :: v_t, vx_t, vz_t
  real (kind=RPRE)                                      :: xk, zl, I1, I2, I3, I4, Isum, I0
  real (kind=RPRE)                                      :: arg_k, Bk, d1Bk, arg_l, Bl, d1Bl, B0k, B0l
  real (kind=RPRE)                                      :: abs_k, abs_l
  integer                                               :: ii, kk, ll, nn, mm

  !Term for the derivative near to the source
  A=(mu3*sin(theta0)+mu4*cos(theta0))*(1/(v0**2))

  !Compute B-Splines coefficients
  call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

  xlim1        = x_w(1)
  xlim2        = x_w(len_x)
  zlim1        = z_w(1)
  zlim2        = z_w(len_z)

  !Determine outputs v, vx and vz
  mm=1
  do nn=len_ray,1,-1
    x_t(mm)       = rt(nn,1)
    z_t(mm)       = rt(nn,2)
    px_t(mm)      = rt(nn,3)
    pz_t(mm)      = rt(nn,4)
    lambda1_t(mm) = rt(nn,5)
    lambda2_t(mm) = rt(nn,6)
    lambda3_t(mm) = rt(nn,7)
    lambda4_t(mm) = rt(nn,8)
    xt=x_t(mm)
    zt=z_t(mm)
    if (xt <= xlim1) xt=xlim1+dg2
    if (xt >= xlim2) xt=xlim2
    if (zt <= zlim1) zt=zlim1+dg1
    if (zt >= zlim2) zt=zlim2

    call defvel(coeffs_mirror,nx,nz,xt,zt,dg1,dg2, v_aux,vx_aux,vz_aux,vxx_aux,vzz_aux,vxz_aux)
    v_t(mm)  = v_aux
    vx_t(mm) = vx_aux
    vz_t(mm) = vz_aux
    mm=mm+1
  end do

  !Computation of B-Splines derivatives
  do kk=1,len_x
    xk=x_w(kk)
    do ll=1,len_z
      zl=z_w(ll)

      I1=0.0
      I2=0.0
      I3=0.0
      I4=0.0
      do ii=1,len_ray
        arg_k=(x_t(ii)-xk)/dg2
        arg_l=(z_t(ii)-zl)/dg1

        abs_k = abs(arg_k)
        abs_l = abs(arg_l)

        if ( (abs_k .gt. 2.0) .or. (abs_l .gt. 2.0) ) then

        else
          Bk   = bspline(arg_k)
          d1Bk = d1bspline(arg_k)/dg2
          Bl   = bspline(arg_l)
          d1Bl = d1bspline(arg_l)/dg1

          I1=I1+dt*2.0*(lambda1_t(ii)*px_t(ii)*v_t(ii)*Bk*Bl)
          I2=I2+dt*2.0*(lambda2_t(ii)*pz_t(ii)*v_t(ii)*Bk*Bl)
          I3=I3+dt*lambda3_t(ii)*((1.0/v_t(ii))*d1Bk*Bl - (1.0/(v_t(ii)**2.0))*vx_t(ii)*Bk*Bl )
          I4=I4+dt*lambda4_t(ii)*((1.0/v_t(ii))*Bk*d1Bl - (1.0/(v_t(ii)**2.0))*vz_t(ii)*Bk*Bl )
        end if
      end do
      Isum=-I1-I2+I3+I4

      B0k = bspline((x0-xk)/dg2)
      B0l = bspline((z0-zl)/dg1)
      I0  = A*B0k*B0l

      dJdw(ll,kk)=I0+Isum
    end do
  end do

end subroutine derivative_bsplines_coeffs

subroutine derivative_tikhonov_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                                 &dRdw)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dRdw

  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
  real (kind=RPRE)                                      :: xk, zl
  real (kind=RPRE)                                      :: dRdwkl
  integer                                               :: kk, ll

  xlim1        = xLim(1)
  xlim2        = xLim(2)
  zlim1        = zLim(1)
  zlim2        = zLim(2)

  do ll=1,nz
    zl=zlim1 + dg1*(ll-1)
    do kk=1,nx
      xk=xlim1 + dg2*(kk-1)
      call derivative_tikhonov_core_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, xk, zl,&
                                      &dRdwkl)
      dRdw(ll,kk) = dRdwkl
    end do
  end do

end subroutine derivative_tikhonov_h

subroutine derivative_tikhonov_core_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, xk, zl,&
                                      &dRdwkl)
    use definitions
    use bsplines_interp_tools
    use ray_tracing_tools
    implicit none
    integer, intent(in)                                   :: nz, nx
    real (kind=RPRE), intent(in)                          :: dg1, dg2, h, xk, zl
    real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
    real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
    real (kind=RPRE), intent(out)                         :: dRdwkl

    real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
    real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
    real (kind=RPRE)                                      :: arg_k, arg_l, abs_k, abs_l
    real (kind=RPRE)                                      :: Bk, Bl, d1Bk, d1Bl
    real (kind=RPRE)                                      :: x_int, z_int
    real (kind=RPRE)                                      :: vx, vz, Ixz1, Ixz2
    integer                                               :: i1, i2
    real (kind=RPRE)                                      :: len_xh, len_zh
    integer                                               :: nx_h, nz_h
    real (kind=RPRE)                                      :: row, col

    xlim1        = xLim(1)
    xlim2        = xLim(2)
    zlim1        = zLim(1)
    zlim2        = zLim(2)

    len_xh = floor((xlim2-xlim1)/h) + 1.0
    len_zh = floor((zlim2-zlim1)/h) + 1.0
    nx_h = int(len_xh)
    nz_h = int(len_zh)

    call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

    !Computation of derivative
    Ixz1=0.0
    Ixz2=0.0

    do i1=1,nz_h
      z_int = zlim1 + h*(i1-1)
      arg_l = (z_int-zl)/dg1
      abs_l = abs(arg_l)
      Bl    = bspline(arg_l)
      d1Bl  = d1bspline(arg_l)/dg1
      row = z_int/dg1

      do i2=1,nx_h
        x_int = xlim1 + h*(i2-1)
        arg_k = (x_int-xk)/dg2
        abs_k = abs(arg_k)
        Bk    = bspline(arg_k)
        d1Bk  = d1bspline(arg_k)/dg2
        col = x_int/dg2

        if ( (abs_k .lt. 2.0) .and. (abs_l .lt. 2.0) ) then
          call interp2d_dx_bsplines_core(coeffs_mirror, row, col, vx, nx, nz, dg1, dg2)
          call interp2d_dz_bsplines_core(coeffs_mirror, row, col, vz, nx, nz, dg1, dg2)

          Ixz1  = Ixz1 + h*h*(vx)*d1Bk*Bl
          Ixz2  = Ixz2 + h*h*(vz)*Bk*d1Bl
        end if
      end do
    end do

    dRdwkl = (Ixz1 + Ixz2)

end subroutine derivative_tikhonov_core_h

subroutine derivative_tv_norm_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,&
                                &dRdw)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), dimension(nz,nx), intent(out)       :: dRdw

  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
  real (kind=RPRE)                                      :: xk, zl
  real (kind=RPRE)                                      :: dRdwkl
  integer                                               :: kk, ll

  xlim1        = xLim(1)
  xlim2        = xLim(2)
  zlim1        = zLim(1)
  zlim2        = zLim(2)

  do ll=1,nz
    zl=zlim1 + dg1*(ll-1)
    do kk=1,nx
      xk=xlim1 + dg2*(kk-1)
      call derivative_tv_norm_core_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, xk, zl,&
                                     &dRdwkl)
      dRdw(ll,kk) = dRdwkl
    end do
  end do

end subroutine derivative_tv_norm_h

subroutine derivative_tv_norm_core_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, xk, zl,&
                                     &dRdwkl)
  use definitions
  use bsplines_interp_tools
  use ray_tracing_tools
  implicit none
  integer, intent(in)                                   :: nz, nx
  real (kind=RPRE), intent(in)                          :: dg1, dg2, h, xk, zl
  real (kind=RPRE), dimension(2), intent(in)            :: xLim, zLim
  real (kind=RPRE), dimension(nz,nx), intent(in)        :: coeffs_v
  real (kind=RPRE), intent(out)                         :: dRdwkl

  real (kind=RPRE)                                      :: xlim1, xlim2, zlim1, zlim2
  real (kind=RPRE)                                      :: arg_k, arg_l
  real (kind=RPRE)                                      :: Bk, Bl, d1Bk, d1Bl
  real (kind=RPRE)                                      :: Ixz1, Ixz2
  real (kind=RPRE)                                      :: w_acc1, w_acc2, s_wacc1, s_wacc2, arg_s
  real (kind=RPRE)                                      :: x_int, z_int
  integer                                               :: i1, i2
  real (kind=RPRE)                                      :: len_xh, len_zh
  integer                                               :: nx_h, nz_h
  real (kind=RPRE)                                      :: row, col, vx, vz
  real (kind=RPRE), dimension(nz+3,nx+3)                :: coeffs_mirror
  real (kind=RPRE)                                      :: abs_k, abs_l

  arg_s        = 1.0

  xlim1        = xLim(1)
  xlim2        = xLim(2)
  zlim1        = zLim(1)
  zlim2        = zLim(2)

  len_xh = floor((xlim2-xlim1)/h) + 1.0
  len_zh = floor((zlim2-zlim1)/h) + 1.0
  nx_h = int(len_xh)
  nz_h = int(len_zh)

  !Computation of derivative

  Ixz1=0.0
  Ixz2=0.0

  do i1=1,nz_h
    z_int = zlim1 + h*(i1-1)
    arg_l = (z_int-zl)/h
    abs_l = abs(arg_l)
    Bl    = bspline(arg_l)
    d1Bl  = d1bspline(arg_l)/h
    do i2=1,nx_h
      x_int = xlim1 + h*(i2-1)
      arg_k = (x_int-xk)/h
      abs_k = abs(arg_k)
      Bk    = bspline(arg_k)
      d1Bk  = d1bspline(arg_k)/h

      if ( (abs_k .gt. 2.0) .or. (abs_l .gt. 2.0) ) then

      else

        call sum_wij_tv_norm(coeffs_v, nz, nx, xlim1, zlim1, x_int, z_int, dg1, dg2, h,&
                             &w_acc1, w_acc2)

        if (w_acc1==0) then
          s_wacc1 = 0.0
        else
          s_wacc1 = sign(arg_s, w_acc1)
        end if

        if (w_acc2==0) then
          s_wacc2 = 0.0
        else
          s_wacc2 = sign(arg_s, w_acc2)
        end if

        Ixz1  = Ixz1 + h*h*(s_wacc1)*d1Bk*Bl
        Ixz2  = Ixz2 + h*h*(s_wacc2)*Bk*d1Bl
      end if
    end do
  end do

  dRdwkl = 0.5 * (Ixz1 + Ixz2)

end subroutine derivative_tv_norm_core_h

end module derivatives_tools

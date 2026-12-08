! Gradient check of hpstomo: adjoint-state gradient (grad_reflection) vs central
! finite differences of the total misfit, for all event parameters and all
! B-spline velocity coefficients (including the grid boundary).
!
! Usage: mpirun -np 1 ./test_gradient [flag_reg] [lambda] [dt] [v]
!   flag_reg: 0 none, 1 total variation, 2 Tikhonov; lambda: regularisation weight;
!   dt: ray-tracing step (default 1e-3); v: print every event-parameter derivative.
! Build and run: cd src && make test
program test_gradient
use definitions
use bsplines_interp_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools
use mpi
implicit none
integer, parameter :: nev = 3
real(RPRE), parameter :: dg = 0.2_RPRE, h = 0.05_RPRE
real(RPRE) :: dt = 1.0e-3_RPRE
integer :: nz, nx, i, j, k, ie, flag_reg, mpierr, nargs
real(RPRE) :: lambda, J0, Jp, Jm, fd, eps, gmax, err, err_b, err_i, err_ray, f_mis, f_reg
real(RPRE), allocatable :: vgrid(:,:), w_true(:,:), w(:,:), wp(:,:), dJdw(:,:), wm(:,:)
real(RPRE), allocatable :: cm(:,:)
real(RPRE) :: xLim(2), zLim(2), C(9), d_pick(9,nev), m_true(6,nev), m(6,nev), g_vec(6,nev)
real(RPRE) :: misfit(9), d_calc(9), x, z, mp(6,nev)
integer :: cnt(1), dsp(1), c9(1), d9(1), cw(1), dw(1), c6(1), d6(1)
character(len=CLEN) :: outdir, arg
logical :: boundary, verbose, passed

call mpi_init(mpierr)
verbose = .false.
flag_reg = 0; lambda = 0.0_RPRE
nargs = command_argument_count()
if (nargs >= 1) then; call get_command_argument(1, arg); read(arg,*) flag_reg; end if
if (nargs >= 2) then; call get_command_argument(2, arg); read(arg,*) lambda; end if
if (nargs >= 3) then; call get_command_argument(3, arg); read(arg,*) dt; end if
if (nargs >= 4) verbose = .true.

nx = 19; nz = 10
xLim = [0.0_RPRE, (nx-1)*dg]; zLim = [0.0_RPRE, (nz-1)*dg]
allocate(vgrid(nz,nx), w_true(nz,nx), w(nz,nx), wp(nz,nx), wm(nz,nx), dJdw(nz,nx), cm(nz+3,nx+3))
do j = 1, nx
  do i = 1, nz
    x = (j-1)*dg; z = (i-1)*dg
    vgrid(i,j) = 1.5_RPRE + z + 0.3_RPRE*x + 0.4_RPRE*exp(-((x-1.9_RPRE)**2+(z-1.1_RPRE)**2)/(2*0.25_RPRE**2))
  end do
end do
call coeffs_bsplines_2d(vgrid, w_true, nx, nz)
C = [1/0.01_RPRE**2, 1/0.01_RPRE**2, 1/0.01_RPRE**2, 1/0.01_RPRE**2, &
     1/0.01_RPRE**2, 1/0.01_RPRE**2, 1/0.01_RPRE**2, 1/0.01_RPRE**2, 1/0.004_RPRE**2]

! true events (x0, z0, theta_s, theta_r, ts, tr): rays reach the surface near t
m_true(:,1) = [1.4_RPRE, 1.2_RPRE, 160*pi/180, 200*pi/180, 0.0_RPRE, 0.0_RPRE]
m_true(:,2) = [2.0_RPRE, 1.0_RPRE, 150*pi/180, 195*pi/180, 0.0_RPRE, 0.0_RPRE]
m_true(:,3) = [0.5_RPRE, 0.6_RPRE, 150*pi/180, 215*pi/180, 0.0_RPRE, 0.0_RPRE]
call mirrorW2d(w_true, cm, nx, nz)
do ie = 1, nev
  m_true(5,ie) = time_to_surface(m_true(1,ie), m_true(2,ie), m_true(3,ie))
  m_true(6,ie) = time_to_surface(m_true(1,ie), m_true(2,ie), m_true(4,ie))
  call raytracer_2rays(m_true(:,ie), nz, nx, w_true, dg, dg, dt, xLim, zLim, d_pick(:,ie))
end do
d_pick(9,:) = d_pick(9,:) + 0.002_RPRE          ! small traveltime perturbation

! current model: perturbed ray parameters and velocity
m = m_true
m(1,:) = m(1,:) + 0.004_RPRE; m(2,:) = m(2,:) - 0.003_RPRE
m(3,:) = m(3,:) + 0.002_RPRE; m(4,:) = m(4,:) - 0.003_RPRE
m(5,:) = m(5,:) + 0.0013_RPRE; m(6,:) = m(6,:) - 0.0011_RPRE
do j = 1, nx
  do i = 1, nz
    x = (j-1)*dg; z = (i-1)*dg
    w(i,j) = w_true(i,j) - 0.03_RPRE*exp(-((x-1.9_RPRE)**2+(z-1.1_RPRE)**2)/(2*0.3_RPRE**2)) &
             + 0.01_RPRE*sin(1.3_RPRE*x)*cos(0.7_RPRE*z)
  end do
end do

cnt = nev; dsp = 0; c9 = 9*nev; d9 = 0; cw = nz*nx*nev; dw = 0; c6 = 6*nev; d6 = 0
outdir = '.'
call mirrorW2d(w, cm, nx, nz)
call grad_reflection(xLim, zLim, dg, dg, dt, d_pick, C, nz, nx, 0, outdir, nev, w, cm, m, &
                     flag_reg, h, lambda, g_vec, dJdw, J0, f_mis, f_reg, misfit, 1, nev, 1, &
                     c6, d6, cnt, dsp, c9, d9, cw, dw)
print '(a,i2,a,es10.3,a,es14.6)', ' flag_reg =', flag_reg, '  lambda =', lambda, '  J =', J0

! finite differences, event parameters
eps = 1.0e-6_RPRE
err_ray = 0
do ie = 1, nev
  do k = 1, 6
    mp = m; mp(k,ie) = m(k,ie) + eps; Jp = total(mp, w)
    mp = m; mp(k,ie) = m(k,ie) - eps; Jm = total(mp, w)
    fd = (Jp - Jm)/(2*eps)
    err_ray = max(err_ray, abs(g_vec(k,ie) - fd)/max(abs(fd), 1.0e-8_RPRE))
    if (verbose) print '(a,i1,a,i1,3es14.5)', '   ev', ie, ' p', k, g_vec(k,ie), fd, abs(g_vec(k,ie) - fd)/max(abs(fd), 1.0e-8_RPRE)
  end do
end do
! finite differences, all velocity coefficients
gmax = maxval(abs(dJdw)); err_b = 0; err_i = 0
do j = 1, nx
  do i = 1, nz
    wp = w; wp(i,j) = w(i,j) + eps; Jp = total(m, wp)
    wm = w; wm(i,j) = w(i,j) - eps; Jm = total(m, wm)
    fd = (Jp - Jm)/(2*eps)
    err = abs(dJdw(i,j) - fd)/gmax
    boundary = (i <= 2 .or. i >= nz-1 .or. j <= 2 .or. j >= nx-1)
    if (boundary) then; err_b = max(err_b, err); else; err_i = max(err_i, err); end if
  end do
end do
print '(a,es10.3)', '  event parameters, max relative error           : ', err_ray
print '(a,es10.3)', '  velocity coefficients, interior (rel. max|g|)  : ', err_i
print '(a,es10.3)', '  velocity coefficients, boundary (rel. max|g|)  : ', err_b
! tolerances for dt = 1 ms (the errors decrease as dt^2)
passed = (err_ray < 5.0e-3_RPRE .and. max(err_i, err_b) < 1.0e-3_RPRE)
if (passed) then
  print *, ' RESULT: PASS'
else
  print *, ' RESULT: FAIL'
end if
call mpi_finalize(mpierr)
if (.not. passed) error stop 1   ! non-zero exit status, so that make test / CI fail

contains

real(RPRE) function total(mm, ww)
  real(RPRE), intent(in) :: mm(6,nev), ww(nz,nx)
  real(RPRE) :: dc(9), f, r
  integer :: e
  total = 0
  do e = 1, nev
    call raytracer_2rays(mm(:,e), nz, nx, ww, dg, dg, dt, xLim, zLim, dc)
    call Jeval_2rays(d_pick(:,e), dc, C, f)
    total = total + f
  end do
  if (flag_reg == 1) then
    call Jeval_tv_norm_all_h(xLim, zLim, dg, dg, ww, nz, nx, h, r); total = total + lambda*r
  else if (flag_reg == 2) then
    call Jeval_tikhonov_all_h(xLim, zLim, dg, dg, ww, nz, nx, h, r); total = total + lambda*r
  end if
end function total

real(RPRE) function time_to_surface(x0, z0, th)
  ! time at which the ray crosses z = 0 (bisection on the traced time)
  real(RPRE), intent(in) :: x0, z0, th
  real(RPRE) :: ta, tb, tm, dc(9), mm(6)
  integer :: it
  ta = 0.05_RPRE; tb = 2.0_RPRE
  do it = 1, 60
    tm = 0.5_RPRE*(ta+tb)
    mm = [x0, z0, th, th, tm, tm]
    call raytracer_2rays(mm, nz, nx, w_true, dg, dg, dt, xLim, zLim, dc)
    if (dc(2) > 0) then; ta = tm; else; tb = tm; end if
  end do
  time_to_surface = 0.5_RPRE*(ta+tb)
end function time_to_surface

end program test_gradient

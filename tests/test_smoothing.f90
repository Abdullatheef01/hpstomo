! Checks the smoothing operator used by flag_smooth_grad = 1:
!   S = A^-2 is symmetric, keeps constants, has nonnegative weights,
!   A*A inverts it, and dJ/du = S dJ/dw matches finite differences.
program test_smoothing
use definitions
use grad_loop_tools
implicit none
integer, parameter :: nz = 12, nx = 17
real (kind=RPRE) :: a(nz,nx), b(nz,nx), Sa(nz,nx), Sb(nz,nx), one(nz,nx), t(nz,nx)
real (kind=RPRE) :: u(nz,nx), w(nz,nx), gu(nz,nx), tmp(nz,nx), up(nz,nx), wp(nz,nx)
real (kind=RPRE) :: dx, dz, Lx, Lz, e_sym, e_one, e_inv, e_min, e_fd, Jp, Jm, eps
integer :: iz, ix
logical :: ok

dx = 0.2_RPRE; dz = 0.15_RPRE; Lx = 2*dx; Lz = 2*dz
call random_seed()
call random_number(a); call random_number(b); call random_number(t)

call smooth_S(a, nz, nx, dx, dz, Lx, Lz, Sa)
call smooth_S(b, nz, nx, dx, dz, Lx, Lz, Sb)
e_sym = abs(sum(Sa*b) - sum(a*Sb))/abs(sum(Sa*b))

one = 1.0_RPRE
call smooth_S(one, nz, nx, dx, dz, Lx, Lz, tmp)
e_one = maxval(abs(tmp - 1.0_RPRE))

call smooth_A(a, nz, nx, dx, dz, Lx, Lz, tmp)
call smooth_A(tmp, nz, nx, dx, dz, Lx, Lz, u)
call smooth_S(u, nz, nx, dx, dz, Lx, Lz, w)
e_inv = maxval(abs(w - a))

tmp = 0.0_RPRE; tmp(1,1) = 1.0_RPRE
call smooth_S(tmp, nz, nx, dx, dz, Lx, Lz, w)
e_min = minval(w)

! J(w) = 0.5 sum((w-t)^2) with w = S u
call random_number(u)
call smooth_S(u, nz, nx, dx, dz, Lx, Lz, w)
call smooth_S(w - t, nz, nx, dx, dz, Lx, Lz, gu)
eps = 1.0e-6_RPRE
e_fd = 0.0_RPRE
do ix = 1, nx, 4
  do iz = 1, nz, 3
    up = u; up(iz,ix) = up(iz,ix) + eps
    call smooth_S(up, nz, nx, dx, dz, Lx, Lz, wp); Jp = 0.5_RPRE*sum((wp-t)**2)
    up = u; up(iz,ix) = up(iz,ix) - eps
    call smooth_S(up, nz, nx, dx, dz, Lx, Lz, wp); Jm = 0.5_RPRE*sum((wp-t)**2)
    e_fd = max(e_fd, abs((Jp-Jm)/(2*eps) - gu(iz,ix))/maxval(abs(gu)))
  end do
end do

print '(a,es10.3)', '  symmetry  <Sa,b> vs <a,Sb>, rel. error : ', e_sym
print '(a,es10.3)', '  S*1 = 1, max error                     : ', e_one
print '(a,es10.3)', '  S*(A*A*w) = w, max error               : ', e_inv
print '(a,es10.3)', '  smallest weight of S (must be >= 0)    : ', e_min
print '(a,es10.3)', '  dJ/du vs finite differences, rel. error: ', e_fd
ok = e_sym < 1e-10 .and. e_one < 1e-10 .and. e_inv < 1e-10 .and. e_min > -1e-12 .and. e_fd < 1e-6
if (ok) then
  print *, ' RESULT: PASS'
else
  print *, ' RESULT: FAIL'
  error stop 1   ! non-zero exit status, so that make test / CI fail
end if
end program test_smoothing

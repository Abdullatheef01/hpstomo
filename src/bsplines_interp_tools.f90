module bsplines_interp_tools
implicit none

contains

! interp2d_bsplines: Subroutine that performs 2D interpolation with 4th order
!                    B-Splines in a matrix.
!
! Calling:
!
! call interp2d_bsplines(s, rate1, rate2, s_interp, nx, nz, M, N, coeffs)
!
!  INPUT
!      s    : (real) input matrix to be interpolated
!      rate1: (integer) interpolation factor in the z dimension (matirx rows)
!      rate2: (integer) interpolation factor in the x dimension (matirx columns)
!      nx   : (integer) length of the z dimension in the input matrix
!      nz   : (integer) length of the x dimension in the input matrix
!      M    : (integer) length of the z dimension in the output matrix
!      N    : (integer) length of the z dimension in the output matrix
!
!
!  OUTPUT
!      s_interp: (real) output interpolated matrix
!      coeffs  : (real) B-Spline coefficients used in the interpolation
!
subroutine interp2d_bsplines(s, rate1, rate2, s_interp, nx, nz, M, N, coeffs)
  use definitions
  implicit none
  integer, intent(in)                             :: rate1, rate2, nx, nz, M, N
  real (kind=RPRE), dimension(nz,nx), intent(in)  :: s
  real (kind=RPRE), dimension(M,N), intent(out)   :: s_interp
  real (kind=RPRE), dimension(nz,nx),intent(out)  :: coeffs
  real (kind=RPRE), dimension(:,:), allocatable   :: coeffs_mirror
  real (kind=RPRE)                                :: s_interp_out, row, col
  integer                                         :: m1, n1

  allocate(coeffs_mirror(nz+3,nx+3))

  call coeffs_bsplines_2d(s, coeffs, nx, nz)
  call mirrorW2d(coeffs, coeffs_mirror, nx, nz)

  do m1=1,M
    row = (real(m1,RPRE)-1.0_RPRE)/real(rate1,RPRE)
    do n1=1,N
      col = (real(n1,RPRE)-1.0_RPRE)/real(rate2,RPRE)
      call interp2d_bsplines_core(coeffs_mirror, row, col, &
                            &s_interp_out, nx, nz)
      s_interp(m1,n1) = s_interp_out
    end do
  end do

  deallocate(coeffs_mirror)

end subroutine interp2d_bsplines

! interp2d_bsplines_core: Subroutine that performs the core operations for the
!                         2D interpolation with 4th order B-Splines.
!
! Calling:
!
! call interp2d_bsplines_core(coeffs_mirror, row, col, interp_value, nx, nz)
!
!  INPUT
!      coeffs_mirror: (real) matrix with the B-Spline coefficients after mirror
!                            operation for edge treatment
!      row          : (real) value corresponding to the interpolation position in the z dimension
!      col          : (real) value corresponding to the interpolation position in the x dimension
!      nx           : (integer) length of the z dimension in the B-Spline coefficients
!                               matrix, before mirror
!      nz           : (integer) length of the x dimension in the B-Spline coefficients
!                               matrix, before mirror
!
!
!  OUTPUT
!      interp_value: (real) scalar with the interpolated value
!
subroutine interp2d_bsplines_core(coeffs_mirror, row, col, interp_value,&
                                  &nx, nz)
  use definitions
  implicit none
  integer, intent(in)                                :: nx, nz
  real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(out)                      :: interp_value
  real (kind=RPRE), intent(in)                       :: row, col
  integer                                            :: k, l, kc, lc
  real(kind=RPRE), dimension(4)                      :: bsp_row
  real(kind=RPRE), dimension(4)                      :: bsp_col

  k  = floor(row)
  l  = floor(col)
  kc = k+1
  lc = l+1

  bsp_row(1) = bspline(row-k+1)
  bsp_row(2) = bspline(row-k+0)
  bsp_row(3) = bspline(row-k-1)
  bsp_row(4) = bspline(row-k-2)
  bsp_col(1) = bspline(col-l+1)
  bsp_col(2) = bspline(col-l+0)
  bsp_col(3) = bspline(col-l-1)
  bsp_col(4) = bspline(col-l-2)

  interp_value = &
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

end subroutine interp2d_bsplines_core

! coeffs_bsplines_2d: Subroutine that computes the matrix with the 4th order
!                     B-Splines coefficients.
!
! Calling:
!
! call coeffs_bsplines_2d(s, coeffs, nx, nz)
!
!  INPUT
!      s : (real) input matrix to be interpolated
!      nx: (integer) length of the z dimension in the input matrix
!      nz: (integer) length of the x dimension in the input matrix
!
!
!  OUTPUT
!      coeffs: (real) matrix with the B-Splines coefficients
!
subroutine coeffs_bsplines_2d(s, coeffs, nx, nz)
  use definitions
  implicit none
  integer, intent(in)                             :: nx, nz
  real (kind=RPRE), dimension(nz,nx), intent(in)  :: s
  real (kind=RPRE), dimension(nz,nx), intent(out) :: coeffs

  call directFilter2d(s, coeffs, nz, nx)

end subroutine coeffs_bsplines_2d

! directFilter2d: Subroutine that performs the 2D filtering operation
!                 to obtain the 2D B-Splines coefficients matrix.
!
! Calling:
!
! call directFilter2d(img, coeffs, nz, nx)
!
!  INPUT
!      img: (real) input matrix to be interpolated
!      nx : (integer) length of the z dimension in the input matrix
!      nz : (integer) length of the x dimension in the input matrix
!
!
!  OUTPUT
!      coeffs: (real) matrix with the B-Splines coefficients
!
subroutine directFilter2d(img, coeffs, nz, nx)
  use definitions
  implicit none
  integer, intent(in)                             :: nx, nz
  real (kind=RPRE), dimension(nz,nx), intent(in)  :: img
  real (kind=RPRE), dimension(nz,nx), intent(out) :: coeffs
  integer                                         :: i, j
  real (kind=RPRE), dimension(:), allocatable     :: row
  real (kind=RPRE), dimension(:), allocatable     :: filt_row
  real (kind=RPRE), dimension(:), allocatable     :: col
  real (kind=RPRE), dimension(:), allocatable     :: filt_col

  allocate(row(nx))
  allocate(filt_row(nx))
  allocate(col(nz))
  allocate(filt_col(nz))

  !initialize coeffs
  do i = 1, nz
    do j = 1, nx
      coeffs(i,j) = 0.0
    end do
  end do

  !#################### filtrations along z ##################
  do i=1,nz
    row = img(i,:)
    call directFilter1d(row, filt_row, nx)
    do j=1,nx
      coeffs(i,j) = filt_row(j)
    end do
  end do
  !#################### filtrations along z ##################

  !#################### filtrations along x ##################
  do j=1,nx
    col = coeffs(:,j)
    call directFilter1d(col, filt_col, nz)
    do i=1,nz
      coeffs(i,j) = filt_col(i)
    end do
  end do
  !#################### filtrations along x ##################

  deallocate(row)
  deallocate(filt_row)
  deallocate(col)
  deallocate(filt_col)

end subroutine directFilter2d

! directFilter1d: Subroutine that performs the 1D filtering operation
!                 to obtain the B-Splines coefficients.
!
! Calling:
!
! call directFilter1d(s, cminus, nfil)
!
!  INPUT
!      s   : (real) input vector to be filtered
!      nfil: (integer) length of the input and output vectors
!
!
!  OUTPUT
!      cminus: (real) output filtered vector
!
subroutine directFilter1d(s, cminus, nfil)
  use definitions
  implicit none
  integer, intent(in)                            :: nfil
  real (kind=RPRE), dimension(nfil), intent(in)  :: s
  real (kind=RPRE), dimension(nfil), intent(out) :: cminus
  real (kind=RPRE), dimension(:), allocatable    :: cplus
  real (kind=RPRE)                               :: z1, sum0
  integer                                        :: k

  allocate(cplus(nfil))

  z1   = -2.0_RPRE + sqrt(3.0_RPRE)
  sum0 = 0.0

  do k=1,nfil
    cplus(k)=0.0
    cminus(k)=0.0
    sum0 = sum0 + 6.0*s(k)*(z1**(k-1))
  end do
  cplus(1) = sum0

  do k=2,nfil
    cplus(k) = 6.0*s(k) + z1*cplus(k-1)
  end do

  cminus(nfil) = (z1/((z1**2)-1.0))*(cplus(nfil) + z1*cplus(nfil-1))
  do k=nfil-1,1,-1
    cminus(k) = z1*(cminus(k+1)-cplus(k))
  end do

  deallocate(cplus)

end subroutine directFilter1d

! mirrorW2d: Subroutine that performs mirror operation, used for edges treatment
!            in the obtaintion of the 2D B-Splines coefficients matrix.
!
! Calling:
!
! call mirrorW2d(s, s_mirror, nx, nz)
!
!  INPUT
!      img: (real) input matrix
!      nx : (integer) length of the z dimension in the input matrix
!      nz : (integer) length of the x dimension in the input matrix
!
!
!  OUTPUT
!      s_mirror: (real) output matrix after mirror operation
!
subroutine mirrorW2d(s, s_mirror, nx, nz)
  use definitions
  implicit none
  integer, intent(in)                                 :: nx, nz
  real (kind=RPRE), dimension(nz,nx), intent(in)      :: s
  real (kind=RPRE), dimension(nz+3,nx+3), intent(out) :: s_mirror
  integer                                             :: N, M

  M=nz+3
  N=nx+3
  s_mirror(:,:) = 0.0
  
  s_mirror(2:M-2,2:N-2) = s(:,:)

  !########## mirror rows  1 and M-1 ################
  s_mirror(1,2:N-2) = s(2,:);
  s_mirror(M-1,2:N-2) = s(nz-1,:);

  !########## mirror columns 1 and  N-1 ##############
  s_mirror(2:M-2,1) = s(:,2);
  s_mirror(2:M-2,N-1) = s(:,nx-1);

  !########## edges treatment ########################

  s_mirror(1,1) = s(2,2)
  s_mirror(1,N-1) = s(2,nx-1)
  s_mirror(M-1,1) = s(nz-1,2)
  s_mirror(M-1,N-1) = s(nz-1,nx-1)

end subroutine mirrorW2d

! folded_basis: B-spline basis functions (and first derivatives) of the
!               coefficients that influence the position u, along one axis.
!
! The velocity is evaluated with mirrored coefficients (mirrorW2d): the ghost
! node at -dg repeats the coefficient of node 2 (1-based) and the ghost node at
! n*dg repeats the coefficient of node n-1; the next ghost node is zero. The
! derivative of the velocity with respect to those coefficients therefore has
! two contributions (direct node + ghost node). This routine returns the
! (1-based) coefficient index of each of the four contributing nodes, with the
! ghost nodes folded onto the coefficient they repeat (an index may appear
! twice), together with B((u - u_j)/dg) and dB/du. Unused entries have idx = 0.
!
! Calling:
!
! call folded_basis(u, n, dg, idx, B, dB)
!
subroutine folded_basis(u, n, dg, idx, B, dB)
  use definitions
  implicit none
  real (kind=RPRE), intent(in)                :: u, dg
  integer, intent(in)                         :: n
  integer, dimension(4), intent(out)          :: idx
  real (kind=RPRE), dimension(4), intent(out) :: B, dB
  real (kind=RPRE)                            :: r
  integer                                     :: j, k, q

  r = u/dg
  k = floor(r)
  do q = 1, 4
    j = k - 2 + q                       ! 0-based node index: k-1, k, k+1, k+2
    B(q)  = bspline(r - real(j,RPRE))
    dB(q) = d1bspline(r - real(j,RPRE))/dg
    if (j >= 0 .and. j <= n-1) then
      idx(q) = j + 1
    else if (j == -1) then
      idx(q) = 2                        ! ghost node repeats coefficient 2
    else if (j == n) then
      idx(q) = n - 1                    ! ghost node repeats coefficient n-1
    else
      idx(q) = 0                        ! zero ghost coefficient
    end if
  end do

end subroutine folded_basis

! interp1d_bsplines: Subroutine that performs 1D interpolation with 4th order
!                    B-Splines in a matrix.
!
! Calling:
!
! call interp1d_bsplines(s, n_in, rate, s_interp, n_out, coeffs)
!
!  INPUT
!      s     : (real) input vector to be interpolated
!      n_in  : (integer) length of the input vector
!      rate  : (integer) interpolation factor
!      n_out : (integer) length of the output vector
!
!
!  OUTPUT
!      s_interp: (real) output interpolated vector
!      coeffs  : (real) B-Spline coefficients used in the interpolation
!
subroutine interp1d_bsplines(s, n_in, rate, s_interp, n_out, coeffs)
  use definitions
  implicit none
  integer, intent(in)                             :: n_in, rate, n_out
  real (kind=RPRE), dimension(n_in), intent(in)   :: s
  real (kind=RPRE), dimension(n_out), intent(out) :: s_interp
  real (kind=RPRE), dimension(n_in), intent(out)  :: coeffs
  real (kind=RPRE), dimension(:), allocatable     :: coeffs_mirror
  real (kind=RPRE)                                :: s_interp_aux
  real (kind=RPRE)                                :: interp_factor
  integer                                         :: k
  integer                                         :: n_mirror

  allocate(coeffs_mirror(n_in+3))

  n_mirror=n_in+3

  call coeffs_bsplines(s, n_in, coeffs)
  call mirrorW1d(coeffs, coeffs_mirror, n_in)

  do k=1,n_out
    interp_factor=(k-1)*(1.0/rate)
    call interp1d_bsplines_core(coeffs_mirror, n_mirror,&
                                            &interp_factor, s_interp_aux)
    s_interp(k)=s_interp_aux
  end do

  deallocate(coeffs_mirror)

end subroutine interp1d_bsplines

! interp1d_bsplines_core: Subroutine that performs the core operations for the
!                         1D interpolation with 4th order B-Splines.
!
! Calling:
!
! call interp1d_bsplines_core(coeffs_mirror, n_mirror, x1, y1)
!
!  INPUT
!      coeffs_mirror: (real) vector with the B-Spline coefficients after mirror
!                            operation for edge treatment
!      n_mirror     : (integer) length of the z dimension in the B-Spline coefficients
!                               matrix, after mirror
!      x1           : (real) value corresponding to the interpolation position
!
!
!  OUTPUT
!      y1: (real) scalar with the interpolated value
!
subroutine interp1d_bsplines_core(coeffs_mirror, n_mirror, x1, y1)
  use definitions
  implicit none
  integer, intent(in)                               :: n_mirror
  real (kind=RPRE), dimension(n_mirror), intent(in) :: coeffs_mirror
  real (kind=RPRE), intent(in)                      :: x1
  real (kind=RPRE), intent(out)                     :: y1
  real (kind=RPRE)                                  :: ytemp
  real (kind=RPRE)                                  :: bspline_temp
  integer                                           :: k1, ii

  k1 = floor(x1)
  y1=0.0
  ytemp=0.0
  do ii=k1,k1+3
    bspline_temp = bspline(x1-ii+1)
    ytemp = coeffs_mirror(ii+1)*bspline_temp
    y1=y1+ytemp
  end do

end subroutine interp1d_bsplines_core

! coeffs_bsplines: Subroutine that computes the vector with the 1D
!                  4th order B-Splines coefficients.
!
! Calling:
!
! call coeffs_bsplines(s, n_in, coeffs)
!
!  INPUT
!      s   : (real) input vector to be interpolated
!      n_in: (integer) length of the input vector
!
!
!  OUTPUT
!      coeffs: (real) vector with the B-Splines coefficients
!
subroutine coeffs_bsplines(s, n_in, coeffs)
  use definitions
  implicit none
  integer, intent(in)                             :: n_in
  real (kind=RPRE), dimension(n_in), intent(in)   :: s
  real (kind=RPRE), dimension(n_in), intent(out)  :: coeffs

  call directFilter1d(s, coeffs, n_in)

end subroutine coeffs_bsplines

! mirrorW1d: Subroutine that performs mirror operation, used for edges treatment
!            in the obtaintion of the 1D B-Splines coefficients vector.
!
! Calling:
!
! call mirrorW1d(s,s_mirror,n_s)
!
!  INPUT
!      s   : (real) input vector
!      n_s : (integer) length of the input vector
!
!
!  OUTPUT
!      s_mirror: (real) output vector after mirror operation
!
subroutine mirrorW1d(s,s_mirror,n_s)
  use definitions
  implicit none
  integer, intent(in)                             :: n_s
  real (kind=RPRE), dimension(n_s), intent(in)    :: s
  real (kind=RPRE), dimension(n_s+3), intent(out) :: s_mirror
  integer                                         :: n_mirror

  n_mirror = n_s+3

  s_mirror(1)            = s(2)
  s_mirror(2:n_mirror-2) = s
  s_mirror(n_mirror-1)   = s(n_s-1)

end subroutine mirrorW1d

! bspline: Function that computes the discrete 4th order B-Spline of a value
!          in the interval [-2,2]
!
! Calling:
!
! y = bspline(x)
!
!  INPUT
!      y : (real) b-spline value of x
!
!
!  OUTPUT
!      x : (real) input value in the interval [-2, 2]
!
real(kind=8) function bspline(x)
  use definitions
  implicit none
  real(kind=RPRE), intent(in) :: x
  real(kind=RPRE)             :: abs_x

  abs_x = abs(x)

  if ((abs_x>=0.0) .and. (abs_x< 1.0)) then
    bspline = 2.0_RPRE/3.0_RPRE - abs_x**2 + (abs_x**3)/2.0_RPRE
  else if ((abs_x>=1.0) .and. (abs_x< 2.0)) then
    bspline = ((2.0_RPRE-abs_x)**3)/6.0_RPRE
  else if (abs_x >=2.0) then
    bspline = 0.0
  endif

end function bspline

! d1bspline: Function that computes the first derivative of a value in the interval
!            [-2,2], with the use of discrete 4th order B-Splines
!
! Calling:
!
! y = d1bspline(x)
!
!  INPUT
!      y : (real) 1st derivative of x
!
!
!  OUTPUT
!      x : (real) input value in the interval [-2, 2]
!
real(kind=8) function d1bspline(x)
  use definitions
  implicit none
  real(kind=RPRE), intent(in) :: x
  real(kind=RPRE)             :: abs_x

  abs_x = abs(x)

  if ((abs_x>=0.0) .and. (abs_x< 1.0)) then
    d1bspline = 0.5*x*(3.0*abs_x-4.0)
  else if ((abs_x>=1.0) .and. (abs_x< 2.0)) then
    d1bspline = (-x*((2.0-abs_x)**2))/(2.0*abs_x)
  else if (abs_x >=2.0) then
    d1bspline = 0.0
  endif

end function d1bspline

! d2bspline: Function that computes second derivative of a value in the interval
!            [-2,2], with the use of discrete 4th order B-Splines
!
! Calling:
!
! y = d2bspline(x)
!
!  INPUT
!      y : (real) 2nd derivative of x
!
!
!  OUTPUT
!      x : (real) input value in the interval [-2, 2]
!
real(kind=8) function d2bspline(x)
  use definitions
  implicit none
  real(kind=RPRE), intent(in) :: x
  real(kind=RPRE)             :: abs_x

  abs_x = abs(x)

  if (abs_x==0.0) then
    d2bspline=-2.0
  else if ((abs_x>0.0) .and. (abs_x< 1.0)) then
    d2bspline = (3.0*(x**2))/abs_x - 2.0
  else if ((abs_x>=1.0) .and. (abs_x< 2.0)) then
    d2bspline = 2.0-abs_x
  else if (abs_x >=2.0) then
    d2bspline = 0.0
  endif

end function d2bspline

end module bsplines_interp_tools

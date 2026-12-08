module grad_tomo_lbfgs
implicit none

contains

subroutine opt_lbfgs_b(m0_vec,data_pick,coeffs_v_in,nmodel,npicks,dt,dg1,dg2,&
                       &nz,nx,nz_in,nx_in,factr_in,pgtol_in,Lmin,Lmax,C,outdata_dir,&
                       &factor1,factor2,h,lambda,flag_reg,flag_debug_files,&
                       &flag_smooth_grad, L_x, L_z, iter_max,&
                       &flag_bounded, v_down, v_up,&
                       &coeffs_v_out, m_out, g_out, niter_out)

use definitions
use checkio_tools
use bsplines_interp_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools
use mpi
implicit none

character(len = CLEN), intent(in)                  :: outdata_dir
real (kind=RPRE), intent(in)                       :: dg1, dg2, dt, h, lambda
real (kind=RPRE), intent(in)                       :: factr_in, pgtol_in, v_down, v_up
real (kind=RPRE), dimension(4), intent(in)         :: Lmin, Lmax
real (kind=RPRE), dimension(9,npicks), intent(in)  :: data_pick
real (kind=RPRE), dimension(6,npicks), intent(in)  :: m0_vec
real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v_in
real (kind=RPRE), dimension(9), intent(in)         :: C
integer, intent(in)                                :: iter_max, nmodel
integer, intent(in)                                :: npicks
integer, intent(in)                                :: nz, nx, nz_in, nx_in
integer, intent(in)                                :: factor1, factor2
integer, intent(in)                                :: flag_reg
integer, intent(in)                                :: flag_debug_files
integer, intent(in)                                :: flag_smooth_grad, L_x, L_z
integer, intent(in)                                :: flag_bounded
real (kind=RPRE), dimension(nz,nx), intent(out)    :: coeffs_v_out
real (kind=RPRE), dimension(nmodel), intent(out)   :: m_out, g_out
integer, intent(out)                               :: niter_out

! Working variables
integer                                       :: ii, kk
integer                                       :: flag_plot_ray
integer                                       :: nz_vmodel, nx_vmodel
real (kind=RPRE), dimension(2)                :: xLim, zLim
real (kind=RPRE), dimension(nz,nx)            :: coeffs_v, dJdw_aux, dJdw_smooth
real (kind=RPRE), dimension(nz+3,nx+3)        :: coeffs_mirror
real (kind=RPRE), dimension(9)                :: misfit_data_aux
real (kind=RPRE)                              :: fcost_aux
real (kind=RPRE)                              :: f_mis, f_reg
real (kind=RPRE)                              :: Lx, Lz
real (kind=RPRE), dimension(:,:), allocatable :: m_vec, g_vec !(6,npicks)
real (kind=RPRE), dimension(:,:), allocatable :: v_write
real (kind=RPRE)                              :: v_lb, v_ub
character(len = CLEN)                         :: filename_write
real (kind=RPRE), dimension(:), allocatable   :: v_low, v_high
integer                                       :: n_coeffs
! needed for MPI
integer, dimension(:), allocatable :: fcost_recvcounts
integer, dimension(:), allocatable :: fcost_displs
integer, dimension(:), allocatable :: misfit_data_sum_recvcounts
integer, dimension(:), allocatable :: misfit_data_sum_displs
integer, dimension(:), allocatable :: dJdw_recvcounts
integer, dimension(:), allocatable :: dJdw_displs
integer, dimension(:), allocatable :: g_vec_recvcounts
integer, dimension(:), allocatable :: g_vec_displs
integer                            :: idxStart, idxEnd

! L-BFGS-B variables
integer,  parameter    :: m = 5, iprint = 1
integer,  parameter    :: dp = kind(1.0d0)
real(dp)               :: factr, pgtol

character(len=60)      :: task, csave
logical                :: lsave(4)
integer                :: isave(44)
real(dp)               :: f
real(dp)               :: dsave(29)
integer,  allocatable  :: nbd(:), iwa(:)
real(dp), allocatable  :: x(:), l(:), u(:), g(:), wa(:)
integer                :: n
integer                                     :: end_m
real (kind=RPRE), dimension(:), allocatable :: P_vec, x_tilde, g_tilde

integer :: rank, mpierr !mpi vars
integer :: size

call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)
call mpi_comm_size(MPI_COMM_WORLD, size, mpierr)

factr = factr_in
pgtol = pgtol_in

n =  nmodel
n_coeffs  = nz*nx
nz_vmodel = factor1*nz - (factor1-1)
nx_vmodel = factor2*nx - (factor2-1)

allocate ( nbd(n), x(n), l(n), u(n), g(n) )
allocate ( v_low(n_coeffs), v_high(n_coeffs) )
allocate ( iwa(3*n) )
allocate ( wa(2*m*n + 5*n + 11*m*m + 8*m) )
allocate ( g_vec(6, npicks) )
allocate ( m_vec(6, npicks) )
allocate ( v_write(nz_in,nx_in) )

! x and z limits for ray tracing
xLim = [ Lmin(1), Lmax(1) ]
zLim = [ Lmin(2), Lmax(2) ]

! Lower and upper bounds for the velocity coefficients
v_lb = v_down
v_ub = v_up

v_low  = v_lb
v_high = v_ub

do ii=1,6*npicks,6
  l(ii:ii+6-1) = [Lmin(1), Lmin(2), Lmin(3), Lmin(3), Lmin(4), Lmin(4)]
  u(ii:ii+6-1) = [Lmax(1), Lmax(2), Lmax(3), Lmax(3), Lmax(4), Lmax(4)]
end do
l(6*npicks+1:nmodel) = v_low
u(6*npicks+1:nmodel) = v_high

! Lower and upper bounds
! (nbd of the velocity coefficients was never set, so L-BFGS-B read
!  uninitialised values for them)
if (flag_bounded == 1) then
     nbd(1:n)=2 !lower and upper, ray parameters and velocity coefficients
else
     nbd(1:n)=0 !unbounded
end if

! Control flags
flag_plot_ray = flag_debug_files

! Gradient smooth filter size
Lx = L_x*dg2
Lz = L_z*dg1

! Input data
! With flag_smooth_grad = 1 the velocity part of x is u, and the
! coefficients are w = w0 + S (u - w0) (S from smooth_S in grad_loop_tools),
! so the start point u0 = w0 gives exactly the initial model.
if (flag_smooth_grad == 0 .or. flag_smooth_grad == 1) then
     x = (/ [m0_vec], [coeffs_v_in] /)
else
     if (rank == 0) print *, ' *****   ERROR: flag_smooth_grad must be 0 or 1   *****'
     call mpi_abort(MPI_COMM_WORLD, 1, mpierr)
end if
g = 0.0

! calculate number of elements and indexes to be used in a call for mpi_allgatherv.
allocate(fcost_recvcounts(size))
allocate(fcost_displs(size))
allocate(misfit_data_sum_recvcounts(size))
allocate(misfit_data_sum_displs(size))
allocate(dJdw_recvcounts(size))
allocate(dJdw_displs(size))
allocate(g_vec_recvcounts(size))
allocate(g_vec_displs(size))

fcost_recvcounts(:) = npicks/size
fcost_recvcounts(size) = npicks - npicks/size*(size-1)

do ii=1,size
     fcost_displs(ii) = npicks/size*(ii-1) ! each one will be displaced by this value with respect to the target array.
end do
misfit_data_sum_recvcounts = 9*fcost_recvcounts
g_vec_recvcounts = 6*fcost_recvcounts
dJdw_recvcounts = nz*nx*fcost_recvcounts
misfit_data_sum_displs = 9*fcost_displs
g_vec_displs = 6*fcost_displs
dJdw_displs = nz*nx*fcost_displs

idxStart = fcost_displs(rank+1) + 1
idxEnd = idxStart + fcost_recvcounts(rank+1) - 1

! We start the iteration by initializing task.
task = 'START'

!The beginning of the loop
if (rank == 0) then
     open(unit=8000,file=trim(outdata_dir)//'/'//'fcost_bfgs.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
     open(unit=8001,file=trim(outdata_dir)//'/'//'fcost_misfit.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
     open(unit=8002,file=trim(outdata_dir)//'/'//'fcost_reg.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
     open(unit=8003,file=trim(outdata_dir)//'/'//'misfit_data.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
end if

ii=0
kk=1
do while(task(1:2).eq.'FG'.or.task.eq.'NEW_X'.or. task.eq.'START')

     ! This is the call to the L-BFGS-B code.
     if (rank == 0) then
          call setulb (n, m, x, l, u, nbd, f, g, factr, pgtol, &
                       wa, iwa, task, iprint,&
                       csave, lsave, isave, dsave)
     end if
     call mpi_bcast(x, n, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     call mpi_bcast(f, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     call mpi_bcast(g, n, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     ! only rank 0 runs L-BFGS-B, so its work arrays (wa, iwa, csave, lsave,
     ! isave, dsave) stay there; the other ranks need x and task only
     call mpi_bcast(task, 60, MPI_CHARACTER, 0, MPI_COMM_WORLD, mpierr)

     if (task(1:2) .eq. 'FG') then
          ! Define ray starting points for the model parameter variables
          m_vec = reshape(x(1:6*npicks), (/6,npicks/), order=(/1, 2/))
          
          ! B-Spline coefficients used for gradient computation
          coeffs_v = reshape(x(6*npicks+1:nmodel), (/nz,nx/), order=(/1, 2/))
          if (flag_smooth_grad == 1) then
               call smooth_S(coeffs_v - coeffs_v_in, nz, nx, dg2, dg1, Lx, Lz, dJdw_smooth)
               coeffs_v = coeffs_v_in + dJdw_smooth
          end if
          call mirrorW2d(coeffs_v, coeffs_mirror, nx, nz)

          ! Computation of gradient with ray tracing and evaluation of fcost for npicks
          call grad_reflection(xLim,zLim,dg1,dg2,dt,data_pick,C,nz,nx,flag_plot_ray,outdata_dir,&
                               &npicks,coeffs_v,coeffs_mirror,m_vec,flag_reg,h,lambda,&
                               &g_vec,dJdw_aux,fcost_aux,f_mis,f_reg,misfit_data_aux,idxStart,idxEnd,size,&
                               &g_vec_recvcounts,g_vec_displs,fcost_recvcounts,fcost_displs,&
                               &misfit_data_sum_recvcounts,misfit_data_sum_displs,&
                               &dJdw_recvcounts,dJdw_displs)

          if (flag_smooth_grad == 0) then
               g = (/ [g_vec], [dJdw_aux] /)
          else
               ! chain rule: dJ/du = S^T dJ/dw = S dJ/dw
               call smooth_S(dJdw_aux, nz, nx, dg2, dg1, Lx, Lz, dJdw_smooth)
               g = (/ [g_vec], [dJdw_smooth] /)
          end if
          f = fcost_aux

     end if

     if (task .eq. 'NEW_X') then
          ii=ii+1
          if (rank == 0) then
               write(8000) f
               write(8001) f_mis
               write(8002) f_reg
               write(8003) misfit_data_aux

               !print*, 'f = ', f
               !print*, 'f_mis = ', f_mis
               !print*, 'f_reg = ', f_reg

               if (flag_debug_files==1) then
                    filename_write = trim(outdata_dir)//'/output_iterations/'//'outmodel_iter_' // trim(str(ii)) // '.bin'
                    open(unit=9000,file=filename_write,form='UNFORMATTED',&
                              &status='REPLACE',action='READWRITE',access="stream")
                    write(9000) [m_vec]
                    close(9000)

                    filename_write = trim(outdata_dir)//'/output_iterations/'//'dJdw_iter_' // trim(str(ii)) // '.bin'
                    open(unit=9000,file=filename_write,form='UNFORMATTED',&
                              &status='REPLACE',action='READWRITE',access="stream")
                    write(9000) [dJdw_aux]
                    close(9000)

                    filename_write = trim(outdata_dir)//'/output_iterations/'//'coeffs_iter_' // trim(str(ii)) // '.bin'
                    open(unit=9000,file=filename_write,form='UNFORMATTED',&
                              &status='REPLACE',action='READWRITE',access="stream")
                    write(9000) [coeffs_v]
                    close(9000)

                    ! Call the subroutine to interpolate the output data
                    call interp2d_bsplines_coeffs_full(factor1, factor2, nx, nz, nz_in, nx_in, coeffs_v, v_write)
                    filename_write = trim(outdata_dir)//'/output_iterations/'//'velfile_iter_' // trim(str(ii)) // '.bin'
                    open(unit=9000,file=filename_write,form='UNFORMATTED',&
                              &status='REPLACE',action='READWRITE',access="stream")
                    write(9000) [v_write]
                    close(9000)
               end if
          end if
     end if
     kk=kk+1

     if (ii .eq. iter_max) then
          task='STOP: TOTAL NO. of ITERATIONS EXCEEDS LIMIT'
     endif
end do

! final model: the last point accepted by L-BFGS-B (x), not the last point
! evaluated, which can be a rejected trial point of the line search
m_vec    = reshape(x(1:6*npicks), (/6,npicks/), order=(/1, 2/))
coeffs_v = reshape(x(6*npicks+1:nmodel), (/nz,nx/), order=(/1, 2/))
if (flag_smooth_grad == 1) then
     call smooth_S(coeffs_v - coeffs_v_in, nz, nx, dg2, dg1, Lx, Lz, dJdw_smooth)
     coeffs_v = coeffs_v_in + dJdw_smooth
end if

if (rank == 0) then
	close(8000)
	close(8001)
	close(8002)
	close(8003)
	! end of loop do while

     ! Call the subroutine to interpolate the output data
     call interp2d_bsplines_coeffs_full(factor1, factor2, nx, nz, nz_in, nx_in, coeffs_v, v_write)
	open(unit=8004,file=trim(outdata_dir)//'/'//'v_out.bin',form='UNFORMATTED',&
			&status='REPLACE',action='READWRITE',access="stream")
	write(8004) [v_write]
	close(8004)

	open(unit=8005,file=trim(outdata_dir)//'/'//'model_out.bin',form='UNFORMATTED',&
			&status='REPLACE',action='READWRITE',access="stream")
	write(8005) [m_vec]
	close(8005)
end if

coeffs_v_out = coeffs_v
m_out = (/ [m_vec], [coeffs_v] /)
g_out = g
niter_out = ii

! Deallocate data
deallocate ( nbd, x, l, u, g )
deallocate ( v_low, v_high)
deallocate ( iwa )
deallocate ( wa )
deallocate ( g_vec )
deallocate ( m_vec )
deallocate ( v_write )
deallocate(fcost_recvcounts)
deallocate(fcost_displs)
deallocate(misfit_data_sum_recvcounts)
deallocate(misfit_data_sum_displs)
deallocate(dJdw_recvcounts)
deallocate(dJdw_displs)
deallocate(g_vec_recvcounts)
deallocate(g_vec_displs)

end subroutine opt_lbfgs_b

subroutine loc_opt_lbfgs_b(m0_vec,data_pick,coeffs_v_in,npicks,factor1,factor2,&
                           &dt,dg1,dg2,nz,nx,factr_in,pgtol_in,Lmin,Lmax,C,outdata_dir,iter_max,&
                           &flag_debug_files, m_out, g_out, niter_out)

use definitions
use checkio_tools
use bsplines_interp_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools
use mpi
implicit none

character(len = CLEN), intent(in)                  :: outdata_dir
real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
real (kind=RPRE), intent(in)                       :: factr_in, pgtol_in
real (kind=RPRE), dimension(4), intent(in)         :: Lmin, Lmax
real (kind=RPRE), dimension(9,npicks), intent(in)  :: data_pick
real (kind=RPRE), dimension(6,npicks), intent(in)  :: m0_vec
real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v_in
real (kind=RPRE), dimension(9), intent(in)         :: C
integer, intent(in)                                :: iter_max, npicks
integer, intent(in)                                :: factor1, factor2
integer, intent(in)                                :: nz, nx
integer, intent(in)                                :: flag_debug_files
real (kind=RPRE), dimension(6,npicks), intent(out) :: m_out, g_out
integer, intent(out)                               :: niter_out

! Working variables
integer                                       :: ii
integer                                       :: flag_plot_ray
real (kind=RPRE), dimension(2)                :: xLim, zLim
real (kind=RPRE), dimension(nz+3,nx+3)        :: coeffs_mirror
real (kind=RPRE), dimension(9)                :: misfit_data_aux
real (kind=RPRE)                              :: fcost_aux
real (kind=RPRE), dimension(:,:), allocatable :: m_vec, g_vec !(6,npicks)
real (kind=RPRE), dimension(:,:), allocatable :: v_write
character(len = CLEN)                         :: filename_write
integer                                       :: nz_vmodel, nx_vmodel
! needed for MPI
integer, dimension(:), allocatable :: fcost_recvcounts
integer, dimension(:), allocatable :: fcost_displs
integer, dimension(:), allocatable :: misfit_data_sum_recvcounts
integer, dimension(:), allocatable :: misfit_data_sum_displs
integer, dimension(:), allocatable :: g_vec_recvcounts
integer, dimension(:), allocatable :: g_vec_displs
integer                            :: idxStart, idxEnd

! L-BFGS-B variables
integer,  parameter    :: m = 5, iprint = 1
integer,  parameter    :: dp = kind(1.0d0)
real(dp)               :: factr, pgtol
character(len=60)      :: task, csave
logical                :: lsave(4)
integer                :: isave(44)
real(dp)               :: f
real(dp)               :: dsave(29)
integer,  allocatable  :: nbd(:), iwa(:)
real(dp), allocatable  :: x(:), l(:), u(:), g(:), wa(:) 
integer                :: n

integer :: mpierr, rank !mpi vars
integer :: size

call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)
call mpi_comm_size(MPI_COMM_WORLD, size, mpierr)

if (rank == 0) then
     call system('mkdir -p '//trim(outdata_dir)//'/output_localization')
end if
call mpi_barrier(MPI_COMM_WORLD, mpierr)

factr = factr_in
pgtol = pgtol_in

n =  6*npicks
nz_vmodel = factor1*nz - (factor1-1)
nx_vmodel = factor2*nx - (factor2-1)

! Allocate dynamic arrays
allocate ( nbd(n), x(n), l(n), u(n), g(n) )
allocate ( iwa(3*n) )
allocate ( wa(2*m*n + 5*n + 11*m*m + 8*m) )
allocate ( g_vec(6, npicks) )
allocate ( m_vec(6, npicks) )
allocate ( v_write(nz_vmodel,nx_vmodel) )

! x and z limits for ray tracing
xLim = [ Lmin(1), Lmax(1) ]
zLim = [ Lmin(2), Lmax(2) ]

! Control flags
flag_plot_ray = flag_debug_files

!B-Spline mirrowed coefficients
call mirrorW2d(coeffs_v_in, coeffs_mirror, nx, nz)

! Input data
x = (/ [m0_vec] /)

! Lower and upper bounds
nbd(:) = 2

do ii=1,6*npicks,6
  l(ii:ii+6-1) = [Lmin(1), Lmin(2), Lmin(3), Lmin(3), Lmin(4), Lmin(4)]
  u(ii:ii+6-1) = [Lmax(1), Lmax(2), Lmax(3), Lmax(3), Lmax(4), Lmax(4)]
end do

! calculate number of elements and indexes to be used in a call for mpi_allgatherv.

allocate(fcost_recvcounts(size))
allocate(fcost_displs(size))
allocate(misfit_data_sum_recvcounts(size))
allocate(misfit_data_sum_displs(size))
allocate(g_vec_recvcounts(size))
allocate(g_vec_displs(size))

fcost_recvcounts(:) = npicks/size
fcost_recvcounts(size) = npicks - npicks/size*(size-1)

do ii=1,size
     fcost_displs(ii) = npicks/size*(ii-1) ! each one will be displaced by this value with respect to the target array.
end do
misfit_data_sum_recvcounts = 9*fcost_recvcounts
g_vec_recvcounts = 6*fcost_recvcounts
misfit_data_sum_displs = 9*fcost_displs
g_vec_displs = 6*fcost_displs

idxStart = fcost_displs(rank+1) + 1
idxEnd = idxStart + fcost_recvcounts(rank+1) - 1

! We start the iteration by initializing task.
task = 'START'

! Write binary file with cost function values
if (rank == 0) then
     open(unit=9001,file=trim(outdata_dir)//'/'//'fcost_bfgs_loc.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")

     open(unit=9005,file=trim(outdata_dir)//'/'//'misfit_data_loc.bin',form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
end if

! Write binary file with coefficients and velocities
call interp2d_bsplines_coeffs(factor1, factor2, nx, nz, nz_vmodel, nx_vmodel, coeffs_v_in, v_write)
filename_write = trim(outdata_dir)//'/output_localization/'//'coeffs_loc.bin'
if (rank == 0) then
     open(unit=9002,file=filename_write,form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
     write(9002) [coeffs_v_in]
     close(9002)
end if

filename_write = trim(outdata_dir)//'/output_localization/'//'velfile_loc.bin'
if (rank == 0) then
     open(unit=9003,file=filename_write,form='UNFORMATTED',&
          &status='REPLACE',action='READWRITE',access="stream")
     write(9003) [v_write]
     close(9003)
end if
ii=0
do while(task(1:2).eq.'FG'.or.task.eq.'NEW_X'.or. &
     task.eq.'START')
     
     if (rank == 0) then
          call setulb (n, m, x, l, u, nbd, f, g, factr, pgtol, &
                    wa, iwa, task, iprint,&
                    csave, lsave, isave, dsave)
     end if
     call mpi_bcast(x, n, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     call mpi_bcast(f, 1, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     call mpi_bcast(g, n, MPI_REAL8, 0, MPI_COMM_WORLD, mpierr)
     ! only rank 0 runs L-BFGS-B, so its work arrays (wa, iwa, csave, lsave,
     ! isave, dsave) stay there; the other ranks need x and task only
     call mpi_bcast(task, 60, MPI_CHARACTER, 0, MPI_COMM_WORLD, mpierr)
     
     ! Flag for the misfit and gradient computation
     if (task(1:2) .eq. 'FG') then
          ! Define ray starting points for the model parameter variables
          m_vec = reshape(x(1:6*npicks), (/6,npicks/), order=(/1, 2/))
          
          ! Computation of gradient with ray tracing and evaluation of fcost for npicks
          call grad_reflection_picks(xLim,zLim,dg1,dg2,dt,data_pick,C,nz,nx,flag_plot_ray,outdata_dir,&
                                     &npicks,coeffs_mirror,m_vec,&
                                     &g_vec,fcost_aux,misfit_data_aux,idxStart,idxEnd,size,&
                                     &g_vec_recvcounts,g_vec_displs,fcost_recvcounts,fcost_displs,&
                                     &misfit_data_sum_recvcounts,misfit_data_sum_displs)

          g = (/ [g_vec] /)
          f = fcost_aux
     end if

     if (task .eq. 'NEW_X') then
          ii=ii+1
          
          if (rank == 0) then
               write(9001) f
               write(9005) misfit_data_aux
               if (flag_debug_files==1) then
                    filename_write = trim(outdata_dir)//'/output_localization/'//'outmodel_loc_iter_' // trim(str(ii)) // '.bin'
                    open(unit=9004,file=filename_write,form='UNFORMATTED',&
                         &status='REPLACE',action='READWRITE',access="stream")
                    write(9004) [m_vec]
                    close(9004)
               end if
          end if
     end if

     if (ii .eq. iter_max) then
          task='STOP: TOTAL NO. of ITERATIONS EXCEEDS LIMIT'
     endif
end do
if (rank == 0) then
     close(9001)
     close(9005)
end if
! end of loop do while

m_out = reshape(x, (/6,npicks/), order=(/1, 2/))
g_out = reshape(g, (/6,npicks/), order=(/1, 2/))
niter_out = ii

! Deallocate data
deallocate ( nbd, x, l, u, g )
deallocate ( iwa )
deallocate ( wa )
deallocate ( g_vec )
deallocate ( m_vec )
deallocate ( v_write )

deallocate(fcost_recvcounts)
deallocate(fcost_displs)
deallocate(misfit_data_sum_recvcounts)
deallocate(misfit_data_sum_displs)
deallocate(g_vec_recvcounts)
deallocate(g_vec_displs)

end subroutine loc_opt_lbfgs_b

subroutine constant_vel_m0(data_pick, npicks, v0,&
     &m0_vec)
use definitions
use bsplines_interp_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools

implicit none
integer, intent(in)                                :: npicks
real (kind=RPRE), intent(in)                       :: v0
real (kind=RPRE), dimension(9,npicks), intent(in)  :: data_pick
real (kind=RPRE), dimension(6,npicks), intent(out) :: m0_vec
! Working variables
real (kind=RPRE), dimension(:), allocatable   :: theta_s_vec, theta_r_vec

allocate(theta_s_vec(npicks))
allocate(theta_r_vec(npicks))

! Vector with x0
m0_vec(1,:) = 0.5*(data_pick(1,:) + data_pick(3,:))

! Vector with z0
m0_vec(2,:) = 0.5*v0*data_pick(9,:)

! Vector with theta0_s and theta0_r.
! The ray leaving the scatterer has px = sin(theta0)/v0, and the misfit
! compares it directly with the picked px (data rows 5 and 7), so
! theta0 = pi - asin(px*v0) for both rays. (The receiver angle used to be
! pi + asin(px_r*v0), which gives the ray the opposite px.)
! px*v0 is clamped to [-0.99, 0.99]: with |px*v0| >= 1, asin returned NaN.
theta_s_vec = max(-0.99_RPRE, min(0.99_RPRE, data_pick(5,:)*v0))
theta_r_vec = max(-0.99_RPRE, min(0.99_RPRE, data_pick(7,:)*v0))
m0_vec(3,:) = pi - asin(theta_s_vec)
m0_vec(4,:) = pi - asin(theta_r_vec)

! Vector with ts
m0_vec(5,:) = 0.5*data_pick(9,:)

! Vector with tr
m0_vec(6,:) = 0.5*data_pick(9,:)

deallocate(theta_s_vec)
deallocate(theta_r_vec)

end subroutine constant_vel_m0

end module grad_tomo_lbfgs
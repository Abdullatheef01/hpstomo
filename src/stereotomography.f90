module stereotomography
implicit none

contains

subroutine mode_reflections(nv_in, nz_r, nx_r, nz, nx, nfinal_in, M, N, nfinal_out,&
                            &factor1, factor2, nm_ray, npicks, nm_pick, nmodel, Lmin, Lmax, C,&
                            &coeffs_v_out, mi, gi, niter_loc, niter_joint)
use definitions
use bsplines_interp_tools
use checkio_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools
use grad_tomo_lbfgs
use mpi
implicit none

! Inputs
real (kind=RPRE), dimension(4), intent (in)   :: Lmin ! Lmin = (/ xMin, zMin, thetaMin, tMin /)
real (kind=RPRE), dimension(4), intent (in)   :: Lmax ! Lmax = (/ xMax, zMax, thetaMax, tMax /)
real (kind=RPRE), dimension(9), intent (in)   :: C    ! C = (/ xs, zs, xr, zr, px_s, pz_s, px_r, pz_r, tsr /)
integer, intent (in)                          :: nv_in, nfinal_in, nmodel
integer, intent (in)                          :: nm_ray, nm_pick
integer, intent (in)                          :: N, M, nfinal_out
integer, intent (in)                          :: npicks
integer, intent (in)                          :: nz, nx
integer, intent (in)                          :: factor1, factor2
real (kind=RPRE), intent (in)                 :: nz_r, nx_r

! Outputs
real (kind=RPRE), dimension(nz,nx), intent(out)            :: coeffs_v_out
real (kind=RPRE), dimension(nmodel), intent(out)           :: mi, gi
integer, intent (out)                                      :: niter_loc, niter_joint

! Parameters file
integer                                       :: npicks_r
integer                                       :: nz_vmodel, nx_vmodel
integer                                       :: flag_eqmodel
real (kind=RPRE)                              :: dg1, dg2, dz, dx, dt
real (kind=RPRE)                              :: v0
real (kind=RPRE)                              :: h, lambda
real (kind=RPRE)                              :: sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT
character(len = CLEN)                         :: vel_infile
character(len = CLEN)                         :: picksfile_r, modelfile_r
character(len = CLEN)                         :: indata_dir, outdata_dir
integer                                       :: flag_reg
integer                                       :: flag_loc, flag_joint
integer                                       :: flag_bounded
integer                                       :: flag_debug_files
integer                                       :: flag_smooth_grad, L_x, L_z
real (kind=RPRE)                              :: factr_in, pgtol_in, v_up, v_down
real (kind=RPRE)                              :: t_up, t_down, theta_up, theta_down
integer                                       :: iter_max_loc, iter_max_joint

! Working variables
real (kind=RPRE), dimension(9)                :: C_loc    ! C = (/ xs, zs, xr, zr, px_s, pz_s, px_r, pz_r, tsr /)
integer                                       :: kk, ll, ki, li
real (kind=RPRE), dimension(:), allocatable   :: datamatrix_in
real (kind=RPRE), dimension(:), allocatable   :: picks_in
real (kind=RPRE), dimension(:), allocatable   :: init_in
real (kind=RPRE), dimension(:,:), allocatable :: m0_vec
real (kind=RPRE), dimension(:,:), allocatable :: data_pick
real (kind=RPRE), dimension(:,:), allocatable :: Vin, Vdown
real (kind=RPRE), dimension(:,:), allocatable :: coeffs_v
real (kind=RPRE), dimension(2)                :: xLim, zLim
real (kind=RPRE), dimension(nmodel)           :: m_loc, g_loc

integer                                       :: rank, mpierr !mpi vars

call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)

! Read parameter file
call file_command_arguments(vel_infile, picksfile_r, modelfile_r,&
                            &dz, dx, nz_vmodel, nx_vmodel, dg1, dg2, dt, flag_loc,&
                            &flag_joint, flag_eqmodel, flag_reg, flag_debug_files,&
                            &flag_smooth_grad, L_x, L_z, v0, h,&
                            &lambda, sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT, factr_in, pgtol_in,&
                            &iter_max_loc, iter_max_joint, indata_dir, outdata_dir,&
                            &npicks_r, flag_bounded, v_down, v_up,&
                            &t_down, t_up, theta_down, theta_up)

! Allocate data
allocate(picks_in(nm_pick*npicks))
allocate(init_in(nm_ray*npicks))
allocate(datamatrix_in(nv_in))
allocate(data_pick(nm_pick,npicks))
allocate(Vin(nz_vmodel,nx_vmodel))
allocate(Vdown(nz,nx))
allocate(coeffs_v(nz,nx))
allocate(m0_vec(nm_ray,npicks))

! Read binary file with data picking values
open(unit=8,file=trim(indata_dir)//'/'//trim(picksfile_r),form='UNFORMATTED',&
     &status='OLD',action='READ',access="stream")
read(8) picks_in
close(8)

! Load data
data_pick  = reshape(picks_in,(/nm_pick, npicks/), order=(/1, 2/))

! Initialization stage:
! Computes equivalent model or loads scatterer model initial values from file
! If flag_eqmodel = 1, computes equivalent model
! Elseif flag_eqmodel = 0, loads model initialization from file
if (flag_eqmodel==1) then
  ! Compute model initialization from picked data to obtain equivalent model
  call constant_vel_m0(data_pick, npicks, v0, m0_vec)

  if (rank == 0) then
    print *, 'STAGE 1: INITIALIZATION FROM INTERNAL EVALUATION OF EQUIVALENT MODEL'
  end if

elseif (flag_eqmodel==0) then
  ! Read binary file with model initialization
  open(unit=8,file=trim(indata_dir)//'/'//trim(modelfile_r),form='UNFORMATTED',&
       &status='OLD',action='READ',access="stream")
  read(8) init_in
  close(8)

  m0_vec = reshape(init_in,(/nm_ray, npicks/), order=(/1, 2/))

  if (rank == 0) then
    print *, 'STAGE 1: INITIALIZATION FROM FILE'
  end if

else
  if (rank == 0) then
    print *, 'WARNING: NO INITIALIZATION REQUIRED'
  end if
end if

! Read binary velocity file
open(unit=8,file=trim(indata_dir)//'/'//trim(vel_infile),form='UNFORMATTED',&
     &status='OLD',action='READ',access="stream")
read(8) datamatrix_in
close(8)

! Load the velocity model
Vin = reshape(datamatrix_in,(/nz_vmodel, nx_vmodel/), order=(/1, 2/))

! B-Splines coefficients
ki=1
do kk=1,nz_vmodel,factor1
  li = 1
  do ll=1,nx_vmodel,factor2
    Vdown(ki,li) = Vin(kk,ll)
    li = li+1
  end do
  ki = ki+1
end do
call coeffs_bsplines_2d(Vdown, coeffs_v, nx, nz)

xLim = [ Lmin(1), Lmax(1) ]
zLim = [ Lmin(2), Lmax(2) ]

! Localization stage
C_loc = C
if (flag_loc==1) then
  if (rank == 0) then
    print *, 'STAGE 2: LOCALIZATION'
  end if

  call loc_opt_lbfgs_b(m0_vec,data_pick,coeffs_v,npicks,factor1,factor2,dt,dg1,dg2,&
                       &nz,nx,factr_in,pgtol_in,Lmin,Lmax,C_loc,outdata_dir,iter_max_loc,&
                       &flag_debug_files, m_loc, g_loc, niter_loc)
  ! Define ray starting points for the model parameter variables
  m0_vec = reshape(m_loc(1:6*npicks), (/6,npicks/), order=(/1, 2/))
  
else
  if (rank == 0) then
    print *, 'WARNING: NO LOCALIZATION REQUIRED'
  end if
end if

! Joint inversion stage
if (flag_joint == 1) then
  if (rank == 0) then
    print *, 'STAGE 3: JOINT INVERSION'
  end if
  
  call opt_lbfgs_b(m0_vec,data_pick,coeffs_v,nmodel,npicks,dt,dg1,dg2,&
                   &nz,nx,nz_vmodel,nx_vmodel,factr_in,pgtol_in,Lmin,Lmax,C,&
                   &outdata_dir,factor1,factor2,h,lambda,flag_reg,flag_debug_files,&
                   &flag_smooth_grad, L_x, L_z, iter_max_joint,&
                   &flag_bounded, v_down, v_up,&
                   &coeffs_v_out, mi, gi, niter_joint)
else
  if (rank == 0) then
    print *, 'WARNING: NO JOINT INVERSION REQUIRED'
  end if
end if

! Deallocate data
deallocate(picks_in)
deallocate(init_in)
deallocate(datamatrix_in)
deallocate(data_pick)
deallocate(Vin)
deallocate(Vdown)
deallocate(coeffs_v)
deallocate(m0_vec)

end subroutine mode_reflections

end module stereotomography

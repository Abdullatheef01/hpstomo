program main

use definitions
use bsplines_interp_tools
use checkio_tools
use ray_tracing_tools
use derivatives_tools
use grad_loop_tools
use grad_tomo_lbfgs
use stereotomography
USE OMP_LIB
use mpi

implicit none
! Inputs
integer                                       :: npicks_r
integer                                       :: nz_vmodel, nx_vmodel
integer                                       :: flag_eqmodel
real (kind=RPRE)                              :: dz, dx, dt
real (kind=RPRE)                              :: dg1, dg2
real (kind=RPRE)                              :: h, lambda, v0
real (kind=RPRE)                              :: sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT
character(len = CLEN)                         :: vel_infile!, vel_outfile
character(len = CLEN)                         :: picksfile_r, modelfile_r
character(len = CLEN)                         :: indata_dir, outdata_dir
character(len = CLEN)                         :: config_file
integer                                       :: flag_reg, flag_loc, flag_joint
integer                                       :: flag_bounded
integer                                       :: flag_debug_files
integer                                       :: flag_smooth_grad, L_x, L_z
integer                                       :: iter_max_loc, iter_max_joint
real (kind=RPRE)                              :: factr_in, pgtol_in, v_up, v_down
real (kind=RPRE)                              :: t_up, t_down, theta_up, theta_down

! Working variables
character(len = CLEN)                         :: message_mode
real (kind=RPRE), dimension(9)                :: C    ! C = (/ xs, zs, xr, zr, px_s, pz_s, px_r, pz_r, tsr /)
integer                                       :: npicks
integer                                       :: nz, nx
integer                                       :: nv_in, nfinal_in, nmodel
integer                                       :: nm_ray, nm_pick
integer                                       :: N, M, nfinal_out
integer                                       :: niter_loc, niter_joint
integer                                       :: factor1, factor2
real (kind=RPRE)                              :: factor1_real, factor2_real
real (kind=RPRE)                              :: nz_r, nx_r
real (kind=RPRE)                              :: xmin, xmax, xmax_up
real (kind=RPRE)                              :: zmin, zmax, zmax_up
real (kind=RPRE)                              :: thetamin, thetamax
real (kind=RPRE)                              :: tmin, tmax
real (kind=RPRE)                              :: c1, c2, c3, c4, c5, c6, c7, c8, c9
real (kind=RPRE), dimension(4)                :: Lmin ! Lmin = (/ xMin, zMin, thetaMin, tMin /)
real (kind=RPRE), dimension(4)                :: Lmax ! Lmax = (/ xMax, zMax, thetaMax, tMax /)
real (kind=RPRE), dimension(:), allocatable   :: mi, gi
real (kind=RPRE), dimension(:,:), allocatable :: coeffs_v_out

real (kind=8)                                 :: start, end, total_time

integer mpierr, rank

call mpi_init(mpierr)

start = mpi_wtime()

call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)
! Read parameter file
call file_command_arguments(vel_infile, picksfile_r, modelfile_r,&
                            &dz, dx, nz_vmodel, nx_vmodel, dg1, dg2, dt,flag_loc,&
                            &flag_joint, flag_eqmodel, flag_reg, flag_debug_files,&
                            &flag_smooth_grad, L_x, L_z, v0, h, lambda,&
                            &sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT, factr_in, pgtol_in,&
                            &iter_max_loc, iter_max_joint, indata_dir, outdata_dir,&
                            &npicks_r, flag_bounded, v_down, v_up,&
                            &t_down, t_up, theta_down, theta_up)

c1 = 1.0/(sigmaX*sigmaX)
c2 = 1.0/(sigmaZ*sigmaZ)   ! was 1/(sigmaX*sigmaZ)
c3 = 1.0/(sigmaX*sigmaX)
c4 = 1.0/(sigmaZ*sigmaZ)   ! was 1/(sigmaX*sigmaZ)
c5 = 1.0/(sigmaPx*sigmaPx)
c6 = 1.0/(sigmaPz*sigmaPz)
c7 = 1.0/(sigmaPx*sigmaPx)
c8 = 1.0/(sigmaPz*sigmaPz)
c9 = 1.0/(sigmaT*sigmaT)
C = [ c1, c2, c3, c4, c5, c6, c7, c8, c9 ]

if (rank == 0) then
    call system('mkdir -p '//trim(outdata_dir))
    call system('mkdir -p '//trim(outdata_dir)//'/output_rays')
    call system('mkdir -p '//trim(outdata_dir)//'/output_iterations')
end if
call mpi_barrier(MPI_COMM_WORLD, mpierr)

! Determine the constants for the program
factor1_real = (dg1/dz)
factor2_real = (dg2/dx)
factor1    = int(factor1_real)
factor2    = int(factor2_real)
nv_in      = nz_vmodel*nx_vmodel
nz_r       = ceiling((real(nz_vmodel))/real(factor1))
nx_r       = ceiling((real(nx_vmodel))/real(factor2))
nz         = int(nz_r)
nx         = int(nx_r)
nfinal_in  = nz*nx
M          = factor1*nz - (factor1-1)
N          = factor2*nx - (factor2-1)
nfinal_out = M*N

!Create log file with input parameters
if (rank == 0) then
    config_file = trim(outdata_dir)//'/config.log'
    open (26, file = config_file, status = 'unknown')
    write(26,*) 'Input parameters:'
    write(26,85) 'npicks_r ', npicks_r
    write(26,81) 'nz ', nz_vmodel
    write(26,81) 'nx ', nx_vmodel
    write(26,72) 'dz ', dz
    write(26,72) 'dx ', dx
    write(26,72) 'dg1 ', dg1
    write(26,72) 'dg2 ', dg2
    write(26,72) 'dt ', dt
    write(26,85) 'iter_max_loc ', iter_max_loc
    write(26,85) 'iter_max_joint ', iter_max_joint
    write(26,71) 'h ', h
    write(26,75) 'lambda ', lambda
    write(26,73) 'sigmaX ', sigmaX
    write(26,73) 'sigmaZ ', sigmaZ
    write(26,73) 'sigmaPx ', sigmaPx
    write(26,73) 'sigmaPz ', sigmaPZ
    write(26,73) 'sigmaT ', sigmaT
    write(26,74) 'factr ', factr_in
    write(26,73) 'pgtol ', pgtol_in
    write(26,82) 'flag_bounded ', flag_bounded
    write(26,73) 'v_down ', v_down
    write(26,73) 'v_up ', v_up
    write(26,73) 't_down ', t_down
    write(26,73) 't_up ', t_up
    write(26,73) 'theta_down ', theta_down
    write(26,73) 'theta_up ', theta_up
    write(26,82) 'flag_reg ', flag_reg
    write(26,82) 'flag_loc ', flag_loc
    write(26,82) 'flag_joint ', flag_joint
    write(26,82) 'flag_eqmodel ', flag_eqmodel
    write(26,82) 'flag_debug_files ', flag_debug_files
    write(26,82) 'flag_smooth_grad ', flag_smooth_grad
    write(26,82) 'L_x ', L_x
    write(26,82) 'L_z ', L_z
    write(26,75) 'v0 ', v0
    write(26,91) 'indata_dir ', indata_dir
    write(26,91) 'infile ', vel_infile
    write(26,91) 'picksfile_r ', picksfile_r
    write(26,91) 'modelfile_r ', modelfile_r
    write(26,91) 'outdata_dir ', outdata_dir
    write(26,*) 'Computed parameters:'
    write(26,81) 'nz_coeffs ', nz
    write(26,81) 'nx_coeffs ', nx
    write(26,81) 'M ', M
    write(26,81) 'N ', N
    write(26,83) 'factor1 ', factor1
    write(26,83) 'factor2 ', factor2
    close(26)
end if

71 format(A,F4.2)
72 format(A,F5.3)
73 format(A,F9.7)
74 format(A,F16.1)
75 format(A,F10.5)
81 format(A,I4)
82 format(A,I1)
83 format(A,I3)
85 format(A,I5)
91 format(A,A)

! Allocate data
allocate(coeffs_v_out(nz,nx))

! Choosing the limits for the model variables
xmin     = 0.0
zmin     = 0.0
!thetamin = 0.5*pi
thetamin = theta_down*pi
!tmin     = 0.0
tmin     = t_down
xmax     = (nx_r-1.0)*dg2
zmax     = (nz_r-1.0)*dg1
xmax_up  = (nx_vmodel-1.0)*dx
zmax_up  = (nz_vmodel-1.0)*dz
!thetamax = 1.5*pi
thetamax = theta_up*pi
!tmax     = 4.0
tmax     = t_up
Lmin     = [xmin, zmin, thetamin, tmin]
Lmax     = [xmax_up, zmax_up, thetamax, tmax]

message_mode = 'Reflected waves tomography'
if (rank == 0) then
    print *, trim(message_mode)
end if

npicks  = npicks_r
nm_ray  = 6
nm_pick = 9
nmodel = nm_ray*npicks + nfinal_in

allocate(gi(nmodel))
allocate(mi(nmodel))

niter_loc = 0
niter_joint = 0
call mode_reflections(nv_in, nz_r, nx_r, nz, nx, nfinal_in, M, N, nfinal_out,&
                      &factor1, factor2, nm_ray, npicks, nm_pick, nmodel, Lmin, Lmax, C,&
                      &coeffs_v_out, mi, gi, niter_loc, niter_joint)


! Deallocate data
deallocate(gi)
deallocate(mi)
deallocate(coeffs_v_out)

! Display execution time
end = mpi_wtime()
total_time = end - start
if (rank == 0) then
    print *, 'Elapsed time [s] = ', total_time

    print *, 'npicks = ', npicks
    
    if (flag_loc == 1) then
        print *, 'Total number of iterations for the localization = ', niter_loc
    else
        print *, 'No localization required'
    end if

    if (flag_joint == 1) then
        print *, 'Total number of iterations for the joint inversion = ', niter_joint
    else
        print *, 'No joint inversion required'
    end if
end if

call mpi_finalize(mpierr)

end program main

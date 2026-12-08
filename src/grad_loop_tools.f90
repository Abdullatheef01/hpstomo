module grad_loop_tools
implicit none

contains

subroutine grad_reflection(xLim,zLim,dg1,dg2,dt,d_pick,C,nz,nx,flag_plot_ray,outdata_dir,&
                           &npicks,coeffs_v,coeffs_mirror,m_vec,flag_reg,h,lambda,&
                           &g_vec,dJdw,fcost,f_mis,f_reg,misfit_data,idxStart,idxEnd,size,&
                           &g_vec_recvcounts,g_vec_displs,fcost_recvcounts,fcost_displs,&
                           &misfit_data_sum_recvcounts,misfit_data_sum_displs,&
                           &dJdw_recvcounts,dJdw_displs)
    use definitions
    use checkio_tools
    use bsplines_interp_tools
    use ray_tracing_tools
    use derivatives_tools
    use omp_lib
    use mpi
    implicit none
    character(len = CLEN), intent(in)                  :: outdata_dir
    integer, intent(in)                                :: flag_plot_ray
    integer, intent(in)                                :: flag_reg
    integer, intent(in)                                :: npicks
    integer, intent(in)                                :: nz, nx
    real (kind=RPRE), intent(in)                       :: dg1, dg2, dt, h, lambda
    real (kind=RPRE), dimension(9,npicks), intent(in)  :: d_pick
    real (kind=RPRE), dimension(9), intent(in)         :: C
    real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim
    real (kind=RPRE), dimension(nz,nx), intent(in)     :: coeffs_v
    real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
    real (kind=RPRE), dimension(6,npicks), intent(in)  :: m_vec
    ! needed for MPI
    integer, intent(in)                  :: idxStart, idxEnd, size
    integer, dimension(size), intent(in) :: fcost_recvcounts, fcost_displs,&
                                            &misfit_data_sum_recvcounts, misfit_data_sum_displs,&
                                            &dJdw_recvcounts, dJdw_displs,&
                                            &g_vec_recvcounts, g_vec_displs

    real (kind=RPRE), intent(out)                      :: fcost
    real (kind=RPRE), intent(out)                      :: f_mis, f_reg
    real (kind=RPRE), dimension(9), intent(out)        :: misfit_data
    real (kind=RPRE), dimension(nz,nx), intent(out)    :: dJdw
    real (kind=RPRE), dimension(6,npicks), intent(out) :: g_vec

    character(len = CLEN)                  :: rayfile_out
    integer                                :: ii
    integer                                :: nt_s, flag_t_s
    integer                                :: nt_r, flag_t_r
    real (kind=RPRE)                       :: fcost0
    real (kind=RPRE), dimension(9,npicks)  :: d_calc
    real (kind=RPRE), dimension(6,npicks)  :: m0
    real (kind=RPRE), dimension(nz,nx)     :: dJdw0
    real (kind=RPRE), dimension(6)         :: m0_aux, g_vec_aux
    real (kind=RPRE), dimension(9)         :: d_calc_aux, d_pick_aux
    real (kind=RPRE), dimension(9)         :: misfit_data_aux, misfit_data_sum
    real (kind=RPRE)                       :: ts, tr, fcost_reg
    real (kind=RPRE), dimension(:,:), allocatable :: rt_s, rt_r
	
    integer :: rank, mpierr !mpi working vars.
	
    real (kind=RPRE), dimension(:), allocatable :: fcost_list_local ! local values of fcost.
    real (kind=RPRE), dimension(npicks)         :: fcost_list ! gathered values of fcost.

	real (kind=RPRE), dimension(:,:), allocatable :: misfit_data_sum_list_local ! local values of misfit_data_sum.
    real (kind=RPRE), dimension(9,npicks)         :: misfit_data_sum_list ! gathered values of misfit_data_sum.

	real (kind=RPRE), dimension(nz,nx) :: dJdw_local ! sum of dJdw over the local picks
	real (kind=RPRE), dimension(nz,nx) :: dRdw       ! gradient of the regularisation

    real (kind=RPRE), dimension(:,:), allocatable :: g_vec_local ! local values of g_vec.
    
    call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)

    allocate(fcost_list_local(idxStart:idxEnd))
	allocate(misfit_data_sum_list_local(9,idxStart:idxEnd))
	dJdw_local = 0.0d0
    allocate(g_vec_local(6,idxStart:idxEnd))

	!$OMP PARALLEL DEFAULT(NONE) &
	!$OMP PRIVATE(ts, tr, nt_s, nt_r, flag_t_s, flag_t_r, m0_aux, d_pick_aux, &
	!$OMP         dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r, misfit_data_aux, fcost0, rayfile_out) &
	!$OMP SHARED(idxStart, idxEnd, m_vec, dt, d_pick, flag_reg, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2,&
	!$OMP        xLim, zLim, C, h, lambda, g_vec_local, d_calc, flag_plot_ray, outdata_dir, fcost_list_local,&
	!$OMP        misfit_data_sum_list_local) &
	!$OMP REDUCTION(+:dJdw_local)
    !$OMP DO SCHEDULE(static, 8)
	do ii=idxStart,idxEnd
		! logic for determination of ray length
		ts = m_vec(5,ii)
		tr = m_vec(6,ii)
		call determine_nt(ts, tr, dt, nt_s, nt_r, flag_t_s, flag_t_r)
		allocate(rt_s(nt_s,4))
		allocate(rt_r(nt_r,4))

		! parameters for ray tracing and fcost evaluation
		m0_aux     = m_vec(:,ii)
		d_pick_aux = d_pick(:,ii)

		! computation of the gradient of the data misfit of this pick
		! (the regularisation gradient is added once, after the loop: it was
		!  previously added for every pick, i.e. multiplied by npicks, while the
		!  cost function contained it only once)
		call tworays_grad(m0_aux, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_aux,&
						  &nt_s, nt_r, flag_t_s, flag_t_r,&
						  &dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r)

		g_vec_local(:,ii)  = g_vec_aux
		d_calc(:,ii) = d_calc_aux
		dJdw_local = dJdw_local + dJdw0

		! compute misfit for each variable of cost function
		misfit_data_aux = (d_calc_aux-d_pick_aux)**2
		misfit_data_sum_list_local(:,ii) = misfit_data_aux

		! evaluation of the cost function
		call Jeval_2rays(d_pick_aux, d_calc_aux, C, fcost0)
		fcost_list_local(ii) = fcost0

		! write binary data file with ray parameters
		if (flag_plot_ray==1) then
			! Source ray file
			rayfile_out = trim(outdata_dir)//'/output_rays/'//'rayfile_refl_s_' // trim(str(ii)) // '.bin'
			open(unit=10,file=rayfile_out,form='UNFORMATTED',&
				 &status='REPLACE',action='READWRITE',access="stream")
			write(10) [rt_s]
			close(10)

			! Receiver ray file
			rayfile_out = trim(outdata_dir)//'/output_rays/'//'rayfile_refl_r_' // trim(str(ii)) // '.bin'
			open(unit=10,file=rayfile_out,form='UNFORMATTED',&
				 &status='REPLACE',action='READWRITE',access="stream")
			write(10) [rt_r]
			close(10)
		end if

		deallocate(rt_s)
		deallocate(rt_r)
	end do
    !$OMP END DO
	!$OMP END PARALLEL
    
    !!!!! send each fcost_list_local to fcost_list to be accumulated.
    call mpi_allgatherv(fcost_list_local, idxEnd - idxStart + 1, MPI_REAL8,& ! gather all elements from all arrays to one array and broadcast it to all processes.
                        &fcost_list, fcost_recvcounts, fcost_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
	fcost = 0.0d0
    do ii=1,npicks ! accumulate in order so that result is consistent with the serial version.
      	fcost = fcost + fcost_list(ii)
    end do
    deallocate(fcost_list_local)
    f_mis = fcost
    
	!!!!! send each misfit_data_sum_list_local to misfit_data_sum_list to be accumulated.
    call mpi_allgatherv(misfit_data_sum_list_local, 9*(idxEnd - idxStart + 1), MPI_REAL8,& ! gather all elements from all arrays to one array and broadcast it to all processes.
                        &misfit_data_sum_list, misfit_data_sum_recvcounts, misfit_data_sum_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
	misfit_data_sum(:) = 0.0d0
    do ii=1,npicks ! accumulate in order so that result is consistent with the serial version.
      	misfit_data_sum = misfit_data_sum + misfit_data_sum_list(:,ii)
    end do
    deallocate(misfit_data_sum_list_local)
	misfit_data = misfit_data_sum

	!!!!! sum of the velocity gradients of all picks
	! (MPI_Allreduce of the local sums; the previous version gathered the
	!  nz*nx gradient of every pick on every rank, an array of nz*nx*npicks
	!  doubles on the stack)
	call mpi_allreduce(dJdw_local, dJdw, nz*nx, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpierr)
    
    !!!!! send each g_vec_local to g_vec
    call mpi_allgatherv(g_vec_local, 6*(idxEnd - idxStart + 1), MPI_REAL8,&
                        &g_vec, g_vec_recvcounts, g_vec_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
    deallocate(g_vec_local)

    f_reg=0.0
    if (flag_reg==1) then
		call Jeval_tv_norm_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,fcost_reg)
		call derivative_tv_norm_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, dRdw)
		fcost = fcost  + lambda*fcost_reg
		dJdw  = dJdw + lambda*dRdw
		f_reg = fcost_reg
    elseif (flag_reg==2) then
		call Jeval_tikhonov_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,fcost_reg)
		call derivative_tikhonov_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h, dRdw)
		fcost = fcost  + lambda*fcost_reg
		dJdw  = dJdw + lambda*dRdw
		f_reg = fcost_reg
    elseif (flag_reg/=0) then
		if (rank == 0) print*,'Error: Unknown regularization type. Please set flag_reg to 0, 1 or 2.'
		call mpi_abort(MPI_COMM_WORLD, 1, mpierr)
    end if
end subroutine grad_reflection

subroutine grad_reflection_picks(xLim,zLim,dg1,dg2,dt,d_pick,C,nz,nx,&
                                 &flag_plot_ray,outdata_dir,npicks,&
                                 &coeffs_mirror,m_vec,&
                                 &g_vec,fcost,misfit_data,idxStart,idxEnd,size,&
                                 &g_vec_recvcounts,g_vec_displs,fcost_recvcounts,fcost_displs,&
                                 &misfit_data_sum_recvcounts,misfit_data_sum_displs)
    use definitions
    use checkio_tools
    use bsplines_interp_tools
    use ray_tracing_tools
    use derivatives_tools
    use omp_lib
    use mpi
    implicit none
    character(len = CLEN), intent(in)                  :: outdata_dir
    integer, intent(in)                                :: flag_plot_ray
    integer, intent(in)                                :: npicks
    integer, intent(in)                                :: nz, nx
    real (kind=RPRE), intent(in)                       :: dg1, dg2, dt
    real (kind=RPRE), dimension(9,npicks), intent(in)  :: d_pick
    real (kind=RPRE), dimension(9), intent(in)         :: C
    real (kind=RPRE), dimension(2), intent(in)         :: xLim, zLim
    real (kind=RPRE), dimension(nz+3,nx+3), intent(in) :: coeffs_mirror
    real (kind=RPRE), dimension(6,npicks), intent(in)  :: m_vec
    ! needed for MPI
    integer, intent(in)                  :: idxStart, idxEnd, size
    integer, dimension(size), intent(in) :: fcost_recvcounts, fcost_displs,&
                                            &misfit_data_sum_recvcounts, misfit_data_sum_displs,&
                                            &g_vec_recvcounts, g_vec_displs

    real (kind=RPRE), intent(out)                      :: fcost
    real (kind=RPRE), dimension(9), intent(out)        :: misfit_data
    real (kind=RPRE), dimension(6,npicks), intent(out) :: g_vec

    character(len = CLEN)                  :: rayfile_out
    integer                                :: ii
    integer                                :: nt_s, flag_t_s
    integer                                :: nt_r, flag_t_r
    real (kind=RPRE)                       :: fcost0
    real (kind=RPRE), dimension(9,npicks)  :: d_calc
    real (kind=RPRE), dimension(6,npicks)  :: m0
    real (kind=RPRE), dimension(6)         :: m0_aux, g_vec_aux
    real (kind=RPRE), dimension(9)         :: d_calc_aux, d_pick_aux
    real (kind=RPRE), dimension(9)         :: misfit_data_aux, misfit_data_sum
    real (kind=RPRE)                       :: ts, tr
    real (kind=RPRE), dimension(:,:), allocatable :: rt_s, rt_r
    
    integer :: rank, mpierr !mpi vars
    
    real (kind=RPRE), dimension(:), allocatable :: fcost_list_local ! local values of fcost
    real (kind=RPRE), dimension(npicks)   :: fcost_list ! gathered values of fcost.

    real (kind=RPRE), dimension(:,:), allocatable :: misfit_data_sum_list_local ! local values of misfit_data_sum
    real (kind=RPRE), dimension(9,npicks) :: misfit_data_sum_list ! gathered values of misfit_data_sum.

    real (kind=RPRE), dimension(:,:), allocatable :: g_vec_local ! local value of g_vec
    
    call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)
    
    allocate(fcost_list_local(idxStart:idxEnd))
    allocate(misfit_data_sum_list_local(9,idxStart:idxEnd))
    allocate(g_vec_local(6,idxStart:idxEnd))

    ! loop for compute gradient with ray tracing and evaluate fcost for npicks
    misfit_data_sum(:) = 0.0d0
    fcost              = 0.0d0

    !$OMP PARALLEL DEFAULT(NONE) &
    !$OMP PRIVATE(ii, ts, tr, nt_s, nt_r, flag_t_s, flag_t_r, rt_s, rt_r, m0_aux, d_pick_aux, g_vec_aux, &
    !$OMP         d_calc_aux, misfit_data_aux, fcost0, rayfile_out) &
    !$OMP SHARED(idxStart,idxEnd, m_vec, dt, d_pick, coeffs_mirror, nz, nx, dg1, dg2, xLim, zLim, C, g_vec_local, &
    !$OMP        d_calc, flag_plot_ray, outdata_dir, fcost_list_local, misfit_data_sum_list_local)
    !$OMP DO
    do ii=idxStart,idxEnd
		! logic for determination of ray length
		ts = m_vec(5,ii)
		tr = m_vec(6,ii)
		call determine_nt(ts, tr, dt, nt_s, nt_r, flag_t_s, flag_t_r)
		allocate(rt_s(nt_s,4))
		allocate(rt_r(nt_r,4))

		! parameters for ray tracing and fcost evaluation
		m0_aux     = m_vec(:,ii)
		d_pick_aux = d_pick(:,ii)

		! computation of the gradient
		call tworays_grad_picks(m0_aux, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_aux,&
								&nt_s, nt_r, flag_t_s, flag_t_r,&
								&g_vec_aux, d_calc_aux, rt_s, rt_r)

		g_vec_local(:,ii) = g_vec_aux
		d_calc(:,ii) = d_calc_aux

		! compute misfit for each variable of cost function
		misfit_data_aux = (d_calc_aux-d_pick_aux)**2
		misfit_data_sum_list_local(:,ii) = misfit_data_aux

		! evaluation of the cost function
		call Jeval_2rays(d_pick_aux, d_calc_aux, C, fcost0)
		fcost_list_local(ii) = fcost0

		! write binary data file with ray parameters
		if (flag_plot_ray==1) then
			! Source ray file
			rayfile_out = trim(outdata_dir)//'/output_localization/'//'loc_rayfile_refl_s_' // trim(str(ii)) // '.bin'
			open(unit=10,file=rayfile_out,form='UNFORMATTED',&
				 &status='REPLACE',action='READWRITE',access="stream")
			write(10) [rt_s]
			close(10)

			! Receiver ray file
			rayfile_out = trim(outdata_dir)//'/output_localization/'//'loc_rayfile_refl_r_' // trim(str(ii)) // '.bin'
			open(unit=10,file=rayfile_out,form='UNFORMATTED',&
				 &status='REPLACE',action='READWRITE',access="stream")
			write(10) [rt_r]
			close(10)
		end if

		deallocate(rt_s)
		deallocate(rt_r)
    end do
    !$OMP END DO
    !$OMP END PARALLEL
    
    !!!!! send each misfit_data_sum_list_local to misfit_data_sum_list to be accumulated.
    call mpi_allgatherv(misfit_data_sum_list_local, misfit_data_sum_recvcounts(rank+1), MPI_REAL8,& ! gather all elements from all arrays to one array and broadcast it to all processes.
                        &misfit_data_sum_list, misfit_data_sum_recvcounts, misfit_data_sum_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
    do ii=1,npicks ! accumulate in order so that result is consistent with the serial version.
      	misfit_data_sum = misfit_data_sum + misfit_data_sum_list(:,ii)
    end do
    deallocate(misfit_data_sum_list_local)
    misfit_data = misfit_data_sum

    !!!!! send each fcost_list_local to fcost_list to be accumulated.
    call mpi_allgatherv(fcost_list_local, fcost_recvcounts(rank+1), MPI_REAL8,& ! gather all elements from all arrays to one array and broadcast it to all processes.
                        &fcost_list, fcost_recvcounts, fcost_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
    do ii=1,npicks ! accumulate in order so that result is consistent with the serial version.
      	fcost = fcost + fcost_list(ii)
    end do
    deallocate(fcost_list_local)

    !!!!! send each g_vec_local to g_vec.
    call mpi_allgatherv(g_vec_local, g_vec_recvcounts(rank+1), MPI_REAL8,& ! gather all elements from all arrays to one array and broadcast it to all processes.
                        &g_vec, g_vec_recvcounts, g_vec_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
    deallocate(g_vec_local)
end subroutine grad_reflection_picks

! ---------------------------------------------------------------------------
! Smoothing used by flag_smooth_grad = 1.
!
! A = I - (Lz/dz)^2 Dzz - (Lx/dx)^2 Dxx, with reflecting (Neumann) second
! differences at the edges. A is symmetric positive definite, A*1 = 1 and
! it is an M-matrix, so A^-1 is symmetric, nonnegative and has unit row
! sums. The smoothing operator is S = A^-2 (two Bessel-filter passes).
!
! The joint inversion then optimises u, with coefficients
! w = w0 + S (u - w0), so the gradient with respect to u is exactly
! S^T dJ/dw = S dJ/dw. Smoothing the gradient alone (the previous approach)
! gave a direction that is not the gradient of the cost being minimised,
! which breaks the L-BFGS-B line search. The bounds apply to u; w stays
! close to them but is not strictly guaranteed to stay inside.
! ---------------------------------------------------------------------------
subroutine smooth_A(f, nz, nx, dx, dz, Lx, Lz, Af)
    use definitions
    implicit none
    integer, intent(in)           :: nz, nx
    real (kind=RPRE), intent(in)  :: f(nz,nx), dx, dz, Lx, Lz
    real (kind=RPRE), intent(out) :: Af(nz,nx)
    real (kind=RPRE) :: ax, az, fzz, fxx
    integer :: ix, iz
    ax = (Lx/dx)**2
    az = (Lz/dz)**2
    do ix = 1, nx
       do iz = 1, nz
          fzz = 0.0_RPRE
          fxx = 0.0_RPRE
          if (iz > 1)  fzz = fzz + f(iz-1,ix) - f(iz,ix)
          if (iz < nz) fzz = fzz + f(iz+1,ix) - f(iz,ix)
          if (ix > 1)  fxx = fxx + f(iz,ix-1) - f(iz,ix)
          if (ix < nx) fxx = fxx + f(iz,ix+1) - f(iz,ix)
          Af(iz,ix) = f(iz,ix) - az*fzz - ax*fxx
       end do
    end do
end subroutine smooth_A

! Solve A y = b by conjugate gradients (A is SPD).
subroutine smooth_Ainv(b, nz, nx, dx, dz, Lx, Lz, y)
    use definitions
    implicit none
    integer, intent(in)           :: nz, nx
    real (kind=RPRE), intent(in)  :: b(nz,nx), dx, dz, Lx, Lz
    real (kind=RPRE), intent(out) :: y(nz,nx)
    real (kind=RPRE), dimension(nz,nx) :: r, p, Ap
    real (kind=RPRE) :: rr, rr_new, alpha, bnorm
    integer :: it
    y = b
    call smooth_A(y, nz, nx, dx, dz, Lx, Lz, Ap)
    r = b - Ap
    p = r
    rr = sum(r*r)
    bnorm = sqrt(sum(b*b))
    if (bnorm == 0.0_RPRE) return
    do it = 1, nz*nx
       if (sqrt(rr) <= 1.0e-13_RPRE*bnorm) exit
       call smooth_A(p, nz, nx, dx, dz, Lx, Lz, Ap)
       alpha = rr/sum(p*Ap)
       y = y + alpha*p
       r = r - alpha*Ap
       rr_new = sum(r*r)
       p = r + (rr_new/rr)*p
       rr = rr_new
    end do
end subroutine smooth_Ainv

! S f = A^-1 A^-1 f
subroutine smooth_S(f, nz, nx, dx, dz, Lx, Lz, Sf)
    use definitions
    implicit none
    integer, intent(in)           :: nz, nx
    real (kind=RPRE), intent(in)  :: f(nz,nx), dx, dz, Lx, Lz
    real (kind=RPRE), intent(out) :: Sf(nz,nx)
    real (kind=RPRE), dimension(nz,nx) :: tmp
    call smooth_Ainv(f, nz, nx, dx, dz, Lx, Lz, tmp)
    call smooth_Ainv(tmp, nz, nx, dx, dz, Lx, Lz, Sf)
end subroutine smooth_S

end module grad_loop_tools
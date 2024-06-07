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

	real (kind=RPRE), dimension(:,:,:), allocatable :: dJdw_list_local ! local values of dJdw.
	real (kind=RPRE), dimension(nz,nx,npicks)       :: dJdw_list ! gathered values of dJdw.

    real (kind=RPRE), dimension(:,:), allocatable :: g_vec_local ! local values of g_vec.
    
    call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)

    allocate(fcost_list_local(idxStart:idxEnd))
	allocate(misfit_data_sum_list_local(9,idxStart:idxEnd))
	allocate(dJdw_list_local(nz,nx,idxStart:idxEnd))
    allocate(g_vec_local(6,idxStart:idxEnd))

	!$OMP PARALLEL DEFAULT(NONE) &
	!$OMP PRIVATE(ts, tr, nt_s, nt_r, flag_t_s, flag_t_r, m0_aux, d_pick_aux, &
	!$OMP         dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r, misfit_data_aux, fcost0, rayfile_out) &
	!$OMP SHARED(idxStart, idxEnd, m_vec, dt, d_pick, flag_reg, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2,&
	!$OMP        xLim, zLim, C, h, lambda, g_vec_local, d_calc, flag_plot_ray, outdata_dir, fcost_list_local,&
	!$OMP        misfit_data_sum_list_local, dJdw_list_local)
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

		! computation of the gradient
		if (flag_reg==0) then
			call tworays_grad(m0_aux, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_aux,&
							  &nt_s, nt_r, flag_t_s, flag_t_r,&
							  &dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r)
		elseif(flag_reg==1) then
			call tworays_grad_tv_norm(m0_aux, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_aux,&
									  &nt_s, nt_r, flag_t_s, flag_t_r, h, lambda,&
									  &dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r)
		elseif(flag_reg==2) then
			call tworays_grad_tikhonov(m0_aux, coeffs_v, coeffs_mirror, nz, nx, dg1, dg2, dt, xLim, zLim, C, d_pick_aux,&
									   &nt_s, nt_r, flag_t_s, flag_t_r, h, lambda,&
									   &dJdw0, g_vec_aux, d_calc_aux, rt_s, rt_r)
		else
			print*,'Error: Unknown regularization type. Please set the regularization parameter (flag_reg) properly.'
			stop
		end if

		g_vec_local(:,ii)  = g_vec_aux
		d_calc(:,ii) = d_calc_aux
		dJdw_list_local(:,:,ii) = dJdw0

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

	!!!!! send each dJdw_list_local to dJdw_list
	call mpi_allgatherv(dJdw_list_local, nz*nx*(idxEnd - idxStart + 1), MPI_REAL8,&
                        &dJdw_list, dJdw_recvcounts, dJdw_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
	dJdw(:,:) = 0.0d0
	do ii=1,npicks ! accumulate in order so that result is consistent with the serial version.
		dJdw = dJdw + dJdw_list(:,:,ii)
	end do
	deallocate(dJdw_list_local)
    
    !!!!! send each g_vec_local to g_vec
    call mpi_allgatherv(g_vec_local, 6*(idxEnd - idxStart + 1), MPI_REAL8,&
                        &g_vec, g_vec_recvcounts, g_vec_displs,&
                        &MPI_REAL8, MPI_COMM_WORLD, mpierr)
    deallocate(g_vec_local)

    f_reg=0.0
    if (flag_reg==1) then
		call Jeval_tv_norm_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,fcost_reg)
		fcost = fcost  + lambda*fcost_reg
		f_reg = fcost_reg
    elseif (flag_reg==2) then
		call Jeval_tikhonov_all_h(xLim, zLim, dg1, dg2, coeffs_v, nz, nx, h,fcost_reg)
		fcost = fcost  + lambda*fcost_reg
		f_reg = fcost_reg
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

subroutine LaplaceSmoothing2D(data_in, nx, nz, dx, dz, Lx, Lz, data_out)
    use definitions

    real (kind=RPRE), intent(in)  :: data_in(nx,nz)
    real (kind=RPRE), intent(in)  :: dx, dz, Lx, Lz
    integer, intent(in)           :: nx, nz
    real (kind=RPRE), intent(out) :: data_out(nx,nz)
    
    real (kind=RPRE), dimension(:), allocatable :: data_vector
    real (kind=RPRE), dimension(:), allocatable :: data_out1, data_out2
    integer :: i, j, n

    n = nx*nz
    
    allocate(data_vector(n))
    allocate(data_out1(n))
    allocate(data_out2(n))
    
    data_vector = reshape(data_in, [n])
    
    call BesselSmoothing2D(data_vector, n, nx, nz, dx, dz, Lx, Lz, data_out1)
    call BesselSmoothing2D(data_out1, n, nx, nz, dx, dz, Lx, Lz, data_out2)
    
    data_out = reshape(data_out2, [nx,nz])

    deallocate(data_vector)
    deallocate(data_out1)
    deallocate(data_out2)

end subroutine LaplaceSmoothing2D

subroutine BesselSmoothing2D(data_in, n, nx, nz, dx, dz, Lx, Lz, data_out)
    use definitions

    real (kind=RPRE), intent(in)  :: data_in(n)
    real (kind=RPRE), intent(in)  :: dx, dz, Lx, Lz
    integer, intent(in)           :: nx, nz, n
    real (kind=RPRE), intent(out) :: data_out(n)
    
    real (kind=RPRE)                            :: BESSEL_TOL
    real (kind=RPRE)                            :: alpha, beta, pAp, rTr, nr
    integer                                     :: it, l_on
    real (kind=RPRE), dimension(:), allocatable :: p, r, Ab, Ap
    real (kind=RPRE), dimension(:), allocatable :: data_iter
    
    BESSEL_TOL = 1.0e-06
    
    it = 0
    l_on = nx * nz

    allocate(p(l_on))
    allocate(r(l_on))
    allocate(Ab(l_on))
    allocate(Ap(l_on))
    allocate(data_iter(l_on))

    data_iter = data_in
    
    call OneMinusWeightedLaplacian2D(data_iter, n, nx, nz, dx, dz, Lx, Lz, Ab)
    r = Ab - data_iter
    p = -r
    call Norm(r, l_on, nr)
    
    do while (nr > BESSEL_TOL .and. it /= l_on)
        call OneMinusWeightedLaplacian2D(p, n, nx, nz, dx, dz, Lx, Lz, Ap)
        call Dot(p, Ap, l_on, pAp)
        call Dot(r, r, l_on, rTr)
        alpha = rTr / pAp
        
        data_iter = data_iter + alpha * p
        r = r + alpha * Ap
        
        call Dot(r, r, l_on, beta)
        beta = beta /rTr
        p = beta * p - r
        
        it = it + 1
        call Norm(r, l_on, nr)
    end do
    
    data_out = data_iter

    deallocate(p)
    deallocate(r)
    deallocate(Ab)
    deallocate(Ap)
    deallocate(data_iter)

end subroutine BesselSmoothing2D

subroutine OneMinusWeightedLaplacian2D(vetor, n, nx, nz, dx, dz, Lx, Lz, Ab)
    use definitions

    real (kind=RPRE), intent(in)  :: vetor(n)
    real (kind=RPRE), intent(in)  :: dx, dz, Lx, Lz
    integer, intent(in)           :: nx, nz, n
    real (kind=RPRE), intent(out) :: Ab(nx*nz)
    
    real (kind=RPRE)                   :: Lx_1, Lz_1
    real (kind=RPRE), dimension(nz,nx) :: f, f_out
    real (kind=RPRE)                   :: f_XX, f_ZZ
    integer                            :: ix, iz
    
    Lx_1 = Lx * Lx / (dx * dx)
    Lz_1 = Lz * Lz / (dz * dz)
    
    f_out = 0.0
    f = reshape(vetor, [nz,nx])
    
    f_out(1,:)  = f(1,:)
    f_out(nz,:) = f(nz,:)
    f_out(:,1)  = f(:,1)
    f_out(:,nx) = f(:,nx)
    
    do ix=2,nx-1
       do iz=2,nz-1
           f_XX = f(iz,ix+1) - 2*f(iz,ix) + f(iz,ix-1)
           f_ZZ = f(iz+1,ix) - 2*f(iz,ix) + f(iz-1,ix)
           
           f_out(iz,ix) = f(iz,ix) - Lz_1*f_ZZ - Lx_1*f_XX
       end do
    end do

    Ab = reshape(f_out, [nx*nz])

end subroutine OneMinusWeightedLaplacian2D

subroutine Norm(vetor, n, output) 
    use definitions

    integer, intent(in)           :: n
    real (kind=RPRE), intent(in)  :: vetor(n)
    real (kind=RPRE), intent(out) :: output
    
    real (kind=RPRE)  :: sqrt
    real (kind=RPRE)  :: Dot_result
    
    call Dot(vetor, vetor, n, Dot_result)
    output = sqrt(Dot_result)

end subroutine Norm

subroutine Dot(vetor1, vetor2, n, output)
    use definitions
    
    integer, intent(in)           :: n
    real (kind=RPRE), intent(in)  :: vetor1(n), vetor2(n)
    real (kind=RPRE), intent(out) :: output
    integer                       :: i
    
    output = 0.0
    
    do i = 1, n
        output = output + vetor1(i) * vetor2(i)
    end do

end subroutine Dot

end module grad_loop_tools
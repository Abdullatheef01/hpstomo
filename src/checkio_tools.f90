module checkio_tools
implicit none

contains

!---------------------------------------------------------------------
! Subroutine file_command_arguments
!---------------------------------------------------------------------
subroutine file_command_arguments(vel_infile, picksfile_r, modelfile_r,&
                                  &dz, dx, nz, nx, dg1, dg2, dt, flag_loc,&
                                  &flag_joint, flag_eqmodel, flag_reg, flag_debug_files,&
                                  &flag_smooth_grad, L_x, L_z,&
                                  &v0, h, lambda, sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT,&
                                  &factr, pgtol, iter_max_loc, iter_max_joint, indata_dir,&
                                  &outdata_dir, npicks_r, flag_bounded, v_down, v_up,&
                                  &t_down, t_up, theta_down, theta_up)

  use definitions
  use mpi
  implicit none
  character (len = CLEN), intent(inout) :: vel_infile
  character (len = CLEN), intent(inout) :: picksfile_r, modelfile_r
  character (len = CLEN), intent(inout) :: indata_dir, outdata_dir
  integer (kind = IPRE), intent(inout)  :: nz, nx
  integer (kind = IPRE), intent(inout)  :: npicks_r, iter_max_loc, iter_max_joint
  integer (kind = IPRE), intent(inout)  :: flag_eqmodel, flag_loc, flag_joint
  integer (kind = IPRE), intent(inout)  :: flag_debug_files, flag_smooth_grad
  integer (kind = IPRE), intent(inout)  :: flag_bounded
  integer (kind = IPRE), intent(inout)  :: L_x, L_z
  integer (kind = IPRE), intent(inout)  :: flag_reg
  real (kind=RPRE), intent(inout)       :: dg1, dg2, dt, h, lambda, v0
  real (kind=RPRE), intent(inout)       :: dz, dx
  real (kind=RPRE), intent(inout)       :: sigmaX, sigmaZ, sigmaPx, sigmaPz, sigmaT
  real (kind=RPRE), intent(inout)       :: factr, pgtol
  real (kind=RPRE), intent(inout)       :: v_down, v_up
  real (kind=RPRE), intent(inout)       :: t_down, t_up, theta_down, theta_up
  integer (kind = IPRE)  :: nargin
  character (len = CLEN) :: parfile
  character (len = CLEN) :: argin, argname, argval
  character (len = CLEN) :: parfile_line, parname, parval
  integer :: st = 0
  integer :: rank, mpierr !mpi vars

  parfile          = 'config.par'
  npicks_r         = 0
  nz               = 171
  nx               = 331
  dz               = 0.02
  dx               = 0.02
  dg1              = 0.2
  dg2              = 0.2
  dt               = 0.001
  iter_max_loc     = 150
  iter_max_joint   = 150
  h                = 0.05
  lambda           = 0.05
  sigmaX           = 1.0
  sigmaZ           = 1.0
  sigmaPx          = 1.0
  sigmaPz          = 1.0
  sigmaT           = 1.0
  factr            = 1.0d+7
  pgtol            = 1.0d-5
  flag_bounded     = 1
  v_down           = 1.4
  v_up             = 4.0
  t_down           = 0.0
  t_up             = 4.0
  theta_down       = 0.5
  theta_up         = 1.5
  flag_reg         = 0
  flag_loc         = 1
  flag_joint       = 1
  flag_eqmodel     = 0
  flag_debug_files = 0
  flag_smooth_grad = 0
  L_x              = 2
  L_z              = 2
  v0               = 1.5
  indata_dir       = 'input_data'
  vel_infile       = 'vin.bin'
  picksfile_r      = 'picksfile_r.bin'
  modelfile_r      = 'modelin_r.bin'
  outdata_dir      = 'output_data'

  call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)

  nargin = command_argument_count()
  if (nargin .eq. 1) then
    call get_command_argument(1, argin)
    call split_argument(argin, argname, argval)

    if (argname .eq. "input") then
      parfile = argval
    else
      if (rank == 0) then
        print*,'Error: Unknown argument. Please enter the file name in the input argument.'
      end if
      stop
    end if

    !open the file
    open(unit=15, iostat=st, file=parfile, status='old')

    readline:do
      !read one line of the file
      read(15, '(A)', iostat=st) parfile_line
      
      !check for the end of file...
      if (st .LT. 0) then
        ! ... and exit
        exit readline
      end if
      
      !split the line
      call split_line(parfile_line, parname, parval)
      !set the parameter values
      if (parname .eq. "npicks_r") then
        read(parval, *) npicks_r
      elseif (parname .eq. "nz") then
        read(parval, *) nz
      elseif (parname .eq. "nx") then
        read(parval, *) nx
      elseif (parname .eq. "dz") then
        read(parval, *) dz
      elseif (parname .eq. "dx") then
        read(parval, *) dx
      elseif (parname .eq. "dg1") then
        read(parval, *) dg1
      elseif (parname .eq. "dg2") then
        read(parval, *) dg2
      elseif (parname .eq. "dt") then
        read(parval, *) dt
      elseif (parname .eq. "iter_max_loc") then
        read(parval, *) iter_max_loc
      elseif (parname .eq. "iter_max_joint") then
        read(parval, *) iter_max_joint
      elseif (parname .eq. "h") then
        read(parval, *) h
      elseif (parname .eq. "lambda") then
        read(parval, *) lambda
      elseif (parname .eq. "sigmaX") then
        read(parval, *) sigmaX
      elseif (parname .eq. "sigmaZ") then
        read(parval, *) sigmaZ
      elseif (parname .eq. "sigmaPx") then
        read(parval, *) sigmaPx
      elseif (parname .eq. "sigmaPz") then
        read(parval, *) sigmaPz
      elseif (parname .eq. "sigmaT") then
        read(parval, *) sigmaT
      elseif (parname .eq. "factr") then
        read(parval, *) factr
      elseif (parname .eq. "pgtol") then
        read(parval, *) pgtol
      elseif (parname .eq. "flag_bounded") then
        read(parval, *) flag_bounded
      elseif (parname .eq. "v_down") then
        read(parval, *) v_down
      elseif (parname .eq. "v_up") then
        read(parval, *) v_up
      elseif (parname .eq. "t_down") then
        read(parval, *) t_down
      elseif (parname .eq. "t_up") then
        read(parval, *) t_up
      elseif (parname .eq. "theta_down") then
        read(parval, *) theta_down
      elseif (parname .eq. "theta_up") then
        read(parval, *) theta_up
      elseif (parname .eq. "flag_reg") then
        read(parval, *) flag_reg
      elseif (parname .eq. "flag_loc") then
        read(parval, *) flag_loc
      elseif (parname .eq. "flag_joint") then
        read(parval, *) flag_joint
      elseif (parname .eq. "flag_eqmodel") then
        read(parval, *) flag_eqmodel
      elseif (parname .eq. "flag_debug_files") then
        read(parval, *) flag_debug_files
      elseif (parname .eq. "flag_smooth_grad") then
        read(parval, *) flag_smooth_grad
      elseif (parname .eq. "L_x") then
        read(parval, *) L_x
      elseif (parname .eq. "L_z") then
        read(parval, *) L_z
      elseif (parname .eq. "v0") then
        read(parval, *) v0
      elseif (parname .eq. "indata_dir") then
        read(parval, *) indata_dir
      elseif (parname .eq. "infile") then
        read(parval, *) vel_infile
      elseif (parname .eq. "picksfile_r") then
        read(parval, *) picksfile_r
      elseif (parname .eq. "modelfile_r") then
        read(parval, *) modelfile_r
      elseif (parname .eq. "outdata_dir") then
        read(parval, *) outdata_dir
      else
        if (rank == 0) then
          print *, "Error: Unknown argument '" // trim(parname) // "'."
        end if
        stop
      end if

    end do readline

    !close the file
    close(unit=15, iostat=st)

  else
    if (rank == 0) then
    	print*, 'Error: Unknown argument. Please enter the file name in the input argument.'
    end if
    stop

  end if

end subroutine file_command_arguments

!---------------------------------------------------------------------
! Subroutine split_line
!---------------------------------------------------------------------
subroutine split_line(argin, argname, argval)
  use definitions
  implicit none
  character(len = *), intent(in) :: argin
  character(len = *), intent(out) :: argname, argval
  integer(kind = IPRE) :: i, idx

  idx = 0
  do i = 1, len_trim(argin)
    if (argin(i:i) .eq. " ") then
      idx = i
      exit
    end if
  end do
  argname = trim(argin(:idx-1))
  argval = trim(argin(idx+1:))
  return
end subroutine split_line

!---------------------------------------------------------------------
! Subroutine command_arguments
!---------------------------------------------------------------------
subroutine command_arguments(parfile)

  use definitions
  use mpi
  implicit none
  character (len = CLEN), intent(inout) :: parfile
  integer (kind = IPRE)  :: i, nargin
  character (len = CLEN) :: argin, argname, argval
  logical :: input = .false.
  integer :: rank, mpierr !mpi vars

  parfile        = 'config.par'

  nargin = command_argument_count()
  !if (nargin .eq. 0) then
    !call system("clear")
    !call system("more src/seisloc_doc.txt")
    !stop
  !end if

  do i = 1, nargin
    call get_command_argument(i, argin)
    call split_argument(argin, argname, argval)

    if (argname .eq. "input") then
      parfile = argval
      input = .true.
    else
      call mpi_comm_rank(MPI_COMM_WORLD, rank, mpierr)
      if (rank == 0) then
        print *, "Error: Unknown argument '" // trim(argname) // "'."
      end if
    stop
    end if
  end do

  !if (.not. input) then
  !	stop "Error: No input file."
  !end if
  !return

end subroutine command_arguments

!---------------------------------------------------------------------
! Subroutine split_argument
!---------------------------------------------------------------------
subroutine split_argument(argin, argname, argval)
  use definitions
  implicit none
  character(len = *), intent(in) :: argin
  character(len = *), intent(out) :: argname, argval
  integer(kind = IPRE) :: i, idx

  idx = 0
  do i = 1, len_trim(argin)
    if (argin(i:i) .eq. "=") then
      idx = i
      exit
    end if
  end do
  argname = trim(argin(:idx-1))
  argval = trim(argin(idx+1:))
  return
end subroutine split_argument

character(len=20) function str(k)
!   "Convert an integer to string."
  implicit none
  integer, intent(in) :: k
  write (str, *) k
  str = adjustl(str)
end function str

end module checkio_tools
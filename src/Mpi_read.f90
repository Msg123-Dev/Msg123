module mpi_read
  ! -- modules
  use, intrinsic :: iso_fortran_env, only: iostat_end
  use kind_module, only: I4, SP, DP
  use utility_module, only: st_mpi, write_err_read, write_err_stop
  use mpi_utility, only: mpimax_val
  use initial_module, only: in_type, st_sim, st_grid, st_init, conv_unit_sec
  use mpi

  implicit none
  private
  public :: open_mpi_read_file, open_mpi_write_file
  public :: set_int4_fview, set_real4_fview, set_real8_fview
  public :: read_mpi_restf, read_mpi_head, read_mpi_file, read_dist_file
  public :: skip_mpi_file, skip_mpi_file_int, close_mpi_file
  public :: read_dist_calcreg, read_dist_seaval

  interface read_mpi_head
    module procedure read_mpi_i4head
    module procedure read_mpi_r4head
    module procedure read_mpi_r8head
  end interface

  interface read_mpi_file
    module procedure read_mpi_i4
    module procedure read_mpi_r4
    module procedure read_mpi_r8
  end interface

  interface read_dist_file
    module procedure read_dist_i4
    module procedure read_dist_r4
    module procedure read_dist_r8
  end interface

  ! -- local
  integer(I4) :: gview2d, gview3d

  contains

  subroutine open_mpi_read_file(stop_flag, write_flag, mpi_path, err_mes, mpi_fh, mpi_ier)
  !*********************************************************************************************
  ! open_mpi_read_file -- Open mpi read file
  !*********************************************************************************************
    ! -- module
    use mpi_initfin, only: abort_proc
    use utility_module, only: log_fnum, write_success
    use mpi_utility, only: mpisum_val
    ! -- inout
    integer(I4), intent(in) :: stop_flag, write_flag
    character(*), intent(in) :: mpi_path, err_mes
    integer(I4), intent(out) :: mpi_fh
    integer(I4), intent(out), optional :: mpi_ier
    ! -- local
    integer(I4) :: ierr, miss_num, sum_miss, max_ierr
    logical :: exist_flag
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; miss_num = 0
    inquire(file=mpi_path, exist=exist_flag)
    if (.not. exist_flag) then
      miss_num = 1
    end if
    ! -- Sum value for MPI (val)
      call mpisum_val(miss_num, "missing "//err_mes//" file", sum_miss)

    if (sum_miss > 0 .and. sum_miss < st_mpi%totn) then
      if (st_mpi%rank == 0) then
        write(log_fnum,'(a)') "Error!! Check that every rank can read the "//err_mes//" file."
        flush(log_fnum)
      end if
      call abort_proc(st_mpi%rank, log_fnum)
    else if (sum_miss > 0) then
      ierr = MPI_ERR_NO_SUCH_FILE ; mpi_fh = MPI_FILE_NULL
    else
      call MPI_FILE_OPEN(st_mpi%comm, mpi_path, MPI_MODE_RDONLY, MPI_INFO_NULL, mpi_fh, ierr)
      if (stop_flag == 1) then
        if (ierr /= MPI_SUCCESS) then
          call write_err_stop("Open "//err_mes//" file.")
        end if
      else
        ! -- Max value for MPI (val)
          call mpimax_val(ierr, "open "//err_mes//" file error", max_ierr)
        ierr = max_ierr
      end if
    end if

    if (ierr == MPI_SUCCESS) then
      if (st_mpi%rank == 0 .and. write_flag == 1) then
        call write_success("Open "//err_mes//" file", mpi_fh)
      end if
    else if (stop_flag == 1) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Open "//err_mes//" file.")
      end if
    end if

    if (present(mpi_ier)) then
      mpi_ier = ierr
    end if

  end subroutine open_mpi_read_file

  subroutine open_mpi_write_file(mpi_path, err_mes, mpi_fh)
  !*********************************************************************************************
  ! open_mpi_write_file -- Open mpi write file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: mpi_path, err_mes
    integer(I4), intent(out) :: mpi_fh
    ! -- local
    integer(I4) :: ierr
    integer(KIND=MPI_OFFSET_KIND) :: offset
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_FILE_OPEN(st_mpi%comm, mpi_path, MPI_MODE_CREATE + MPI_MODE_WRONLY, MPI_INFO_NULL,&
                       mpi_fh, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Open "//err_mes//" file.")
    end if

    offset = 0
    call MPI_FILE_SET_SIZE(mpi_fh, offset, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Set size "//err_mes//" file.")
    end if

  end subroutine open_mpi_write_file

  subroutine set_int4_fview(fileh, file_view, err_mes)
  !*********************************************************************************************
  ! set_int4_fview -- Set int4 file view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh, file_view
    character(*), intent(in) :: err_mes
    ! -- local
    integer(I4) :: ierr
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; head_dis = 0
    call MPI_FILE_SET_VIEW(fileh, head_dis, MPI_INTEGER, file_view, "native", MPI_INFO_NULL,&
                           ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Set view "//err_mes//" file.")
    end if

  end subroutine set_int4_fview

  subroutine set_real4_fview(fileh, file_view, err_mes)
  !*********************************************************************************************
  ! set_real4_fview -- Set real4 file view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh, file_view
    character(*), intent(in) :: err_mes
    ! -- local
    integer(I4) :: ierr
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; head_dis = 0
    call MPI_FILE_SET_VIEW(fileh, head_dis, MPI_REAL4, file_view, "native", MPI_INFO_NULL, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Set view "//err_mes//" file.")
    end if

  end subroutine set_real4_fview

  subroutine set_real8_fview(fileh, file_view, err_mes)
  !*********************************************************************************************
  ! set_real8_fview -- Set real8 file view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh, file_view
    character(*), intent(in) :: err_mes
    ! -- local
    integer(I4) :: ierr
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; head_dis = 0
    call MPI_FILE_SET_VIEW(fileh, head_dis, MPI_REAL8, file_view, "native", MPI_INFO_NULL, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Set view "//err_mes//" file.")
    end if

  end subroutine set_real8_fview

  subroutine read_mpi_restf(fileh, calc_num, rest_time, rest_delt, calc_init)
  !*********************************************************************************************
  ! read_mpi_restf -- Read mpi restart file
  !*********************************************************************************************
    ! -- module
    use constval_module, only: DZERO
    ! -- inout
    integer(I4), intent(in) :: fileh, calc_num
    real(DP), intent(out) :: rest_time, rest_delt
    real(DP), intent(out) :: calc_init(:)
    ! -- local
    integer(I4) :: i, ierr
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: read_pos, delt_offset, file_size
    real(DP), allocatable :: read_rest(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(istat(MPI_STATUS_SIZE), read_rest(calc_num+2))
    !$omp parallel
    !$omp do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, calc_num+2
      read_rest(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    call MPI_FILE_GET_POSITION(fileh, read_pos, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Read restart file in MPI program.")
    end if
    call MPI_FILE_GET_BYTE_OFFSET(fileh, read_pos+calc_num+1, delt_offset, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(fileh)
    end if
    call MPI_FILE_GET_SIZE(fileh, file_size, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(fileh)
    end if
    if (file_size == delt_offset+8) then
      call MPI_FILE_READ_ALL(fileh, read_rest, calc_num+2, MPI_REAL8, istat, ierr)
    else if (file_size == delt_offset) then
      call MPI_FILE_READ_ALL(fileh, read_rest, calc_num+1, MPI_REAL8, istat, ierr)
    else
      call write_err_stop("Initial file size does not match calculation cells.")
    end if
    if (ierr /= MPI_SUCCESS) then
      call write_err_stop("Read restart file in MPI program.")
    end if

    rest_time = read_rest(1) ; rest_delt = read_rest(calc_num+2)

    !$omp parallel do private(i)
    do i = 1, calc_num
      calc_init(i) = read_rest(i+1)
    end do
    !$omp end parallel do

    deallocate(istat, read_rest)

  end subroutine read_mpi_restf

  subroutine read_mpi_i4head(fileh, ierr, head_out)
  !*********************************************************************************************
  ! read_mpi_i4head -- Read mpi integer header
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh
    integer(I4), intent(out) :: ierr
    integer(I4), intent(out) :: head_out
    ! -- local
    integer(I4) :: i, max_ierr, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    allocate(istat(MPI_STATUS_SIZE))
    !$omp parallel do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end parallel do

    call MPI_FILE_GET_POSITION(fileh, head_dis, ierr)
    ! -- Max value for MPI (val)
      call mpimax_val(ierr, "get position of header error", max_ierr)
    ierr = max_ierr
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_read(fileh)
      end if
    end if

    ! -- Get end flag (end_flag)
      call get_end_flag(fileh, head_dis, 4, end_flag)
    if (end_flag == 1) then
      ierr = iostat_end
    else
      call MPI_FILE_READ_AT_ALL(fileh, head_dis, head_out, 1, MPI_INTEGER, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
    end if

    deallocate(istat)

  end subroutine read_mpi_i4head

  subroutine read_mpi_r4head(fileh, ierr, head_out)
  !*********************************************************************************************
  ! read_mpi_r4head -- Read mpi real4 header
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh
    integer(I4), intent(out) :: ierr
    real(SP), intent(out) :: head_out
    ! -- local
    integer(I4) :: i, max_ierr, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    allocate(istat(MPI_STATUS_SIZE))
    !$omp parallel do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end parallel do

    call MPI_FILE_GET_POSITION(fileh, head_dis, ierr)
    ! -- Max value for MPI (val)
      call mpimax_val(ierr, "get position of header error", max_ierr)
    ierr = max_ierr
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_read(fileh)
      end if
    end if

    ! -- Get end flag (end_flag)
      call get_end_flag(fileh, head_dis, 4, end_flag)
    if (end_flag == 1) then
      ierr = iostat_end
    else
      call MPI_FILE_READ_AT_ALL(fileh, head_dis, head_out, 1, MPI_REAL4, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
    end if

    deallocate(istat)

  end subroutine read_mpi_r4head

  subroutine read_mpi_r8head(fileh, ierr, head_out)
  !*********************************************************************************************
  ! read_mpi_r8head -- Read mpi real8 header
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: fileh
    integer(I4), intent(out) :: ierr
    real(DP), intent(out) :: head_out
    ! -- local
    integer(I4) :: i, max_ierr, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: head_dis
    !-------------------------------------------------------------------------------------------
    allocate(istat(MPI_STATUS_SIZE))
    !$omp parallel do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end parallel do

    call MPI_FILE_GET_POSITION(fileh, head_dis, ierr)
    ! -- Max value for MPI (val)
      call mpimax_val(ierr, "get position of header error", max_ierr)
    ierr = max_ierr
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_read(fileh)
      end if
    end if

    ! -- Get end flag (end_flag)
      call get_end_flag(fileh, head_dis, 8, end_flag)
    if (end_flag == 1) then
      ierr = iostat_end
    else
      call MPI_FILE_READ_AT_ALL(fileh, head_dis, head_out, 1, MPI_REAL8, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
    end if

    deallocate(istat)

  end subroutine read_mpi_r8head

  subroutine read_mpi_i4(ftype, int_ftype, fileh, read_num, read_out)
  !*********************************************************************************************
  ! read_mpi_i4 -- Read integer mpi file
  !*********************************************************************************************
    ! -- module
    use constval_module, only: INOVAL
    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, read_num
    integer(I4), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: i, ierr, mpi_rnum, end_flag
    integer(I4), allocatable :: istat(:)
    integer(I4), allocatable :: read_val(:)
    integer(KIND=MPI_OFFSET_KIND) :: read_pos
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(istat(MPI_STATUS_SIZE))

    if (ftype == in_type(7) .or. int_ftype == 0) then
      mpi_rnum = read_num
      allocate(read_val(mpi_rnum))
    else
      mpi_rnum = read_num + 1
      allocate(read_val(mpi_rnum))
    end if

    !$omp parallel
    !$omp do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, mpi_rnum
      read_val(i) = INOVAL
    end do
    !$omp end do
    !$omp end parallel

    if (mpi_rnum > 0) then
      call MPI_FILE_GET_POSITION(fileh, read_pos, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
      ! -- Get end flag (end_flag)
        call get_end_flag(fileh, read_pos+mpi_rnum-1, 4, end_flag)
      if (end_flag == 1) then
        call write_err_read(fileh)
      end if
    end if
    call MPI_FILE_READ_ALL(fileh, read_val, mpi_rnum, MPI_INTEGER, istat, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(fileh)
    end if

    if (ftype == in_type(7) .or. int_ftype == 0) then
      !$omp parallel do private(i)
      do i = 1, mpi_rnum
        read_out(i) = read_val(i)
      end do
      !$omp end parallel do
    else
      !$omp parallel do private(i)
      do i = 1, read_num
        read_out(i) = read_val(i+1)
      end do
      !$omp end parallel do
    end if

    deallocate(istat, read_val)

  end subroutine read_mpi_i4

  subroutine read_mpi_r4(ftype, int_ftype, fileh, read_num, read_out)
  !*********************************************************************************************
  ! read_mpi_r4 -- Read real4 mpi file
  !*********************************************************************************************
    ! -- module
    use constval_module, only: SNOVAL
    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, read_num
    real(SP), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: i, ierr, mpi_rnum, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: read_pos
    real(SP), allocatable :: read_val(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(istat(MPI_STATUS_SIZE))

    if (ftype == in_type(7) .or. int_ftype == 0) then
      mpi_rnum = read_num
      allocate(read_val(mpi_rnum))
    else
      mpi_rnum = read_num + 1
      allocate(read_val(mpi_rnum))
    end if

    !$omp parallel
    !$omp do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, mpi_rnum
      read_val(i) = SNOVAL
    end do
    !$omp end do
    !$omp end parallel

    if (mpi_rnum > 0) then
      call MPI_FILE_GET_POSITION(fileh, read_pos, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
      ! -- Get end flag (end_flag)
        call get_end_flag(fileh, read_pos+mpi_rnum-1, 4, end_flag)
      if (end_flag == 1) then
        call write_err_read(fileh)
      end if
    end if
    call MPI_FILE_READ_ALL(fileh, read_val, mpi_rnum, MPI_REAL4, istat, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(fileh)
    end if

    if (ftype == in_type(7) .or. int_ftype == 0) then
      !$omp parallel do private(i)
      do i = 1, mpi_rnum
        read_out(i) = read_val(i)
      end do
      !$omp end parallel do
    else
      !$omp parallel do private(i)
      do i = 1, read_num
        read_out(i) = read_val(i+1)
      end do
      !$omp end parallel do
    end if

    deallocate(istat, read_val)

  end subroutine read_mpi_r4

  subroutine read_mpi_r8(ftype, int_ftype, fileh, read_num, read_out)
  !*********************************************************************************************
  ! read_mpi_r8 -- Read real8 mpi file
  !*********************************************************************************************
    ! -- module
    use constval_module, only: DNOVAL
    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, read_num
    real(DP), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: i, ierr, mpi_rnum, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: read_pos
    real(DP), allocatable :: read_val(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(istat(MPI_STATUS_SIZE))

    if (ftype == in_type(7) .or. int_ftype == 0) then
      mpi_rnum = read_num
      allocate(read_val(mpi_rnum))
    else
      mpi_rnum = read_num + 1
      allocate(read_val(mpi_rnum))
    end if

    !$omp parallel
    !$omp do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, mpi_rnum
      read_val(i) = DNOVAL
    end do
    !$omp end do
    !$omp end parallel

    if (mpi_rnum > 0) then
      call MPI_FILE_GET_POSITION(fileh, read_pos, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fileh)
      end if
      ! -- Get end flag (end_flag)
        call get_end_flag(fileh, read_pos+mpi_rnum-1, 8, end_flag)
      if (end_flag == 1) then
        call write_err_read(fileh)
      end if
    end if
    call MPI_FILE_READ_ALL(fileh, read_val, mpi_rnum, MPI_REAL8, istat, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(fileh)
    end if

    if (ftype == in_type(7) .or. int_ftype == 0) then
      !$omp parallel do private(i)
      do i = 1, mpi_rnum
        read_out(i) = read_val(i)
      end do
      !$omp end parallel do
    else
      !$omp parallel do private(i)
      do i = 1, read_num
        read_out(i) = read_val(i+1)
      end do
      !$omp end parallel do
    end if

    deallocate(istat, read_val)

  end subroutine read_mpi_r8

  subroutine read_dist_i4(ftype, int_ftype, fileh, loc_num, glob_num, l2g_num, read_out)
  !*********************************************************************************************
  ! read_dist_i4 -- Read int4 distributed file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, loc_num, glob_num
    integer(I4), intent(in) :: l2g_num(:)
    integer(I4), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: ierr, dist_view
    logical :: head_flag
    !-------------------------------------------------------------------------------------------
    ierr = 0
    head_flag = (ftype /= in_type(7) .and. int_ftype /= 0)
    ! -- Set distributed view (dist_view)
      call set_dist_view(loc_num, glob_num, l2g_num, MPI_INTEGER, 4, head_flag, dist_view)
    ! -- Set int4 file view (int4_fview)
      call set_int4_fview(fileh, dist_view, "distributed input")
    call MPI_TYPE_FREE(dist_view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free distributed view.")
      end if
    end if

    ! -- Read int4 mpi file (mpi_i4)
      call read_mpi_i4(ftype, int_ftype, fileh, loc_num, read_out)

  end subroutine read_dist_i4

  subroutine read_dist_r4(ftype, int_ftype, fileh, loc_num, glob_num, l2g_num, read_out)
  !*********************************************************************************************
  ! read_dist_r4 -- Read real4 distributed file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, loc_num, glob_num
    integer(I4), intent(in) :: l2g_num(:)
    real(SP), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: ierr, dist_view
    logical :: head_flag
    !-------------------------------------------------------------------------------------------
    ierr = 0
    head_flag = (ftype /= in_type(7) .and. int_ftype /= 0)
    ! -- Set distributed view (dist_view)
      call set_dist_view(loc_num, glob_num, l2g_num, MPI_REAL4, 4, head_flag, dist_view)
    ! -- Set real4 file view (real4_fview)
      call set_real4_fview(fileh, dist_view, "distributed input")
    call MPI_TYPE_FREE(dist_view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free distributed view.")
      end if
    end if

    ! -- Read real4 mpi file (mpi_r4)
      call read_mpi_r4(ftype, int_ftype, fileh, loc_num, read_out)

  end subroutine read_dist_r4

  subroutine read_dist_r8(ftype, int_ftype, fileh, loc_num, glob_num, l2g_num, read_out)
  !*********************************************************************************************
  ! read_dist_r8 -- Read real8 distributed file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: ftype, int_ftype, fileh, loc_num, glob_num
    integer(I4), intent(in) :: l2g_num(:)
    real(DP), intent(out) :: read_out(:)
    ! -- local
    integer(I4) :: ierr, dist_view
    logical :: head_flag
    !-------------------------------------------------------------------------------------------
    ierr = 0
    head_flag = (ftype /= in_type(7) .and. int_ftype /= 0)
    ! -- Set distributed view (dist_view)
      call set_dist_view(loc_num, glob_num, l2g_num, MPI_REAL8, 8, head_flag, dist_view)
    ! -- Set real8 file view (real8_fview)
      call set_real8_fview(fileh, dist_view, "distributed input")
    call MPI_TYPE_FREE(dist_view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free distributed view.")
      end if
    end if

    ! -- Read real8 mpi file (mpi_r8)
      call read_mpi_r8(ftype, int_ftype, fileh, loc_num, read_out)

  end subroutine read_dist_r8

  subroutine set_dist_view(loc_num, glob_num, l2g_num, val_type, val_byte, head_flag, view_out)
  !*********************************************************************************************
  ! set_dist_view -- Set distributed view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num, glob_num, l2g_num(:), val_type, val_byte
    logical, intent(in) :: head_flag
    integer(I4), intent(out) :: view_out
    ! -- local
    integer(I4) :: i, ierr, tmptype, head_num, dist_num
    integer(I4), allocatable :: dist_block(:), dist_type(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: dist_dis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; head_num = 0
    if (head_flag) then
      head_num = 1
    end if
    dist_num = loc_num + head_num

    allocate(dist_block(dist_num), dist_dis(dist_num), dist_type(dist_num))
    !$omp parallel
    !$omp do private(i)
    do i = 1, dist_num
      dist_block(i) = 1
      dist_type(i) = val_type
      dist_dis(i) = 0_MPI_ADDRESS_KIND
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_num
      dist_dis(i+head_num) = int(l2g_num(i)-1+head_num, kind=MPI_ADDRESS_KIND)*val_byte
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(dist_num, dist_block, dist_dis, dist_type, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype for distributed view.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(glob_num+head_num, kind=MPI_ADDRESS_KIND)*val_byte
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, view_out, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype for distributed view.")
      end if
    end if
    call MPI_TYPE_COMMIT(view_out, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype for distributed view.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype for distributed view.")
      end if
    end if

    deallocate(dist_block, dist_dis, dist_type)

  end subroutine set_dist_view

  subroutine skip_mpi_file(ftype, fnum, fview, fmulti, err_mes, fetime)
  !*********************************************************************************************
  ! skip_mpi_file -- Skip mpi file
  !*********************************************************************************************
    ! -- module
    use utility_module, only: get_ilen, conv_i2s
    ! -- inout
    integer(I4), intent(in) :: ftype, fnum, fview
    real(DP), intent(in) :: fmulti
    character(*), intent(in) :: err_mes
    real(DP), intent(out) :: fetime
    ! -- local
    integer(I4) :: i, ierr, max_ierr, time_flag, read_count, end_flag
    integer(I4), allocatable :: istat(:)
    integer(KIND=MPI_OFFSET_KIND) :: head_dis, read_head
    real(SP) :: read_etime
    character(:), allocatable :: str_fnum
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; head_dis = 0
    allocate(istat(MPI_STATUS_SIZE))
    !$omp parallel do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end parallel do

    allocate(character(get_ilen(fnum)) :: str_fnum)
    call conv_i2s(fnum, str_fnum)

    if (ftype == in_type(4)) then
      call set_2dgrid_view(err_mes)
      call MPI_FILE_SET_VIEW(fnum, head_dis, MPI_REAL4, gview2d, "native", MPI_INFO_NULL, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_stop("Set view "//err_mes//" in MPI program.")
      end if
      read_count = st_grid%nx*st_grid%ny+1
    else if (ftype == in_type(6)) then
      call set_3dgrid_view(err_mes)
      call MPI_FILE_SET_VIEW(fnum, head_dis, MPI_REAL4, gview3d, "native", MPI_INFO_NULL, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_stop("Set view "//err_mes//" in MPI program.")
      end if
      read_count= st_grid%nxyz+1
    else
      read_count = 0
    end if

    time_flag = 0 ; read_head = 0
    do while (time_flag == 0)
      ! -- Get end flag (end_flag)
        call get_end_flag(fnum, head_dis, 4, end_flag)
      if (end_flag == 1 .and. head_dis > 0) then
        read_head = (head_dis-1)*read_count*I4
        call MPI_FILE_SET_VIEW(fnum, read_head, MPI_REAL4, fview, "native", MPI_INFO_NULL, ierr)
        if (ierr /= MPI_SUCCESS) then
          call write_err_stop("Set view "//err_mes//" in MPI program.")
        end if
        exit
      else if (end_flag == 1) then
        call write_err_read(fnum)
      end if
      call MPI_FILE_READ_ALL(fnum, read_etime, 1, MPI_REAL4, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(fnum)
      end if
      fetime = conv_unit_sec(real(read_etime, kind=DP), fmulti)
      if (st_sim%res_type == 0 .or. st_sim%sim_type /= 1) then
        time_flag = 1
        call MPI_FILE_SET_VIEW(fnum, read_head, MPI_REAL4, fview, "native", MPI_INFO_NULL,ierr)
        if (ierr /= MPI_SUCCESS) then
          call write_err_stop("Set view "//err_mes//" in MPI program.")
        end if
      else if (fetime > st_init%rest_time .and. st_sim%res_type >= 1) then
        time_flag = 1 ; read_head = head_dis*read_count*I4
        call MPI_FILE_SET_VIEW(fnum, read_head, MPI_REAL4, fview, "native", MPI_INFO_NULL, ierr)
        if (ierr /= MPI_SUCCESS) then
          call write_err_stop("Set view "//err_mes//" in MPI program.")
        end if
      else
        call MPI_FILE_GET_POSITION(fnum, head_dis, ierr)
        ! -- Max value for MPI (val)
          call mpimax_val(ierr, "get position "//err_mes//" error", max_ierr)
        ierr = max_ierr
        if (ierr /= MPI_SUCCESS) then
          if (st_mpi%rank == 0) then
            call write_err_stop("Get position "//err_mes//" in MPI program.")
          end if
        end if
      end if
    end do

    deallocate(istat)

  end subroutine skip_mpi_file

  subroutine skip_mpi_file_int(bnum, fview, fmulti, fstep, finend, err_mes, fnum, fetime)
  !*********************************************************************************************
  ! skip_mpi_file_int -- Skip mpi time interval list file
  !*********************************************************************************************
    ! -- module
    use constval_module, only: CHALEN
    use mpi_utility, only: bcast_val
    ! -- inout
    integer(I4), intent(in) :: bnum, fview
    real(DP), intent(in) :: fmulti, fstep, finend
    character(*), intent(in) :: err_mes
    integer(I4), intent(inout) :: fnum
    real(DP), intent(inout) :: fetime
    ! -- local
    integer(I4) :: ierr, time_flag, count_num, file_len
    character(CHALEN) :: intpath
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; time_flag = 0 ; count_num = 0

    do while (time_flag == 0)
      fetime = conv_unit_sec(finend + fstep*count_num, fmulti)
      if (fetime <= st_init%rest_time .and. st_sim%res_type >= 1 .and.&
          st_sim%sim_type == 1) then
        if (st_mpi%rank == 0) then
          read(unit=bnum,fmt='(a)',iostat=ierr) intpath
          if (is_iostat_end(ierr)) then
            backspace(bnum)
          else if (ierr /= 0) then
            call write_err_read(bnum)
          end if
        end if
        ! -- Bcast scalar value (val)
          call bcast_val(ierr, err_mes//" error value")
        if (ierr /= 0) then
          exit
        end if
        call close_mpi_file(fnum)
        file_len = len(intpath)
        call MPI_BCAST(intpath, file_len, MPI_CHARACTER, 0, st_mpi%comm, ierr)
        if (ierr /= MPI_SUCCESS) then
          if (st_mpi%rank == 0) then
            call write_err_stop("Broadcast file path "//err_mes//" in MPI program.")
          end if
        end if
        ! -- Open time interval mpi file (int_mpi)
          call open_int_mpi(trim(adjustl(intpath)), err_mes, fnum)
        ! -- Set real4 file view (real4_fview)
          call set_real4_fview(fnum, fview, err_mes)
        count_num = count_num + 1
      else
        time_flag = 1
      end if
    end do

  end subroutine skip_mpi_file_int

  subroutine set_2dgrid_view(emess)
  !*********************************************************************************************
  ! set_2dgrid_view -- Set 2d grid file view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: emess
    ! -- local
    integer(I4) :: ierr, tmptype
    integer(I4), allocatable :: xyblock(:), xytype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xydis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(xyblock(1), xydis(1), xytype(1))
    xyblock(1) = 1 ; xydis(1) = 0_MPI_ADDRESS_KIND ; xytype(1) = MPI_REAL4

    call MPI_TYPE_CREATE_STRUCT(1, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype "//emess//" in MPI program.")
      end if
    end if

    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nx*st_grid%ny+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, gview2d, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype "//emess//" in MPI program.")
      end if
    end if

    call MPI_TYPE_COMMIT(gview2d, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype "//emess//" in MPI program.")
      end if
    end if

    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype "//emess//" in MPI program.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

  end subroutine set_2dgrid_view

  subroutine set_3dgrid_view(emess)
  !*********************************************************************************************
  ! set_3dgrid_view -- Set 3d grid file view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: emess
    ! -- local
    integer(I4) :: ierr, tmptype
    integer(I4), allocatable :: xyzblock(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(xyzblock(1), xyzdis(1), xyztype(1))
    xyzblock(1) = 1 ; xyzdis(1) = 0_MPI_ADDRESS_KIND ; xyztype(1) = MPI_REAL4

    call MPI_TYPE_CREATE_STRUCT(1, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype "//emess//" in MPI program.")
      end if
    end if

    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nxyz+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, gview3d, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype "//emess//" in MPI program.")
      end if
    end if

    call MPI_TYPE_COMMIT(gview3d, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype "//emess//" in MPI program.")
      end if
    end if

    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype "//emess//" in MPI program.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_3dgrid_view

  subroutine open_int_mpi(int_path, int_name, int_unit)
  !*********************************************************************************************
  ! open_int_mpi -- Open time interval mpi file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: int_path, int_name
    integer(I4), intent(out) :: int_unit
    ! -- local
    integer(I4) :: ierr, mpi_fh
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    call MPI_FILE_OPEN(st_mpi%comm, int_path, MPI_MODE_RDONLY, MPI_INFO_NULL, mpi_fh, ierr)
    if (ierr /= MPI_SUCCESS) then
      allocate(character(0) :: err_mes)
      err_mes = "Open input "//int_name//" time interval file."
      call write_err_stop(err_mes)
      deallocate(err_mes)
    end if

    int_unit = mpi_fh

  end subroutine open_int_mpi

  subroutine close_mpi_file(fileh)
  !*********************************************************************************************
  ! close_mpi_file -- Close mpi file
  !*********************************************************************************************
    ! -- module
    use utility_module, only: write_err_close
    ! -- inout
    integer(I4), intent(inout) :: fileh
    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    call MPI_FILE_CLOSE(fileh, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_close(fileh)
    end if

  end subroutine close_mpi_file

  subroutine read_dist_calcreg(reg_type, read_sta, read_num, read_reg, totreg_out)
  !*********************************************************************************************
  ! read_dist_calcreg -- Read this rank's read-range calculation regions
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: reg_type, read_sta, read_num
    integer(I4), intent(out) :: read_reg(:)
    integer(I4), intent(out) :: totreg_out
    ! -- local
    integer(I4) :: nxy, i, g, ij, ierr, mpi_fh, col_sta, tail_num, wrap_num, end_flag
    integer(I4) :: loc_max, all_max
    integer(I4), allocatable :: tail_val(:), wrap_val(:)
    integer(KIND=MPI_OFFSET_KIND) :: off
    integer(I4) :: istat(MPI_STATUS_SIZE)
    !-------------------------------------------------------------------------------------------
    nxy = st_grid%nx*st_grid%ny
    ierr = 0
    call open_mpi_read_file(1, 0, trim(st_sim%reg_name), "calculation region", mpi_fh)

    if (reg_type == in_type(6)) then
      ! -- 3d: value(g) at byte (g-1)*4, so the read range is a contiguous slab
      off = int(read_sta-1, MPI_OFFSET_KIND) * 4_MPI_OFFSET_KIND
      if (read_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(read_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, read_reg, read_num, MPI_INTEGER, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
    else
      ! -- 2d: read only the columns of the read range (col_sta to nxy, then from 1)
      col_sta = 1
      if (read_num > 0) then
        col_sta = mod(read_sta-1, nxy) + 1
      end if
      tail_num = min(read_num, nxy-col_sta+1) ; wrap_num = min(read_num, nxy) - tail_num
      allocate(tail_val(max(tail_num,1)), wrap_val(max(wrap_num,1)))
      off = int(col_sta-1, MPI_OFFSET_KIND) * 4_MPI_OFFSET_KIND
      if (tail_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(tail_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, tail_val, tail_num, MPI_INTEGER, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
      off = 0_MPI_OFFSET_KIND
      if (wrap_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(wrap_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, wrap_val, wrap_num, MPI_INTEGER, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
      do i = 1, read_num
        g = read_sta + i - 1
        ij = mod(g-1, nxy) + 1
        if (ij >= col_sta) then
          read_reg(i) = tail_val(ij-col_sta+1)
        else
          read_reg(i) = wrap_val(ij)
        end if
      end do
      deallocate(tail_val, wrap_val)
    end if

    call close_mpi_file(mpi_fh)

    loc_max = 0
    do i = 1, read_num
      if (read_reg(i) > loc_max) then
        loc_max = read_reg(i)
      end if
    end do

    call MPI_ALLREDUCE(loc_max, all_max, 1, MPI_INTEGER, MPI_MAX, st_mpi%comm, ierr)
    totreg_out = all_max

  end subroutine read_dist_calcreg


  subroutine read_dist_seaval(seal_ftype, head_num, read_sta, read_num, seal_path, read_seaval)
  !*********************************************************************************************
  ! read_dist_seaval -- Read this rank's read-range sea levels
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: seal_ftype
    integer(I4), intent(in) :: head_num, read_sta, read_num
    character(*), intent(in) :: seal_path
    real(SP), intent(out) :: read_seaval(:)
    ! -- local
    integer(I4) :: nxy, i, g, ij, ierr, mpi_fh, col_sta, tail_num, wrap_num, end_flag
    integer(KIND=MPI_OFFSET_KIND) :: off
    integer(I4) :: istat(MPI_STATUS_SIZE)
    real(SP), allocatable :: tail_val(:), wrap_val(:)
    !-------------------------------------------------------------------------------------------
    nxy = st_grid%nx*st_grid%ny
    ierr = 0
    call open_mpi_read_file(1, 0, trim(seal_path), "sea level distributed", mpi_fh)

    if (seal_ftype == in_type(6)) then
      ! -- 3d: value(g) at byte (g-1)*4, so the read range is a contiguous slab
      off = int(read_sta-1+head_num, MPI_OFFSET_KIND) * 4_MPI_OFFSET_KIND
      if (read_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(read_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, read_seaval, read_num, MPI_REAL4, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
    else
      ! -- 2d: read only the columns of the read range (col_sta to nxy, then from 1)
      col_sta = 1
      if (read_num > 0) then
        col_sta = mod(read_sta-1, nxy) + 1
      end if
      tail_num = min(read_num, nxy-col_sta+1) ; wrap_num = min(read_num, nxy) - tail_num
      allocate(tail_val(max(tail_num,1)), wrap_val(max(wrap_num,1)))
      off = int(col_sta-1+head_num, MPI_OFFSET_KIND) * 4_MPI_OFFSET_KIND
      if (tail_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(tail_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, tail_val, tail_num, MPI_REAL4, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
      off = int(head_num, MPI_OFFSET_KIND) * 4_MPI_OFFSET_KIND
      if (wrap_num > 0) then
        ! -- Get end flag (end_flag)
          call get_end_flag(mpi_fh, off+int(wrap_num-1, MPI_OFFSET_KIND)*4_MPI_OFFSET_KIND,&
                            4, end_flag)
        if (end_flag == 1) then
          call write_err_read(mpi_fh)
        end if
      end if
      call MPI_FILE_READ_AT_ALL(mpi_fh, off, wrap_val, wrap_num, MPI_REAL4, istat, ierr)
      if (ierr /= MPI_SUCCESS) then
        call write_err_read(mpi_fh)
      end if
      do i = 1, read_num
        g = read_sta + i - 1
        ij = mod(g-1, nxy) + 1
        if (ij >= col_sta) then
          read_seaval(i) = tail_val(ij-col_sta+1)
        else
          read_seaval(i) = wrap_val(ij)
        end if
      end do
      deallocate(tail_val, wrap_val)
    end if

    call close_mpi_file(mpi_fh)

  end subroutine read_dist_seaval

  subroutine get_end_flag(read_fh, last_pos, elem_byte, flag_out)
  !*********************************************************************************************
  ! get_end_flag -- Get flag of read position after end of file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: read_fh
    integer(KIND=MPI_OFFSET_KIND), intent(in) :: last_pos
    integer(I4), intent(in) :: elem_byte
    integer(I4), intent(out) :: flag_out
    ! -- local
    integer(I4) :: ierr
    integer(KIND=MPI_OFFSET_KIND) :: byte_pos, file_size
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; flag_out = 0
    call MPI_FILE_GET_BYTE_OFFSET(read_fh, last_pos, byte_pos, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(read_fh)
    end if
    call MPI_FILE_GET_SIZE(read_fh, file_size, ierr)
    if (ierr /= MPI_SUCCESS) then
      call write_err_read(read_fh)
    end if
    if (byte_pos + elem_byte > file_size) then
      flag_out = 1
    end if

  end subroutine get_end_flag

end module mpi_read

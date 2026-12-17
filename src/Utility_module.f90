module utility_module
  ! -- modules
  use, intrinsic :: iso_fortran_env, only: error_unit
  use kind_module, only: I4, DP
  use types_module, only: mpi_set, gmap_set

  implicit none
  private
  integer(I4), public :: log_fnum = error_unit
  real(DP), allocatable, public :: sum_block(:,:)
  logical, public :: gpu_now = .false., gpu_run = .false.
  type(mpi_set), public :: st_mpi
  public :: get_file_stat, get_days
  public :: open_new_rtxt, open_new_rbin, open_new_wtxt, open_new_wbin
  public :: close_file
  public :: write_logf, write_success
  public :: write_err_read, write_err_write, write_err_close, write_err_stop
  public :: conv_unit, get_ilen, conv_i2s, conv_lower
  public :: iheap_sort, iheap_sort2
  public :: gmap_init, gmap_put, gmap_get, gmap_free, get_hash_start
  public :: add_sum_block

  ! -- local
  integer(I4), allocatable :: wtxt_fnum(:)

  contains

  subroutine get_file_stat(file_name, file_num, is_file_opened)
  !*********************************************************************************************
  ! get_file_stat -- Get file state
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: file_name
    integer(I4), intent(out) :: file_num
    logical, intent(out)  :: is_file_opened
    ! -- local

    !-------------------------------------------------------------------------------------------
    inquire(file=file_name, opened=is_file_opened, number=file_num)

  end subroutine get_file_stat

  subroutine open_new_rtxt(stop_flag, write_flag, file_name, err_mes, file_num, file_ierr,&
                           reuse_flag)
  !*********************************************************************************************
  ! open_new_rtxt -- Open new read text file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: stop_flag, write_flag
    character(*), intent(in) :: file_name, err_mes
    integer(I4), intent(out) :: file_num
    integer(I4), intent(out), optional :: file_ierr
    integer(I4), intent(in), optional :: reuse_flag
    ! -- local
    integer(I4) :: ierr
    logical :: is_opened
    !-------------------------------------------------------------------------------------------
    ! -- Get file state (file_stat)
      call get_file_stat(file_name, file_num, is_opened)

    if (present(reuse_flag)) then
      if (reuse_flag == 1 .and. is_opened) then
        if (write_flag == 1) call write_success("Open "//err_mes//" file", file_num)
        if (present(file_ierr)) file_ierr = 0
        return
      end if
    end if

    ierr = 0
    open(newunit=file_num, file=file_name, form='formatted',&
         access='sequential', status='old', action='read', iostat=ierr)

    if (ierr == 0 .and. write_flag == 1) then
      call write_success("Open "//err_mes//" file", file_num)
    else if (ierr /= 0 .and. stop_flag == 1) then
      call write_err_stop("Open "//err_mes//" file.")
    end if

    if (present(file_ierr)) then
      file_ierr = ierr
    end if

  end subroutine open_new_rtxt

  subroutine open_new_rbin(stop_flag, write_flag, file_name, err_mes, file_num, file_ierr,&
                           reuse_flag)
  !*********************************************************************************************
  ! open_new_rbin -- Open new read binary file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: stop_flag, write_flag
    character(*), intent(in) :: file_name, err_mes
    integer(I4), intent(out) :: file_num
    integer(I4), intent(out), optional :: file_ierr
    integer(I4), intent(in), optional :: reuse_flag
    ! -- local
    integer(I4) :: ierr
    logical :: is_opened
    !-------------------------------------------------------------------------------------------
    ! -- Get file state (file_stat)
      call get_file_stat(file_name, file_num, is_opened)

    if (present(reuse_flag)) then
      if (reuse_flag == 1 .and. is_opened) then
        if (write_flag == 1) call write_success("Open "//err_mes//" file", file_num)
        if (present(file_ierr)) file_ierr = 0
        return
      end if
    end if

    ierr = 0
    open(newunit=file_num, file=file_name, form='unformatted',&
         access='stream', status='old', action='read', iostat=ierr)

    if (ierr == 0 .and. write_flag == 1) then
      call write_success("Open "//err_mes//" file", file_num)
    else if (ierr /= 0 .and. stop_flag == 1) then
      call write_err_stop("Open "//err_mes//" file.")
    end if

    if (present(file_ierr)) then
      file_ierr = ierr
    end if

  end subroutine open_new_rbin

  subroutine open_new_wtxt(file_name, err_mes, file_num)
  !*********************************************************************************************
  ! open_new_wtxt -- Open new write text file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: file_name, err_mes
    integer(I4), intent(out) :: file_num
    ! -- local
    integer(I4) :: ierr
    logical :: is_opened
    !-------------------------------------------------------------------------------------------
    ! -- Get file state (file_stat)
      call get_file_stat(file_name, file_num, is_opened)

    ierr = 0
    if (.not. is_opened) then
      open(newunit=file_num, file=file_name, form='formatted',&
           access='sequential', status='replace', action='write', iostat=ierr)
      if (ierr == 0) then
        if (.not. allocated(wtxt_fnum)) then
          allocate(wtxt_fnum(0))
        end if
        wtxt_fnum = [wtxt_fnum, file_num]
      end if
    end if

    if (ierr == 0) then
      call write_success("Open "//err_mes//" file", file_num)
    else
      call write_err_stop("Open "//err_mes//" file.")
    end if

  end subroutine open_new_wtxt

  subroutine open_new_wbin(file_name, err_mes, file_num)
  !*********************************************************************************************
  ! open_new_wbin -- Open new write binary file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: file_name, err_mes
    integer(I4), intent(out) :: file_num
    ! -- local
    integer(I4) :: ierr
    logical :: is_opened
    !-------------------------------------------------------------------------------------------
    ! -- Get file state (file_stat)
      call get_file_stat(file_name, file_num, is_opened)

    ierr = 0
    if (.not. is_opened) then
      open(newunit=file_num, file=file_name, form='unformatted',&
           access='stream', status='replace', action='write', iostat=ierr)
    end if

    if (ierr == 0) then
      call write_success("Open "//err_mes//" file", file_num)
    else
      call write_err_stop("Open "//err_mes//" file.")
    end if

  end subroutine open_new_wbin

  subroutine close_file(file_num)
  !*********************************************************************************************
  ! close_file -- Close file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: file_num
    ! -- local
    integer(I4) :: ierr
    logical :: open_check
    !-------------------------------------------------------------------------------------------
    inquire(unit=file_num, opened=open_check)

    ierr = 0
    if (open_check) then
      close(unit=file_num, iostat=ierr)
    end if

    if (ierr /= 0) then
      call write_err_close(file_num)
    end if

  end subroutine close_file

  subroutine write_logf(err_mes)
  !*********************************************************************************************
  ! write_logf -- Write log file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: err_mes
    ! -- local

    !-------------------------------------------------------------------------------------------
    write(log_fnum,'(a)') err_mes
    flush(log_fnum)

  end subroutine write_logf

  subroutine write_success(suc_mes, file_num)
  !*********************************************************************************************
  ! write_success -- Write success in log file
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(in) :: suc_mes
    integer(I4), intent(in) :: file_num
    ! -- local
    character(:), allocatable :: file_str
    !-------------------------------------------------------------------------------------------
    allocate(character(get_ilen(file_num)) :: file_str)
    call conv_i2s(file_num, file_str)
    write(log_fnum,'(a)') "Succeed!! "//suc_mes//" as file number "//file_str//"."
    flush(log_fnum)

    deallocate(file_str)

  end subroutine write_success

  subroutine write_err_read(file_num)
  !*********************************************************************************************
  ! write_err_read -- Write error for read
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: file_num
    ! -- local
    character(:), allocatable :: file_str
    !-------------------------------------------------------------------------------------------
    allocate(character(get_ilen(file_num)) :: file_str)
    call conv_i2s(file_num, file_str)
    call write_err_stop("Read file number "//file_str)

    deallocate(file_str)

  end subroutine write_err_read

  subroutine write_err_write(file_num)
  !*********************************************************************************************
  ! write_err_write -- Write error for write
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: file_num
    ! -- local
    character(:), allocatable :: file_str
    !-------------------------------------------------------------------------------------------
    allocate(character(get_ilen(file_num)) :: file_str)
    call conv_i2s(file_num, file_str)
    call write_err_stop("Write file number "//file_str)

    deallocate(file_str)

  end subroutine write_err_write

  subroutine write_err_close(file_num)
  !*********************************************************************************************
  ! write_err_close -- Write error for close
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: file_num
    ! -- local
    character(:), allocatable :: file_str
    !-------------------------------------------------------------------------------------------
    allocate(character(get_ilen(file_num)) :: file_str)
    call conv_i2s(file_num, file_str)
    call write_err_stop("Close file number "//file_str)

    deallocate(file_str)

  end subroutine write_err_close

  subroutine write_err_stop(err_mes)
  !*********************************************************************************************
  ! write_err_stop -- Write error log file and stop
  !*********************************************************************************************
    ! -- module
#ifdef MPI_MSG
    use mpi_initfin, only: abort_proc
#endif
    ! -- inout
    character(*), intent(in) :: err_mes
    ! -- local
#ifdef MPI_MSG
    integer(I4) :: i, ierr
#endif
    !-------------------------------------------------------------------------------------------
#ifdef MPI_MSG
    if (st_mpi%rank /= 0) then
      write(log_fnum,'(a,i0,a)') "Error!! Rank ", st_mpi%rank, ": "//err_mes
    else
      write(log_fnum,'(a)') "Error!! "//err_mes
    end if
#else
    write(log_fnum,'(a)') "Error!! "//err_mes
#endif
    flush(log_fnum)

#ifdef MPI_MSG
    if (allocated(wtxt_fnum)) then
      do i = 1, size(wtxt_fnum)
        flush(wtxt_fnum(i), iostat=ierr)
      end do
    end if
    ! -- Abort process (proc)
      call abort_proc(st_mpi%rank, log_fnum)
#endif
    error stop 1

  end subroutine write_err_stop

  subroutine conv_unit(rank, time_char, mess_char, time_conv)
  !*********************************************************************************************
  ! conv_unit -- Convert unit
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: MINSEC, HOURSEC, DAYSEC, MONSEC, YEARSEC, SONE, DZERO
    ! -- inout
    integer(I4), intent(in) :: rank
    character(*), intent(in) :: time_char, mess_char
    real(DP), intent(out) :: time_conv
    ! -- local

    !-------------------------------------------------------------------------------------------
    time_conv = DZERO
    if (time_char == "SEC") then
      time_conv = SONE
    else if (time_char == "MIN") then
      time_conv = MINSEC
    else if (time_char == "HOU") then
      time_conv = HOURSEC
    else if (time_char == "DAY") then
      time_conv = DAYSEC
    else if (time_char == "MON") then
      time_conv = MONSEC
    else if (time_char == "YEA") then
      time_conv = YEARSEC
    else if (rank == 0) then
      call write_err_stop("Specified wrong time unit in "//mess_char//".")
    end if

  end subroutine conv_unit

  subroutine conv_i2s(num, str)
  !*********************************************************************************************
  ! conv_i2s -- Convert integer to string
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: num
    character(*), intent(out) :: str
    ! -- local
    !-------------------------------------------------------------------------------------------
    write(str,'(I0)') num

  end subroutine conv_i2s

  subroutine iheap_sort(in_x, first, last)
  !*********************************************************************************************
  ! iheap_sort -- integer heap sort
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(inout) :: in_x(:)
    integer(I4), intent(in) :: first, last
    ! -- local
    integer(I4) :: heap_end, sift_root, parent, child, sift_key
    !-------------------------------------------------------------------------------------------
    if (last <= first) then
      return
    end if

    sift_root = (last-first+1)/2 + 1 ; heap_end = last - first + 1
    do
      if (sift_root > 1) then
        sift_root = sift_root - 1 ; sift_key = in_x(first+sift_root-1)
      else
        sift_key = in_x(first+heap_end-1) ; in_x(first+heap_end-1) = in_x(first)
        heap_end = heap_end - 1
        if (heap_end == 1) then
          in_x(first) = sift_key
          exit
        end if
      end if
      parent = sift_root ; child = 2*sift_root
      do while (child <= heap_end)
        if (child < heap_end) then
          if (in_x(first+child-1) < in_x(first+child)) then
            child = child + 1
          end if
        end if
        if (sift_key < in_x(first+child-1)) then
          in_x(first+parent-1) = in_x(first+child-1)
          parent = child ; child = 2*child
        else
          exit
        end if
      end do
      in_x(first+parent-1) = sift_key
    end do

  end subroutine iheap_sort

  subroutine iheap_sort2(key_x, val_x, first, last)
  !*********************************************************************************************
  ! iheap_sort2 -- integer heap sort of key_x, carrying val_x along with the same moves
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(inout) :: key_x(:), val_x(:)
    integer(I4), intent(in) :: first, last
    ! -- local
    integer(I4) :: heap_end, sift_root, parent, child, sift_key, sift_val
    !-------------------------------------------------------------------------------------------
    if (last <= first) then
      return
    end if

    sift_root = (last-first+1)/2 + 1 ; heap_end = last - first + 1
    do
      if (sift_root > 1) then
        sift_root = sift_root - 1
        sift_key = key_x(first+sift_root-1) ; sift_val = val_x(first+sift_root-1)
      else
        sift_key = key_x(first+heap_end-1) ; sift_val = val_x(first+heap_end-1)
        key_x(first+heap_end-1) = key_x(first) ; val_x(first+heap_end-1) = val_x(first)
        heap_end = heap_end - 1
        if (heap_end == 1) then
          key_x(first) = sift_key ; val_x(first) = sift_val
          exit
        end if
      end if
      parent = sift_root ; child = 2*sift_root
      do while (child <= heap_end)
        if (child < heap_end) then
          if (key_x(first+child-1) < key_x(first+child)) then
            child = child + 1
          end if
        end if
        if (sift_key < key_x(first+child-1)) then
          key_x(first+parent-1) = key_x(first+child-1)
          val_x(first+parent-1) = val_x(first+child-1)
          parent = child ; child = 2*child
        else
          exit
        end if
      end do
      key_x(first+parent-1) = sift_key ; val_x(first+parent-1) = sift_val
    end do

  end subroutine iheap_sort2

  subroutine gmap_init(g_map, entry_num)
  !*********************************************************************************************
  ! gmap_init -- global to local map initialize
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    type(gmap_set), intent(inout) :: g_map
    integer(I4), intent(in) :: entry_num
    ! -- local
    integer(I4) :: slot
    !-------------------------------------------------------------------------------------------
    g_map%table_num = entry_num*2 + (entry_num/2) + 3

    if (mod(entry_num, 2) == 0) then
      g_map%table_num = g_map%table_num + 1
    end if

    if (allocated(g_map%table_key)) then
      deallocate(g_map%table_key, g_map%table_val)
    end if
    allocate(g_map%table_key(g_map%table_num), g_map%table_val(g_map%table_num))

    !$omp parallel do private(slot)
    do slot = 1, g_map%table_num
      g_map%table_key(slot) = 0 ; g_map%table_val(slot) = 0
    end do
    !$omp end parallel do

  end subroutine gmap_init

  subroutine gmap_put(g_map, map_key, map_val)
  !*********************************************************************************************
  ! gmap_put -- global to local map put
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    type(gmap_set), intent(inout) :: g_map
    integer(I4), intent(in) :: map_key, map_val
    ! -- local
    integer(I4) :: slot
    !-------------------------------------------------------------------------------------------
    slot = get_hash_start(map_key, g_map%table_num)

    do while (g_map%table_key(slot) /= 0 .and. g_map%table_key(slot) /= map_key)
      slot = mod(slot, g_map%table_num) + 1
    end do

    g_map%table_key(slot) = map_key ; g_map%table_val(slot) = map_val

  end subroutine gmap_put

  subroutine gmap_free(g_map)
  !*********************************************************************************************
  ! gmap_free -- global to local map free
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    type(gmap_set), intent(inout) :: g_map
    ! -- local

    !-------------------------------------------------------------------------------------------
    if (allocated(g_map%table_key)) then
      deallocate(g_map%table_key, g_map%table_val)
    end if
    g_map%table_num = 0

  end subroutine gmap_free

  function get_days(nyear, nmonth, calen_type) result(days)
  !*********************************************************************************************
  ! get_days -- Get the number of days
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: nyear, nmonth, calen_type
    ! -- local
    integer(I4) :: days
    integer(I4) :: mon(12) = [31,28,31,30,31,30,31,31,30,31,30,31]
    !-------------------------------------------------------------------------------------------
    days = mon(nmonth)
    if (nmonth == 2 .and. calen_type == 0) then
      if (mod(nyear,400) == 0 .or. (mod(nyear,100) /= 0 .and. mod(nyear,4) == 0)) then
        days = 29
      end if
    end if

  end function get_days

  function get_ilen(num) result(num_digit)
  !*********************************************************************************************
  ! get_ilen -- Get the length of an integer
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: num
    ! -- local
    integer(I4) :: num_digit, num_rest
    !-------------------------------------------------------------------------------------------
    num_digit = 1 ; num_rest = num/10
    do while (num_rest /= 0)
      num_digit = num_digit + 1 ; num_rest = num_rest/10
    end do
    if (num < 0) then
      num_digit = num_digit + 1
    end if

  end function get_ilen

  function conv_lower(in_char) result(low_char)
  !*********************************************************************************************
  ! conv_lower -- Convert a character string to lower case
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    character(*), intent(in) :: in_char
    ! -- local
    integer(I4) :: i, char_num
    character(len(in_char)) :: low_char
    !-------------------------------------------------------------------------------------------
    low_char(:) = in_char(:)
    do i = 1, len(in_char)
      char_num = iachar(low_char(i:i))
      if (char_num >= iachar("A") .and. char_num <= iachar("Z")) then
        low_char(i:i) = achar(char_num + 32)
      end if
    end do

  end function conv_lower

  function gmap_get(g_map, map_key) result(map_val)
  !*********************************************************************************************
  ! gmap_get -- global to local map get
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    type(gmap_set), intent(in) :: g_map
    integer(I4), intent(in) :: map_key
    ! -- local
    integer(I4) :: map_val, slot
    !-------------------------------------------------------------------------------------------
    slot = get_hash_start(map_key, g_map%table_num)

    do while (g_map%table_key(slot) /= 0 .and. g_map%table_key(slot) /= map_key)
      slot = mod(slot, g_map%table_num) + 1
    end do

    if (g_map%table_key(slot) == map_key) then
      map_val = g_map%table_val(slot)
    else
      map_val = 0
    end if

  end function gmap_get

  function get_hash_start(hash_key, table_num) result(slot)
  !*********************************************************************************************
  ! get_hash_start -- Get the slot where a hash key search starts
  !*********************************************************************************************
    ! -- modules
    use kind_module, only: I8
    ! -- inout
    integer(I4), intent(in) :: hash_key, table_num
    ! -- local
    integer(I8), parameter :: HASH_MULT = 2654435761_I8
    integer(I4) :: slot
    !-------------------------------------------------------------------------------------------
    slot = int(mod(int(hash_key, I8)*HASH_MULT, int(table_num, I8)), I4) + 1

  end function get_hash_start

  function add_sum_block(block_num, sum_col) result(sum_val)
  !*********************************************************************************************
  ! add_sum_block -- Add the block sums in the order of the blocks
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: block_num, sum_col
    ! -- local
    integer(I4) :: b
    real(DP) :: sum_val
    !-------------------------------------------------------------------------------------------
    sum_val = sum_block(1,sum_col)
    do b = 2, block_num
      sum_val = sum_val + sum_block(b,sum_col)
    end do

  end function add_sum_block

end module utility_module

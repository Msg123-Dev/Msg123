module read_module
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: CHALEN, DINFI
  use utility_module, only: st_mpi, open_new_rtxt, open_new_rbin, write_logf, write_err_read
  use utility_module, only: write_err_stop
  use initial_module, only: in_type, st_sim, st_grid, st_init, conv_unit_sec
#ifdef MPI_MSG
  use mpi_utility, only: bcast_val
#endif

  implicit none
  private
  public :: read_clasf, read_2dpointf, read_3dpointf, read_wpointf
  public :: read_2dtxt, read_2dbin, read_3dtxt, read_3dbin
  public :: skip_file, skip_file_int, flat_2dto2d, flat_2dto3d, flat_3dto3d
  public :: read_next, read_intn, read_2d_calcreg, read_3d_calcreg, read_totn_line

  interface read_clasf
    module procedure read_clasf_r4
    module procedure read_clasf_r8
  end interface

  interface read_3dpointf
    module procedure read_3dpointf_r4
    module procedure read_3dpointf_r8
  end interface

  interface read_2dtxt
    module procedure read_2d_i4txt
    module procedure read_2d_r4txt
    module procedure read_2d_r8txt
  end interface

  interface read_2dbin
    module procedure read_2d_i4bin
    module procedure read_2d_r4bin
    module procedure read_2d_r8bin
  end interface

  interface read_3dtxt
    module procedure read_3d_i4txt
    module procedure read_3d_r4txt
    module procedure read_3d_r8txt
  end interface

  interface read_3dbin
    module procedure read_3d_i4bin
    module procedure read_3d_r4bin
    module procedure read_3d_r8bin
  end interface

  interface flat_2dto2d
    module procedure flat_2d_2di4
    module procedure flat_2d_2dr4
    module procedure flat_2d_2dr8
  end interface

  interface flat_2dto3d
    module procedure flat_2d_3di4
    module procedure flat_2d_3dr4
    module procedure flat_2d_3dr8
  end interface

  interface flat_3dto3d
    module procedure flat_3d_3di4
    module procedure flat_3d_3dr4
    module procedure flat_3d_3dr8
  end interface

  ! -- local

  contains

  subroutine read_clasf_r4(fnum, targn, targ_val, targ_name)
  !*********************************************************************************************
  ! read_clasf_r4 -- Read real4 classification input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    real(SP), intent(out) :: targ_val(:)
    character(*), intent(out) :: targ_name(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr) targ_name(i), targ_val(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine read_clasf_r4

  subroutine read_clasf_r8(fnum, targn, targ_val, targ_name)
  !*********************************************************************************************
  ! read_clasf_r8 -- Read real8 classification input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    real(DP), intent(out) :: targ_val(:)
    character(*), intent(out) :: targ_name(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr) targ_name(i), targ_val(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine read_clasf_r8

  subroutine read_2dpointf(fnum, targn, p_i, p_j, targ_val)
  !*********************************************************************************************
  ! read_2dpointf -- Read 2d point input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    integer(I4), intent(out) :: p_i(:), p_j(:)
    real(DP), intent(out) :: targ_val(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr) p_i(i), p_j(i), targ_val(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      else if (is_out_grid(p_i(i), p_j(i), 1, .true.)) then
        call write_err_point(fnum, i, [p_i(i), p_j(i)])
      end if
    end do

  end subroutine read_2dpointf

  subroutine read_3dpointf_r4(fnum, targn, p_i, p_j, p_k, targ_val)
  !*********************************************************************************************
  ! read_3dpointf_r4 -- Read real4 3d point input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    integer(I4), intent(out) :: p_i(:), p_j(:), p_k(:)
    real(SP), intent(out) :: targ_val(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr) p_i(i), p_j(i), p_k(i), targ_val(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      else if (is_out_grid(p_i(i), p_j(i), p_k(i), .true.)) then
        call write_err_point(fnum, i, [p_i(i), p_j(i), p_k(i)])
      end if
    end do

  end subroutine read_3dpointf_r4

  subroutine read_3dpointf_r8(fnum, targn, p_i, p_j, p_k, targ_val)
  !*********************************************************************************************
  ! read_3dpointf_r8 -- Read real8 3d point input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    integer(I4), intent(out) :: p_i(:), p_j(:), p_k(:)
    real(DP), intent(out) :: targ_val(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr) p_i(i), p_j(i), p_k(i), targ_val(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      else if (is_out_grid(p_i(i), p_j(i), p_k(i), .true.)) then
        call write_err_point(fnum, i, [p_i(i), p_j(i), p_k(i)])
      end if
    end do

  end subroutine read_3dpointf_r8

  subroutine read_wpointf(fnum, wnum, pid, pi, pj, pks, pke, pval)
  !*********************************************************************************************
  ! read_wpointf -- Read 3d well point input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, wnum
    integer(I4), intent(out) :: pid(:), pi(:), pj(:), pks(:), pke(:)
    real(SP), intent(out) :: pval(:)
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, wnum
      read(unit=fnum,fmt=*,iostat=ierr) pid(i), pi(i), pj(i), pks(i), pke(i), pval(i)
      if (ierr /= 0) then
        call write_err_read(fnum)
      else if (is_out_grid(pi(i), pj(i), pks(i), .false.) .or. pks(i) > pke(i) .or.&
               is_out_grid(pi(i), pj(i), pke(i), .false.)) then
        call write_err_point(fnum, i, [pi(i), pj(i), pks(i), pke(i)])
      end if
    end do

  end subroutine read_wpointf

  subroutine write_err_point(fnum, point_num, pos_val)
  !*********************************************************************************************
  ! write_err_point -- Write error for the position of a point
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, point_num
    integer(I4), intent(in) :: pos_val(:)
    ! -- local
    character(CHALEN) :: file_name, str_pos
    !-------------------------------------------------------------------------------------------
    file_name = "" ; inquire(unit=fnum,name=file_name)
    write(str_pos,'(i0,a,*(i0,:,", "))') point_num, " has a wrong position: ", pos_val(:)
    call write_err_stop("Point "//trim(str_pos)//". Check "//trim(file_name)//".")

  end subroutine write_err_point

  subroutine read_2d_i4txt(fnum, inx, iny, array_val)
  !*********************************************************************************************
  ! read_2d_i4txt -- Read 2D integer text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    integer(I4), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do j = 1, iny
      read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j), i = 1, inx)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine read_2d_i4txt

  subroutine read_2d_r4txt(fnum, inx, iny, array_val)
  !*********************************************************************************************
  ! read_2d_r4txt -- Read 2D real4 text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    real(SP), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do j = 1, iny
      read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j), i = 1, inx)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine read_2d_r4txt

  subroutine read_2d_r8txt(fnum, inx, iny, array_val)
  !*********************************************************************************************
  ! read_2d_r8txt -- Read 2D real8 text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    real(DP), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do j = 1, iny
      read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j), i = 1, inx)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine read_2d_r8txt

  subroutine read_2d_i4bin(fnum, inx, iny, no_val, array_val)
  !*********************************************************************************************
  ! read_2d_i4bin -- Read 2D integer binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    integer(I4), intent(in) :: no_val
    integer(I4), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    integer(I4), allocatable :: array_in(:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny))
    !$omp parallel do private(j)
    do j = 1, iny
      array_in(:,j) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) ((array_in(i,j), i = 1, inx), j = 1, iny)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(j)
    do j = 1, iny
      array_val(:,j) = array_in(:,j)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_2d_i4bin

  subroutine read_2d_r4bin(fnum, inx, iny, no_val, array_val)
  !*********************************************************************************************
  ! read_2d_r4bin -- Read 2D real4 binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    real(SP), intent(in) :: no_val
    real(SP), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    real(SP), allocatable :: array_in(:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny))
    !$omp parallel do private(j)
    do j = 1, iny
      array_in(:,j) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) ((array_in(i,j), i = 1, inx), j = 1, iny)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(j)
    do j = 1, iny
      array_val(:,j) = array_in(:,j)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_2d_r4bin

  subroutine read_2d_r8bin(fnum, inx, iny, no_val, array_val)
  !*********************************************************************************************
  ! read_2d_r8bin -- Read 2D real8 binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    real(DP), intent(in) :: no_val
    real(DP), intent(out) :: array_val(:,:)
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    real(DP), allocatable :: array_in(:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny))
    !$omp parallel do private(j)
    do j = 1, iny
      array_in(:,j) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) ((array_in(i,j), i = 1, inx), j = 1, iny)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(j)
    do j = 1, iny
      array_val(:,j) = array_in(:,j)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_2d_r8bin

  subroutine read_3d_i4txt(fnum, inx, iny, inz, array_val)
  !*********************************************************************************************
  ! read_3d_i4txt -- Read 3D integer text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    integer(I4), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do k = 1, inz
      do j = 1, iny
        read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j,k), i = 1, inx)
        if (ierr /= 0) then
          call write_err_read(fnum)
        end if
      end do
    end do

  end subroutine read_3d_i4txt

  subroutine read_3d_r4txt(fnum, inx, iny, inz, array_val)
  !*********************************************************************************************
  ! read_3d_r4txt -- Read 3D real4 text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    real(SP), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do k = 1, inz
      do j = 1, iny
        read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j,k), i = 1, inx)
        if (ierr /= 0) then
          call write_err_read(fnum)
        end if
      end do
    end do

  end subroutine read_3d_r4txt

  subroutine read_3d_r8txt(fnum, inx, iny, inz, array_val)
  !*********************************************************************************************
  ! read_3d_r8txt -- Read 3D real8 text file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    real(DP), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do k = 1, inz
      do j = 1, iny
        read(unit=fnum,fmt=*,iostat=ierr) (array_val(i,j,k), i = 1, inx)
        if (ierr /= 0) then
          call write_err_read(fnum)
        end if
      end do
    end do

  end subroutine read_3d_r8txt

  subroutine read_3d_i4bin(fnum, inx, iny, inz, no_val, array_val)
  !*********************************************************************************************
  ! read_3d_i4bin -- Read 3D integer binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    integer(I4), intent(in) :: no_val
    integer(I4), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    integer(I4), allocatable :: array_in(:,:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny,inz))
    !$omp parallel do private(k)
    do k = 1, inz
      array_in(:,:,k) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) (((array_in(i,j,k), i = 1, inx), j = 1, iny), k = 1, inz)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(k)
    do k = 1, inz
      array_val(:,:,k) = array_in(:,:,k)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_3d_i4bin

  subroutine read_3d_r4bin(fnum, inx, iny, inz, no_val, array_val)
  !*********************************************************************************************
  ! read_3d_r4bin -- Read 3D real4 binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    real(SP), intent(in) :: no_val
    real(SP), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    real(SP), allocatable :: array_in(:,:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny,inz))
    !$omp parallel do private(k)
    do k = 1, inz
      array_in(:,:,k) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) (((array_in(i,j,k), i = 1, inx), j = 1, iny), k = 1, inz)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(k)
    do k = 1, inz
      array_val(:,:,k) = array_in(:,:,k)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_3d_r4bin

  subroutine read_3d_r8bin(fnum, inx, iny, inz, no_val, array_val)
  !*********************************************************************************************
  ! read_3d_r8bin -- Read 3D real8 binary file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    real(DP), intent(in) :: no_val
    real(DP), intent(out) :: array_val(:,:,:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    real(DP), allocatable :: array_in(:,:,:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(array_in(inx,iny,inz))
    !$omp parallel do private(k)
    do k = 1, inz
      array_in(:,:,k) = no_val
    end do
    !$omp end parallel do

    read(unit=fnum,iostat=ierr) (((array_in(i,j,k), i = 1, inx), j = 1, iny), k = 1, inz)

    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

    !$omp parallel do private(k)
    do k = 1, inz
      array_val(:,:,k) = array_in(:,:,k)
    end do
    !$omp end parallel do

    deallocate(array_in)

  end subroutine read_3d_r8bin

  subroutine skip_file(ftype, fnum, fmulti, fname, fetime, file_totn)
  !*********************************************************************************************
  ! skip_file -- Skip input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: ftype, fnum
    real(DP), intent(in) :: fmulti
    character(*), intent(in) :: fname
    real(DP), intent(inout) :: fetime
    integer(I4), intent(out) :: file_totn
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: time_flag, step_num, last_step
    integer(I4), allocatable :: type_txt(:), type_bin(:)
    real(SP) :: temp_etime
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(type_txt(2), type_bin(2))
    type_txt(:) = [in_type(3), in_type(5)] ; type_bin(:) = [in_type(4), in_type(6)]

    time_flag = 0 ; step_num = 0 ; last_step = 0
    do while (time_flag == 0)
      if (ftype == in_type(1) .or. ftype == in_type(2)) then
        call read_totn_line(fnum, fname, file_totn, ierr, fetime)
      else if (any(ftype == type_txt(:))) then
        read(unit=fnum,fmt=*,iostat=ierr) fetime
      else if (any(ftype == type_bin(:))) then
        read(unit=fnum,iostat=ierr) temp_etime
        fetime = temp_etime
      end if
      if (is_iostat_end(ierr) .and. step_num > 0 .and. last_step == 0) then
        rewind(fnum)
        last_step = step_num ; step_num = 0
        cycle
      else if (ierr /= 0) then
        call write_err_read(fnum)
      end if
      if (ftype == in_type(1) .or. ftype == in_type(2)) then
        if (file_totn < 0) then
          allocate(character(0) :: err_mes)
          err_mes = trim(adjustl(fname))//" number is wrong."
          call write_err_stop(err_mes)
          deallocate(err_mes)
        end if
      end if

      fetime = conv_unit_sec(fetime, fmulti) ; step_num = step_num + 1

      if (fetime <= st_init%rest_time .and. st_sim%res_type >= 1 .and.&
          st_sim%sim_type == 1 .and. step_num /= last_step) then
        if (ftype == in_type(1) .or. ftype == in_type(2)) then
          call skip_clas_point(fnum, file_totn)
        else if (ftype == in_type(3)) then
          call skip_2darray_txt(fnum, st_grid%nx, st_grid%ny)
        else if (ftype == in_type(5)) then
          call skip_3darray_txt(fnum, st_grid%nx, st_grid%ny, st_grid%nz)
        else if (ftype == in_type(4)) then
          call skip_2darray_bin(fnum, st_grid%nx, st_grid%ny)
        else if (ftype == in_type(6)) then
          call skip_3darray_bin(fnum, st_grid%nx, st_grid%ny, st_grid%nz)
        end if
      else
        time_flag = 1
      end if
    end do

    deallocate(type_txt, type_bin)

  end subroutine skip_file

  subroutine skip_file_int(ftype, bunit, fmulti, fstep, finend, fname, fnum, fetime)
  !*********************************************************************************************
  ! skip_file_int -- Skip for time interval list file
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: close_file
    ! -- inout
    integer(I4), intent(in) :: ftype, bunit
    real(DP), intent(in) :: fmulti, fstep, finend
    character(*), intent(in) :: fname
    integer(I4), intent(inout) :: fnum
    real(DP), intent(inout) :: fetime
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: time_flag, count_num
    integer(I4), allocatable :: type_txt(:), type_bin(:)
    character(CHALEN) :: intpath
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(type_txt(2), type_bin(2))
    type_txt(:) = [in_type(3), in_type(5)] ; type_bin(:) = [in_type(4), in_type(6)]

    allocate(character(0) :: err_mes)
    err_mes = "input "//trim(adjustl(fname))//" time interval"
    time_flag = 0 ; count_num = 0
    do while (time_flag == 0)
      fetime = conv_unit_sec(finend + fstep*count_num, fmulti)
      if (fetime <= st_init%rest_time .and. st_sim%res_type >= 1 .and.&
          st_sim%sim_type == 1) then
        read(unit=bunit,fmt='(a)',iostat=ierr) intpath
        if (is_iostat_end(ierr)) then
          backspace(bunit)
          exit
        else if (ierr /= 0) then
          call write_err_read(bunit)
        end if
        call close_file(fnum)
        if (any(ftype == type_txt(:))) then
          ! -- Open new read text file (new_rtxt)
            call open_new_rtxt(1, 0, trim(adjustl(intpath)), err_mes, fnum)
        else if (any(ftype == type_bin(:))) then
          ! -- Open new read binary file (new_rbin)
            call open_new_rbin(1, 0, trim(adjustl(intpath)), err_mes, fnum)
        end if
        count_num = count_num + 1
      else
        time_flag = 1
      end if
    end do

    deallocate(type_txt, type_bin, err_mes)

  end subroutine skip_file_int

  subroutine read_totn_line(fnum, fname, totn, ierr, etime)
  !*********************************************************************************************
  ! read_totn_line -- Read total number line of classification and point file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum
    character(*), intent(in) :: fname
    integer(I4), intent(out) :: totn, ierr
    real(DP), intent(inout), optional :: etime
    ! -- local
    integer(I4) :: lead_ierr
    real(DP) :: lead_val(3)
    character(CHALEN) :: totn_line
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; totn_line = ""
    do while (ierr == 0 .and. verify(totn_line, " "//achar(9)) == 0)
      read(unit=fnum,fmt='(a)',iostat=ierr) totn_line
    end do

    if (ierr == 0) then
      if (present(etime)) then
        read(totn_line,*,iostat=ierr) totn, etime
      else
        read(totn_line,*,iostat=ierr) totn
      end if
      lead_val(:) = huge(1.00_DP)
      read(totn_line,*,iostat=lead_ierr) lead_val(:)
      if (lead_ierr == 0 .and. lead_val(3) /= huge(1.00_DP)) then
        call write_err_stop("The total number line is missing in "//trim(adjustl(fname))//&
                            " file.")
      end if
    end if

  end subroutine read_totn_line

  subroutine skip_clas_point(fnum, targn)
  !*********************************************************************************************
  ! skip_clas_point -- Skip classification and point input file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, targn
    ! -- local
    integer(I4) :: i
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, targn
      read(unit=fnum,fmt=*,iostat=ierr)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine skip_clas_point

  subroutine skip_2darray_txt(fnum, inx, iny)
  !*********************************************************************************************
  ! skip_2darray_txt -- Skip 2d array text format file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    real(DP) :: dummy
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do j = 1, iny
      read(unit=fnum,fmt=*,iostat=ierr) (dummy, i = 1, inx)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end do

  end subroutine skip_2darray_txt

  subroutine skip_3darray_txt(fnum, inx, iny, inz)
  !*********************************************************************************************
  ! skip_3darray_txt -- Skip 3d array text format file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    real(DP) :: dummy
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do k = 1, inz
      do j = 1, iny
        read(unit=fnum,fmt=*,iostat=ierr) (dummy, i = 1, inx)
        if (ierr /= 0) then
          call write_err_read(fnum)
        end if
      end do
    end do

  end subroutine skip_3darray_txt

  subroutine skip_2darray_bin(fnum, inx, iny)
  !*********************************************************************************************
  ! skip_2darray_bin -- Skip 2d array binary format file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny
    ! -- local
    integer(I4) :: i, j
    integer(I4) :: ierr
    real(SP) :: dummy
    !-------------------------------------------------------------------------------------------
    ierr = 0
    read(unit=fnum,iostat=ierr) ((dummy, i = 1, inx), j = 1, iny)
    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

  end subroutine skip_2darray_bin

  subroutine skip_3darray_bin(fnum, inx, iny, inz)
  !*********************************************************************************************
  ! skip_3darray_bin -- Skip 3d array binary format file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, inx, iny, inz
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: ierr
    real(SP) :: dummy
    !-------------------------------------------------------------------------------------------
    ierr = 0
    read(unit=fnum,iostat=ierr) (((dummy, i = 1, inx), j = 1, iny), k = 1, inz)
    if (ierr /= 0) then
      call write_err_read(fnum)
    end if

  end subroutine skip_3darray_bin

  subroutine flat_2d_2di4(inx, iny, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_2di4 -- Flatten 2d array to 2d flat integer array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny
    integer(I4), intent(in) :: array_in(:,:)
    integer(I4), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, s_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, s_num)
    do j = 1, iny
      do i = 1, inx
        s_num = inx*(j-1) + i
        flat_out(s_num) = array_in(i,j)
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_2di4

  subroutine flat_2d_2dr4(inx, iny, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_2dr4 -- Flatten 2d array to 2d flat real4 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny
    real(SP), intent(in) :: array_in(:,:)
    real(SP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, s_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, s_num)
    do j = 1, iny
      do i = 1, inx
        s_num = inx*(j-1) + i
        flat_out(s_num) = array_in(i,j)
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_2dr4

  subroutine flat_2d_2dr8(inx, iny, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_2dr8 -- Flatten 2d array to 2d flat real8 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny
    real(DP), intent(in) :: array_in(:,:)
    real(DP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, s_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, s_num)
    do j = 1, iny
      do i = 1, inx
        s_num = inx*(j-1) + i
        flat_out(s_num) = array_in(i,j)
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_2dr8

  subroutine flat_2d_3di4(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_3di4 --  Flatten 2d array to 3d flat integer array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    integer(I4), intent(in) :: array_in(:,:)
    integer(I4), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_3di4

  subroutine flat_2d_3dr4(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_3dr4 --  Flatten 2d array to 3d flat real4 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    real(SP), intent(in) :: array_in(:,:)
    real(SP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_3dr4

  subroutine flat_2d_3dr8(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_2d_3dr8 --  Flatten 2d array to 3d flat real8 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    real(DP), intent(in) :: array_in(:,:)
    real(DP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_2d_3dr8

  subroutine flat_3d_3di4(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_3d_3di4 -- Convert 3d array to 3d flat integer array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    integer(I4), intent(in) :: array_in(:,:,:)
    integer(I4), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j,k)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_3d_3di4

  subroutine flat_3d_3dr4(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_3d_3dr4 -- Convert 3d array to 3d flat real4 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    real(SP), intent(in) :: array_in(:,:,:)
    real(SP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j,k)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_3d_3dr4

  subroutine flat_3d_3dr8(inx, iny, inz, array_in, flat_out)
  !*********************************************************************************************
  ! flat_3d_3dr8 -- Convert 3d array to 3d flat real8 array
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: inx, iny, inz
    real(DP), intent(in) :: array_in(:,:,:)
    real(DP), intent(out) :: flat_out(:)
    ! -- local
    integer(I4) :: i, j, k, c_num
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, c_num)
    do k = 1, inz
      do j = 1, iny
        do i = 1, inx
          c_num = inx*(iny*(k-1) + (j-1)) + i
          flat_out(c_num) = array_in(i,j,k)
        end do
      end do
    end do
    !$omp end parallel do

  end subroutine flat_3d_3dr8

  subroutine read_next(ftype, fnum, multi, mess, nx_totn, flag, etime, ierr)
  !*********************************************************************************************
  ! read_next -- Read next time
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_read, only: read_mpi_head
#endif
    ! -- inout
    integer(I4), intent(in) :: ftype, fnum
    real(DP), intent(in) :: multi
    character(*), intent(in) :: mess
    integer(I4), intent(inout) :: nx_totn, flag
    real(DP), intent(inout) :: etime
    integer(I4), intent(out) :: ierr
    ! -- local
    integer(I4), allocatable :: type_txt(:), type_bin(:)
    real(SP) :: temp_etime
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    allocate(type_txt(2), type_bin(2))
    type_txt(:) = [in_type(3), in_type(5)] ; type_bin(:) = [in_type(4), in_type(6)]

    ierr = 0
    allocate(character(0) :: err_mes)
    err_mes = "Read final step in "//mess//" file."
    if (ftype == in_type(1) .or. ftype == in_type(2)) then
      if (st_mpi%rank == 0) then
        call read_totn_line(fnum, mess, nx_totn, ierr, etime)
        if (ierr /= 0) then
          call write_logf(err_mes)
          flag = 0 ; etime = DINFI
        else
          etime = conv_unit_sec(etime, multi)
        end if
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast scalar value (val)
          call bcast_val(nx_totn, mess//" total number")
      end if
#endif

    else if (any(ftype == type_txt(:))) then
      if (st_mpi%rank == 0) then
        read(unit=fnum,fmt=*,iostat=ierr) etime
        if (ierr /= 0) then
          call write_logf(err_mes)
          flag = 0 ; etime = DINFI
        else
          etime = conv_unit_sec(etime, multi)
        end if
      end if

    else if (any(ftype == type_bin(:))) then
#ifdef MPI_MSG
      ! -- Read mpi header (mpi_head)
        call read_mpi_head(fnum, ierr, temp_etime)
#else
      read(unit=fnum,iostat=ierr) temp_etime
#endif
      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          call write_logf(err_mes)
        end if
        flag = 0 ; etime = DINFI
      else
        etime = conv_unit_sec(real(temp_etime, kind=DP), multi)
      end if
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Bcast scalar value (val)
        call bcast_val(flag, mess//" flag value")
      ! -- Bcast scalar value (val)
        call bcast_val(ierr, mess//" error value")
      ! -- Bcast scalar value (val)
        call bcast_val(etime, mess//" end time value")
    end if
#endif

    deallocate(type_txt, type_bin, err_mes)

  end subroutine read_next

  subroutine read_intn(ftype, fnum, multi, fstep, mess, intfn, flag, ierr, etime)
  !*********************************************************************************************
  ! read_intn -- Read next time for time interval file
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: MONSEC, YEARSEC
    use initial_module, only: conv_sec_unit
#ifdef MPI_MSG
    use mpi_utility, only: bcast_file
    use mpi_read, only: open_mpi_read_file
#endif
    ! -- inout
    integer(I4), intent(in) :: ftype, fnum
    real(DP), intent(in) :: multi, fstep
    character(*), intent(in) :: mess
    integer(I4), intent(inout) :: intfn, flag, ierr
    real(DP), intent(inout) :: etime
    ! -- local
    integer(I4), allocatable :: type_txt(:), type_bin(:)
    character(CHALEN) :: nxi_path
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    allocate(type_txt(2), type_bin(2))
    type_txt(:) = [in_type(3), in_type(5)] ; type_bin(:) = [in_type(4), in_type(6)]

    ierr = 0
    allocate(character(0) :: err_mes)
    err_mes = "Read final step in "//mess//" timeseries file."
    if (st_mpi%rank == 0) then
      read(unit=fnum,fmt='(a)',iostat=ierr) nxi_path
      if (ierr /= 0) then
        call write_logf(err_mes)
      end if
    end if
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Bcast scalar value (val)
        call bcast_val(ierr, mess//" error value")
      ! -- Bcast file (file)
        call bcast_file(nxi_path, mess//" timeseries")
    end if
#endif

    if (ierr /= 0) then
      flag = 0 ; etime = DINFI
      return
    end if

    if (any(ftype == type_txt(:))) then
      if (st_mpi%rank == 0) then
        ! -- Open new read text file (new_rtxt)
          call open_new_rtxt(1, 0, trim(adjustl(nxi_path)), mess//" timeseries", intfn, ierr)
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast scalar value (val)
          call bcast_val(ierr, mess//" error value")
        ! -- Bcast scalar value (val)
          call bcast_val(intfn, mess//" file number")
      end if
#endif

    else if (any(ftype == type_bin(:))) then
#ifdef MPI_MSG
      ! -- Open mpi read file (mpi_read_file)
        call open_mpi_read_file(1, 0, trim(adjustl(nxi_path)), mess//" timeseries", intfn, ierr)
#else
      ! -- Open read new binary file (new_rbin)
        call open_new_rbin(1, 0, trim(adjustl(nxi_path)), mess//" timeseries", intfn, ierr)
#endif
    end if

    if (st_sim%sim_type == 1 .and. (multi == MONSEC .or. multi == YEARSEC)) then
      etime = conv_unit_sec(conv_sec_unit(etime, multi) + fstep, multi)
    else
      etime = etime + fstep*multi
    end if

    deallocate(type_txt, type_bin, err_mes)

  end subroutine read_intn

  subroutine read_2d_calcreg(fnum, ftype, tg_flag, c_count)
  !*********************************************************************************************
  ! read_2d_calcreg -- Read calcluation region file from 2d file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype
    integer(I4), intent(out) :: tg_flag(:)
    integer(I4), intent(out) :: c_count
    ! -- local
    integer(I4) :: i, j, k, c_num, ierr
    integer(I4), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    allocate(array_read(st_grid%nx,st_grid%ny))
    !$omp parallel do private(j)
    do j = 1, st_grid%ny
      array_read(:,j) = 0
    end do
    !$omp end parallel do

    ierr = 0
    if (ftype == in_type(3)) then
      do j = 1, st_grid%ny
        read(unit=fnum,fmt=*,iostat=ierr) (array_read(i,j), i = 1, st_grid%nx)
        if (ierr /= 0) then
          call write_err_read(fnum)
        end if
      end do
    else if (ftype == in_type(4)) then
      read(unit=fnum,iostat=ierr) ((array_read(i,j), i = 1, st_grid%nx), j = 1, st_grid%ny)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end if

    c_count = 0
    !$omp parallel do private(i, j, k, c_num) reduction(+:c_count)
    do k = 1, st_grid%nz
      do j = 1, st_grid%ny
        do i = 1, st_grid%nx
          c_num = st_grid%nx*st_grid%ny*(k-1) + st_grid%nx*(j-1) + i
          tg_flag(c_num) = array_read(i,j)
          if (tg_flag(c_num) > 0) then
            c_count = c_count + 1
          end if
        end do
      end do
    end do
    !$omp end parallel do

    deallocate(array_read)

  end subroutine read_2d_calcreg

  subroutine read_3d_calcreg(fnum, ftype, tg_flag, c_count)
  !*********************************************************************************************
  ! read_3d_calcreg -- Read calcluation region file from 3d file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype
    integer(I4), intent(out) :: tg_flag(:)
    integer(I4), intent(out) :: c_count
    ! -- local
    integer(I4) :: i, j, k, c_num, ierr
    integer(I4), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    allocate(array_read(st_grid%nx,st_grid%ny,st_grid%nz))
    !$omp parallel do private(k)
    do k = 1, st_grid%nz
      array_read(:,:,k) = 0
    end do
    !$omp end parallel do

    ierr = 0
    if (ftype == in_type(5)) then
      do k = 1, st_grid%nz
        do j = 1, st_grid%ny
          read(unit=fnum,fmt=*,iostat=ierr) (array_read(i,j,k), i = 1, st_grid%nx)
          if (ierr /= 0) then
            call write_err_read(fnum)
          end if
        end do
      end do
    else if (ftype == in_type(6)) then
      read(unit=fnum,iostat=ierr) &
        (((array_read(i,j,k), i = 1, st_grid%nx), j = 1, st_grid%ny), k = 1, st_grid%nz)
      if (ierr /= 0) then
        call write_err_read(fnum)
      end if
    end if

    c_count = 0
    !$omp parallel do private(i, j, k, c_num) reduction(+:c_count)
    do k = 1, st_grid%nz
      do j = 1, st_grid%ny
        do i = 1, st_grid%nx
          c_num = st_grid%nx*st_grid%ny*(k-1) + st_grid%nx*(j-1) + i
          tg_flag(c_num) = array_read(i,j,k)
          if (tg_flag(c_num) > 0) then
            c_count = c_count + 1
          end if
        end do
      end do
    end do
    !$omp end parallel do

    deallocate(array_read)

  end subroutine read_3d_calcreg

  function is_out_grid(x_num, y_num, z_num, all_flag) result(out_flag)
  !*********************************************************************************************
  ! is_out_grid -- Check whether a position is outside the grid
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: x_num, y_num, z_num
    logical, intent(in) :: all_flag
    ! -- local
    integer(I4) :: i
    integer(I4) :: pos_val(3), grid_num(3)
    logical :: out_flag
    !-------------------------------------------------------------------------------------------
    pos_val = [x_num, y_num, z_num] ; grid_num = [st_grid%nx, st_grid%ny, st_grid%nz]
    out_flag = .false.
    do i = 1, 3
      ! -1 gives all cells of the direction
      if (.not. (all_flag .and. pos_val(i) == -1)) then
        out_flag = out_flag .or. pos_val(i) < 1 .or. pos_val(i) > grid_num(i)
      end if
    end do

  end function is_out_grid

end module read_module

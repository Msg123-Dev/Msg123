module mpi_set
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: FACE, SZERO, DZERO
  use utility_module, only: st_mpi, write_err_stop
  use initial_module, only: st_sim, st_ctrl, st_schm, st_grid, st_in_type, st_out_type,&
                            st_out_step, st_out_time
  use mpi

  implicit none
  private
  public :: bcast_ici_set, bcast_sim_flag, bcast_xyz_num, bcast_clas_set, bcast_glob_flag
  public :: set_calc_view, set_seal_view, set_cell_view, set_rest_view, set_write_fview
  public :: senrec_reg_info
  public :: bcast_calc_ftype, bcast_sim_val, bcast_glob_xyzv
  public :: bcast_retn_clas, bcast_parm_clas, bcast_init_dep
  public :: bcast_bound_ftype, bcast_solval
  public :: senrec_neibval, senrec_faceval
  public :: scatter_xyval, scatter_xyzval
  public :: bcast_clas_val, bcast_2dpoint, bcast_3dpoint, bcast_wellpoint
  integer(I4), public :: cals_i4view, calc_i4view
  integer(I4), public :: cals_r4view, cals_r4hview, calc_r4view, calc_r4hview
  integer(I4), public :: surf_r4view, surf_r4hview, cell_r4view, cell_r4hview
  integer(I4), public :: rest_view
  integer(I4), public :: write_2dview, write_3dview, write_2d_num, write_3d_num
  integer(I4), allocatable, public :: write_2d_ind(:), write_3d_ind(:)
  integer(I4), allocatable, public :: seal_2d_glo(:), seal_3d_glo(:)

  interface scatter_xyval
    module procedure scatter_i4xy
    module procedure scatter_r4xy
    module procedure scatter_r8xy
  end interface

  interface scatter_xyzval
    module procedure scatter_i4xyz
    module procedure scatter_r4xyz
    module procedure scatter_r8xyz
  end interface

  interface senrec_neibval
    module procedure senrec_neib_i4
    module procedure senrec_neib_r4
    module procedure senrec_neib_r8
  end interface

  interface senrec_faceval
    module procedure senrec_face_i4
    module procedure senrec_face_r4
    module procedure senrec_face_r8
  end interface

  interface bcast_clas_val
    module procedure bcast_clas_val_r4
    module procedure bcast_clas_val_r8
  end interface

  ! -- local

  contains

  subroutine bcast_ici_set(get_mat, put_mat, get_cama, put_cama, mcomp, mgrid, ici_file)
  !*********************************************************************************************
  ! bcast_ici_set -- Bcast ici set
  !*********************************************************************************************
    ! -- module

    ! -- inout
    logical, intent(inout) :: get_mat, put_mat, get_cama, put_cama
    character(*), intent(inout) :: mcomp, mgrid, ici_file
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: length
    !-------------------------------------------------------------------------------------------
    ierr = 0
    length = len_trim(mcomp)
    call MPI_BCAST(length, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the component name length for ILS.")
      end if
    end if

    call MPI_BCAST(mcomp, length, MPI_CHARACTER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the component name for ILS.")
      end if
    end if

    length = len_trim(mgrid)
    call MPI_BCAST(length, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid name length for ILS.")
      end if
    end if

    call MPI_BCAST(mgrid, length, MPI_CHARACTER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid name for ILS.")
      end if
    end if

    length = len_trim(ici_file)
    call MPI_BCAST(length, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the coupling conf file length for ILS.")
      end if
    end if

    call MPI_BCAST(ici_file, length, MPI_CHARACTER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the coupling conf file for ILS.")
      end if
    end if

    call MPI_BCAST(get_mat, 1, MPI_LOGICAL, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the MATSIRO get flag for ILS.")
      end if
    end if

    call MPI_BCAST(put_mat, 1, MPI_LOGICAL, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the MATSIRO put flag for ILS.")
      end if
    end if

    call MPI_BCAST(get_cama, 1, MPI_LOGICAL, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the CaMa-Flood get flag for ILS.")
      end if
    end if

    call MPI_BCAST(put_cama, 1, MPI_LOGICAL, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the CaMa-Flood put flag for ILS.")
      end if
    end if

  end subroutine bcast_ici_set

  subroutine bcast_sim_flag()
  !*********************************************************************************************
  ! bcast_sim_flag -- Bcast simulation flag
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_sim%sim_type, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the simulation type.")
      end if
    end if

    call MPI_BCAST(st_sim%res_type, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the calculation time type.")
      end if
    end if

    call MPI_BCAST(st_sim%reg_type, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the calculation region type.")
      end if
    end if

    call MPI_BCAST(st_sim%reg_neib, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the calculation neighbor region.")
      end if
    end if

    ! -- Bcast configuration structures as bytes
    call MPI_BCAST(st_ctrl, storage_size(st_ctrl)/8, MPI_BYTE, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the solution control setting.")
      end if
    end if

    call MPI_BCAST(st_schm, storage_size(st_schm)/8, MPI_BYTE, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the scheme setting.")
      end if
    end if

    call MPI_BCAST(st_out_type, storage_size(st_out_type)/8, MPI_BYTE, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the output file type setting.")
      end if
    end if

    call MPI_BCAST(st_out_step, storage_size(st_out_step)/8, MPI_BYTE, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the output step setting.")
      end if
    end if

    call MPI_BCAST(st_out_time, storage_size(st_out_time)/8, MPI_BYTE, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the output time setting.")
      end if
    end if

    call MPI_BCAST(st_in_type%scrn, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input well screen file type.")
      end if
    end if

  end subroutine bcast_sim_flag

  subroutine bcast_xyz_num()
  !*********************************************************************************************
  ! bcast_xyz_num -- Bcast xyz number
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_grid%nx, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid size in x direcition.")
      end if
    end if

    call MPI_BCAST(st_grid%ny, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid size in y direcition.")
      end if
    end if

    call MPI_BCAST(st_grid%nz, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid size in z direcition.")
      end if
    end if

    call MPI_BCAST(st_grid%nxyz, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the grid size in all direcition.")
      end if
    end if

  end subroutine bcast_xyz_num

  subroutine bcast_clas_set()
  !*********************************************************************************************
  ! bcast_clas_set -- Bcast classification setting
  !*********************************************************************************************
    ! -- module
    use constval_module, only: VARLEN
    use initial_module, only: st_clas
    ! -- inout

    ! -- local
    integer(I4) :: i, j, ierr
    integer(I4) :: char_leng
    integer(I4) :: clas_totn, max_clas, clas_len
    integer(I4), allocatable :: clas_num(:)
    integer(I4), allocatable :: clas_i(:,:), clas_j(:,:), clas_k(:,:)
    character(VARLEN), allocatable :: clas_name(:)
    !-------------------------------------------------------------------------------------------
    if (st_mpi%rank == 0) then
      clas_totn = st_clas%totn
    end if

    ierr = 0
    call MPI_BCAST(clas_totn, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the classification size.")
      end if
    end if

    char_leng = len_trim(st_sim%inact_name)
    call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the inactive region name length.")
      end if
    end if

    call MPI_BCAST(st_sim%inact_name, char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the inactive region name.")
      end if
    end if

    if (st_mpi%rank /= 0) then
      st_clas%totn = clas_totn
    end if

    allocate(clas_name(clas_totn))
    !$omp parallel
    !$omp do private(i)
    do i = 1, clas_totn
      clas_name(i) = ""
    end do
    !$omp end do

    if (st_mpi%rank == 0) then
      !$omp do private(i)
      do i = 1, clas_totn
        clas_name(i) = st_clas%name(i)
      end do
      !$omp end do
    end if
    !$omp end parallel

    do i = 1, clas_totn
      char_leng = len_trim(clas_name(i))
      call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast the classification name "//trim(clas_name(i))&
                              //" length.")
        end if
      end if

      call MPI_BCAST(clas_name(i), char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast the classification name "//trim(clas_name(i))//".")
        end if
      end if
    end do

    if (st_mpi%rank /= 0) then
      allocate(st_clas%name(clas_totn))
      !$omp parallel do private(i)
      do i = 1, clas_totn
        st_clas%name(i) = ""
        st_clas%name(i) = clas_name(i)
      end do
      !$omp end parallel do
    end if

    allocate(clas_num(clas_totn))
    !$omp parallel do private(i)
    do i = 1, clas_totn
      clas_num(i) = 0
    end do
    !$omp end parallel do

    if (st_mpi%rank == 0) then
      !$omp parallel do private(i)
      do i = 1, clas_totn
        clas_num(i) = st_clas%num(i)
      end do
      !$omp end parallel do
    end if

    call MPI_BCAST(clas_num, clas_totn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the size in each classification name.")
      end if
    end if

    if (st_mpi%rank /= 0) then
      allocate(st_clas%num(clas_totn))
      !$omp parallel do private(i)
      do i = 1, clas_totn
        st_clas%num(i) = 0
        st_clas%num(i) = clas_num(i)
      end do
      !$omp end parallel do
    end if

    max_clas = 0
    !$omp parallel do private(i) reduction(max:max_clas)
    do i = 1, clas_totn
      if (clas_num(i) > max_clas) then
        max_clas = clas_num(i)
      end if
    end do
    !$omp end parallel do

    allocate(clas_i(max_clas,clas_totn), clas_j(max_clas,clas_totn))
    allocate(clas_k(max_clas,clas_totn))
    !$omp parallel do private(j)
    do j = 1, clas_totn
      clas_i(:,j) = 0 ; clas_j(:,j) = 0 ; clas_k(:,j) = 0
    end do
    !$omp end parallel do

    if (st_mpi%rank == 0) then
      !$omp parallel do private(j)
      do j = 1, clas_totn
        clas_i(:,j) = st_clas%i(:,j) ; clas_j(:,j) = st_clas%j(:,j)
        clas_k(:,j) = st_clas%k(:,j)
      end do
      !$omp end parallel do
    end if

    clas_len = max_clas*clas_totn

    call MPI_BCAST(clas_i, clas_len, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the x number in classification file.")
      end if
    end if

    call MPI_BCAST(clas_j, clas_len, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the y number in classification file.")
      end if
    end if

    call MPI_BCAST(clas_k, clas_len, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the z number in classification file.")
      end if
    end if

    if (st_mpi%rank /= 0) then
      allocate(st_clas%i(max_clas,clas_totn), st_clas%j(max_clas,clas_totn))
      allocate(st_clas%k(max_clas,clas_totn))
      !$omp parallel do private(j)
      do j = 1, clas_totn
        st_clas%i(:,j) = 0 ; st_clas%j(:,j) = 0 ; st_clas%k(:,j) = 0
        st_clas%i(:,j) = clas_i(:,j) ; st_clas%j(:,j) = clas_j(:,j)
        st_clas%k(:,j) = clas_k(:,j)
      end do
      !$omp end parallel do
    end if

    deallocate(clas_name, clas_num, clas_i, clas_j, clas_k)

  end subroutine bcast_clas_set

  subroutine bcast_glob_flag(totreg_num, reg_flag, mpi_flag)
  !*********************************************************************************************
  ! bcast_glob_flag -- Bcast global flag value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(inout) :: totreg_num
    integer(I4), intent(inout) :: reg_flag(:), mpi_flag(:)
    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(totreg_num, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast the total region size.")
      end if
    end if

    call MPI_BCAST(reg_flag(1), st_grid%nxyz, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast global region flag.")
      end if
    end if

    call MPI_BCAST(mpi_flag(1), st_grid%nxyz, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast global mpi flag.")
      end if
    end if

  end subroutine bcast_glob_flag

  subroutine set_calc_view(loc_ncals, loc_ncalc, l2g_ij, l2g_ijk)
  !*********************************************************************************************
  ! set_calc_view -- Set calculation view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_ncals, loc_ncalc
    integer(I4), intent(in) :: l2g_ij(:), l2g_ijk(:)
    ! -- local
    integer(I4) :: i, ierr, tmptype
    integer(I4), allocatable :: xyblock(:), xyzblock(:), xytype(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xydis(:), xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(xyblock(loc_ncals), xydis(loc_ncals), xytype(loc_ncals))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncals
      xyblock(i) = 1
      xytype(i) = MPI_INTEGER
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncals
      xydis(i) = int((l2g_ij(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncals, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if

    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nx*st_grid%ny*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cals_i4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cals_i4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyblock(loc_ncals), xydis(loc_ncals), xytype(loc_ncals))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncals
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncals
      xydis(i) = int((l2g_ij(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncals, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nx*st_grid%ny*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cals_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cals_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for within range in xy"//&
                            " direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyblock(loc_ncals+1), xydis(loc_ncals+1), xytype(loc_ncals+1))
    xydis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncals+1
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncals
      xydis(i+1) = int(l2g_ij(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncals+1, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for within range in xy"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nx*st_grid%ny+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cals_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cals_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for within range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for within range in xy"//&
                            " direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyzblock(loc_ncalc), xyzdis(loc_ncalc), xyztype(loc_ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzblock(i) = 1
      xyztype(i) = MPI_INTEGER
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzdis(i) = int((l2g_ijk(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncalc, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nxyz*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, calc_i4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(calc_i4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

    allocate(xyzblock(loc_ncalc), xyzdis(loc_ncalc), xyztype(loc_ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzdis(i) = int((l2g_ijk(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncalc, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nxyz*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, calc_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(calc_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for in range in xyz"//&
                            " direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

    allocate(xyzblock(loc_ncalc+1), xyzdis(loc_ncalc+1), xyztype(loc_ncalc+1))
    xyzdis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncalc+1
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzdis(i+1) = int(l2g_ijk(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncalc+1, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for within range in xyz"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nxyz+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, calc_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for within range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(calc_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for within range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for in range in xyz direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_calc_view

  subroutine set_seal_view(loc_seas, loc_seac, l2g_ij, l2g_ijk)
  !*********************************************************************************************
  ! set_seal_view -- Set seal view
  !*********************************************************************************************
    ! -- module
    use utility_module, only: iheap_sort
    ! -- inout
    integer(I4), intent(in) :: loc_seas, loc_seac
    integer(I4), intent(in) :: l2g_ij(:), l2g_ijk(:)
    ! -- local
    integer(I4) :: i, ierr, tmptype
    integer(I4), allocatable :: xyblock(:), xyzblock(:), xytype(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xydis(:), xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(seal_2d_glo(loc_seas), seal_3d_glo(loc_seac))
    do i = 1, loc_seas
      seal_2d_glo(i) = l2g_ij(i)
    end do
    do i = 1, loc_seac
      seal_3d_glo(i) = l2g_ijk(i)
    end do
    call iheap_sort(seal_2d_glo, 1, loc_seas)
    call iheap_sort(seal_3d_glo, 1, loc_seac)

    allocate(xyblock(loc_seas), xydis(loc_seas), xytype(loc_seas))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_seas
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_seas
      xydis(i) = int((seal_2d_glo(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_seas, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for out of range in xy"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nx*st_grid%ny*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, surf_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for out of range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(surf_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for out of range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for in range in xy direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyblock(loc_seas+1), xydis(loc_seas+1), xytype(loc_seas+1))
    xydis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_seas+1
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_seas
      xydis(i+1) = int(seal_2d_glo(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_seas+1, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for out of range in xy"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nx*st_grid%ny+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, surf_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for out of range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(surf_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for out of range in xy"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for out of range in xy"//&
                            " direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyzblock(loc_seac), xyzdis(loc_seac), xyztype(loc_seac))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_seac
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_seac
      xyzdis(i) = int((seal_3d_glo(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_seac, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nxyz*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cell_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cell_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for out of range in xyz"//&
                            " direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

    allocate(xyzblock(loc_seac+1), xyzdis(loc_seac+1), xyztype(loc_seac+1))
    xyzdis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_seac+1
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_seac
      xyzdis(i+1) = int(seal_3d_glo(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_seac+1, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nxyz+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cell_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cell_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for out of range in xyz"//&
                            " direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_seal_view

  subroutine set_cell_view(loc_nsurf, loc_ncell, l2g_ij, l2g_ijk)
  !*********************************************************************************************
  ! set_cell_view -- Set cell view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_nsurf, loc_ncell
    integer(I4), intent(in) :: l2g_ij(:), l2g_ijk(:)
    ! -- local
    integer(I4) :: i, ierr, tmptype
    integer(I4), allocatable :: xyblock(:), xyzblock(:), xytype(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xydis(:), xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(xyblock(loc_nsurf), xydis(loc_nsurf), xytype(loc_nsurf))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_nsurf
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_nsurf
      xydis(i) = int((l2g_ij(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_nsurf, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for within range and sea"//&
                            " in xy direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nx*st_grid%ny*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, surf_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for out of range in xyz"//&
                            " direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(surf_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for within range and sea"//&
                            " in xy direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for within range and sea"//&
                            " in xy direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyblock(loc_nsurf+1), xydis(loc_nsurf+1), xytype(loc_nsurf+1))
    xydis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_nsurf+1
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_nsurf
      xydis(i+1) = int(l2g_ij(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_nsurf+1, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for within range and sea in"//&
                            " xy direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nx*st_grid%ny+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, surf_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for within range and sea in"//&
                            " xy direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(surf_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for within range and sea in"//&
                            " xy direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for within range and sea"//&
                            " in xy direction.")
      end if
    end if

    deallocate(xyblock, xydis, xytype)

    allocate(xyzblock(loc_ncell), xyzdis(loc_ncell), xyztype(loc_ncell))
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncell
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncell
      xyzdis(i) = int((l2g_ijk(i)-1)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncell, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype without header for within range and sea"//&
                            " in xyz direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int(st_grid%nxyz*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cell_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype without header for within range and sea"//&
                            " in xyz direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cell_r4view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype without header for within range and sea"//&
                            " in xyz direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype without header for within range and sea"//&
                            " in xyz direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

    allocate(xyzblock(loc_ncell+1), xyzdis(loc_ncell+1), xyztype(loc_ncell+1))
    xyzdis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncell+1
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncell
      xyzdis(i+1) = int(l2g_ijk(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncell+1, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype with header for within range and sea in"//&
                            " xyz direction.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nxyz+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, cell_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype with header for within range and sea in"//&
                            " xyz direction.")
      end if
    end if
    call MPI_TYPE_COMMIT(cell_r4hview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype with header for within range and sea in"//&
                            " xyz direction.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype with header for within range and sea in"//&
                            " xyz direction.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_cell_view

  subroutine set_rest_view(loc_ncalc, glob_ncalc, l2g_ijk)
  !*********************************************************************************************
  ! set_rest_view -- Set restart view
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_ncalc, glob_ncalc
    integer(I4), intent(in) :: l2g_ijk(:)
    ! -- local
    integer(I4) :: i, ierr, tmptype
    integer(I4), allocatable :: xyzblock(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(xyzblock(loc_ncalc+1), xyzdis(loc_ncalc+1), xyztype(loc_ncalc+1))
    xyzdis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_ncalc+1
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL8
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_ncalc
      xyzdis(i+1) = int(l2g_ijk(i)*8, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    call MPI_TYPE_CREATE_STRUCT(loc_ncalc+1, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype for restart.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((glob_ncalc+1)*8, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, rest_view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype for restart.")
      end if
    end if
    call MPI_TYPE_COMMIT(rest_view, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype for restart.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype for restart.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_rest_view

  subroutine set_write_fview(cals, calc, l2g_ij, l2g_ijk, sort_ns, sort_nc)
  !*********************************************************************************************
  ! set_write_fview -- Set write file view
  !*********************************************************************************************
    ! -- module
    use mpi_utility, only: alltoall_val, alltoallv_val
    ! -- inout
    integer(I4), intent(in) :: cals, calc
    integer(I4), intent(in) :: l2g_ij(:), l2g_ijk(:)
    integer(I4), intent(in) :: sort_ns(:), sort_nc(:)
    ! -- local
    integer(I4) :: i, j, k, ierr, tmptype
    integer(I4) :: loc_cals, loc_calc, nxy, base_num, rem_num, home_sta, home_num, home_rank
    integer(I4) :: add_num
    integer(I4), allocatable :: send_count(:), recv_count(:), pos_send(:), pos_recv(:)
    integer(I4), allocatable :: cover_home(:), sort_all(:)
    integer(I4), allocatable :: xyblock(:), xytype(:)
    integer(I4), allocatable :: xyzblock(:), xyztype(:)
    integer(KIND=MPI_ADDRESS_KIND) :: lb, extent
    integer(KIND=MPI_ADDRESS_KIND), allocatable :: xydis(:), xyzdis(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0

    nxy = st_grid%nx*st_grid%ny
    base_num = nxy/st_mpi%totn ; rem_num = mod(nxy, st_mpi%totn)
    home_num = base_num
    if (st_mpi%rank < rem_num) then
      home_num = base_num + 1
    end if
    home_sta = st_mpi%rank*base_num + min(st_mpi%rank, rem_num) + 1
    allocate(send_count(st_mpi%totn), recv_count(st_mpi%totn), pos_send(size(sort_ns(:))+1))
    do i = 1, st_mpi%totn
      send_count(i) = 0
    end do
    do i = 1, size(sort_ns(:))
      if (sort_ns(i) <= rem_num*(base_num+1)) then
        home_rank = (sort_ns(i)-1)/(base_num+1)
      else
        home_rank = rem_num + (sort_ns(i)-1-rem_num*(base_num+1))/base_num
      end if
      send_count(home_rank+1) = send_count(home_rank+1) + 1 ; pos_send(i) = sort_ns(i)
    end do
    ! -- AlltoAll value for MPI (val)
      call alltoall_val(send_count, "2d output cover count", recv_count)
    allocate(pos_recv(sum(recv_count(:))+1), cover_home(max(home_num,1)))
    ! -- AlltoAll variable value for MPI (val)
      call alltoallv_val(pos_send, send_count, recv_count, "2d output cover position", pos_recv)
    do i = 1, home_num
      cover_home(i) = 0
    end do
    do i = 1, sum(recv_count(:))
      cover_home(pos_recv(i)-home_sta+1) = 1
    end do
    add_num = count(cover_home(1:home_num) == 0)
    allocate(sort_all(size(sort_ns(:))+add_num))
    j = 0 ; k = 1
    do i = 1, home_num
      if (cover_home(i) == 0) then
        do while (k <= size(sort_ns(:)))
          if (sort_ns(k) > home_sta+i-1) then
            exit
          end if
          j = j + 1 ; sort_all(j) = sort_ns(k) ; k = k + 1
        end do
        j = j + 1 ; sort_all(j) = home_sta + i - 1
      end if
    end do
    do while (k <= size(sort_ns(:)))
      j = j + 1 ; sort_all(j) = sort_ns(k) ; k = k + 1
    end do
    deallocate(send_count, recv_count, pos_send, pos_recv, cover_home)

    loc_cals = size(sort_all(:)) + 1
    write_2d_num = loc_cals
    allocate(xyblock(loc_cals), xydis(loc_cals), xytype(loc_cals))
    allocate(write_2d_ind(cals))
    xydis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_cals
      xyblock(i) = 1
      xytype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_cals-1
      xydis(i+1) = int(sort_all(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    j = 1
    do i = 1, loc_cals-1
      if (j > cals) then
        exit
      end if
      if (sort_all(i) == l2g_ij(j)) then
        write_2d_ind(j) = i ; j = j + 1
      end if
    end do

    call MPI_TYPE_CREATE_STRUCT(loc_cals, xyblock, xydis, xytype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype for 2d output.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nx*st_grid%ny+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, write_2dview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype for 2d output.")
      end if
    end if
    call MPI_TYPE_COMMIT(write_2dview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype for 2d output.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype for 2d output.")
      end if
    end if

    deallocate(xyblock, xydis, xytype, sort_all)

    loc_calc = size(sort_nc(:)) + 1
    write_3d_num = loc_calc
    allocate(xyzblock(loc_calc), xyzdis(loc_calc), xyztype(loc_calc))
    allocate(write_3d_ind(calc))
    xyzdis(1) = 0_MPI_ADDRESS_KIND
    !$omp parallel
    !$omp do private(i)
    do i = 1, loc_calc
      xyzblock(i) = 1
      xyztype(i) = MPI_REAL4
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, loc_calc-1
      xyzdis(i+1) = int(sort_nc(i)*4, kind=MPI_ADDRESS_KIND)
    end do
    !$omp end do
    !$omp end parallel

    j = 1
    do i = 1, loc_calc-1
      if (j > calc) then
        exit
      end if
      if (sort_nc(i) == l2g_ijk(j)) then
        write_3d_ind(j) = i ; j = j + 1
      end if
    end do

    call MPI_TYPE_CREATE_STRUCT(loc_calc, xyzblock, xyzdis, xyztype, tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Create struct datatype for 3d output.")
      end if
    end if
    lb = 0_MPI_ADDRESS_KIND
    extent = int((st_grid%nxyz+1)*4, kind=MPI_ADDRESS_KIND)
    call MPI_TYPE_CREATE_RESIZED(tmptype, lb, extent, write_3dview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Resize struct datatype for 3d output.")
      end if
    end if
    call MPI_TYPE_COMMIT(write_3dview, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Commit struct datatype for 3d output.")
      end if
    end if
    call MPI_TYPE_FREE(tmptype, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Free struct datatype for 3d output.")
      end if
    end if

    deallocate(xyzblock, xyzdis, xyztype)

  end subroutine set_write_fview

  subroutine senrec_reg_info(pron, s_nreg, s_cend, s_cell, r_nreg, r_cend, r_cell)
  !*********************************************************************************************
  ! senrec_reg_info -- Send and Receive region information and calculation grid cells
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: pron
    integer(I4), intent(in) :: s_nreg(:), s_cend(0:), s_cell(:,:)
    integer(I4), allocatable, intent(out) :: r_nreg(:), r_cend(:), r_cell(:,:)
    ! -- local
    integer(I4) :: i, ierr
    integer(I4) :: nreg, ncel
    integer(I4), allocatable :: istat(:)
    !-------------------------------------------------------------------------------------------
    ierr = 0 ; nreg = 0 ; ncel = 0
    allocate(istat(MPI_STATUS_SIZE))
    !$omp parallel do private(i)
    do i = 1, MPI_STATUS_SIZE
      istat(i) = 0
    end do
    !$omp end parallel do

    if (pron == st_mpi%rank+1) then
      call MPI_SEND(size(s_nreg), 1, MPI_INTEGER, 0, 0, st_mpi%comm, ierr)
    else if (st_mpi%rank == 0) then
      call MPI_RECV(nreg, 1, MPI_INTEGER, pron-1, 0, st_mpi%comm, istat, ierr)
    end if

    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send&Receive local region size.")
      end if
    end if

    if (pron == st_mpi%rank+1) then
      call MPI_SEND(s_cend(0), size(s_cend), MPI_INTEGER, 0, 1, st_mpi%comm, ierr)
      if (size(s_nreg) > 0) then
        call MPI_SEND(s_nreg(1), size(s_nreg), MPI_INTEGER, 0, 2, st_mpi%comm, ierr)
      end if
    else if (st_mpi%rank == 0) then
      allocate(r_nreg(nreg), r_cend(0:nreg))
      !$omp parallel do private(i)
      do i = 1, nreg
        r_nreg(i) = 0
      end do
      !$omp end parallel do
      !$omp parallel do private(i)
      do i = 0, nreg
        r_cend(i) = 0
      end do
      !$omp end parallel do
      call MPI_RECV(r_cend(0), nreg+1, MPI_INTEGER, pron-1, 1, st_mpi%comm, istat, ierr)
      if (nreg > 0) then
        call MPI_RECV(r_nreg(1), nreg, MPI_INTEGER, pron-1, 2, st_mpi%comm, istat, ierr)
      end if
      ncel = r_cend(nreg)
    end if

    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send&Receive local region flag.")
      end if
    end if

    if (pron == st_mpi%rank+1) then
      if (size(s_cell) > 0) then
        call MPI_SEND(s_cell(1,1), size(s_cell), MPI_INTEGER, 0, 3, st_mpi%comm, ierr)
      end if
    else if (st_mpi%rank == 0) then
      allocate(r_cell(4,ncel))
      if (ncel > 0) then
        call MPI_RECV(r_cell(1,1), size(r_cell), MPI_INTEGER, pron-1, 3,&
                      st_mpi%comm, istat, ierr)
      end if
    end if

    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send&Receive local grid number.")
      end if
    end if

    deallocate(istat)

  end subroutine senrec_reg_info

  subroutine bcast_calc_ftype()
  !*********************************************************************************************
  ! bcast_calc_ftype -- Bcast calculation file type
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_in_type%retn, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast retention file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%parm, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast parameter file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%geog, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast geography file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%init, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast initial file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%mass, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast massbalance file type.")
      end if
    end if

  end subroutine bcast_calc_ftype

  subroutine bcast_sim_val()
  !*********************************************************************************************
  ! bcast_sim_val -- Bcast simulation value
  !*********************************************************************************************
    ! -- module
    use read_input, only: len_scal, len_scal_inv, z_base
    ! -- inout

    ! -- local
    integer(I4) :: ierr
    integer(I4) :: char_leng
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_sim%sta_date, 6, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast simulation date.")
      end if
    end if

    call MPI_BCAST(st_sim%calen_type, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast calendar type.")
      end if
    end if

    call MPI_BCAST(st_sim%end_time, 1, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast simulation end time.")
      end if
    end if

    call MPI_BCAST(st_sim%cal_fact, 1, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast calculation factor for end time.")
      end if
    end if

    call MPI_BCAST(len_scal, 1, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast length scale.")
      end if
    end if

    call MPI_BCAST(len_scal_inv, 1, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast inverse length scale.")
      end if
    end if
    call MPI_BCAST(z_base, 1, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast datum base.")
      end if
    end if

    char_leng = len_trim(st_sim%cal_unit)
    call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast calculation unit length.")
      end if
    end if

    call MPI_BCAST(st_sim%cal_unit, char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast calculation unit.")
      end if
    end if

  end subroutine bcast_sim_val

  subroutine bcast_glob_xyzv()
  !*********************************************************************************************
  ! bcast_glob_xyzv -- Bcast global xyz value
  !*********************************************************************************************
    ! -- module
    use read_input, only: glob_x, glob_y, glob_z
    ! -- inout

    ! -- local
    integer(I4) :: ierr, nxy, nxyz
    !-------------------------------------------------------------------------------------------
    ierr = 0
    nxy = (st_grid%nx+1)*(st_grid%ny+1) ; nxyz = nxy*(st_grid%nz+1)

    call MPI_BCAST(glob_x(1,1), nxy, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast global grid value in x direcition.")
      end if
    end if

    call MPI_BCAST(glob_y(1,1), nxy, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast global grid value in y direcition.")
      end if
    end if

    call MPI_BCAST(glob_z(1,1,1), nxyz, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast global grid value in z direcition.")
      end if
    end if

  end subroutine bcast_glob_xyzv

  subroutine bcast_bound_ftype()
  !*********************************************************************************************
  ! bcast_bound_ftype -- Bcast boundary file type
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_in_type%seal, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input sea level file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%rech, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input recharge file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%well, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input well file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%weks, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input well start layer file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%weke, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input well end layer file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%prec, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input precipitation file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%evap, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input evapotranspiration file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%rive, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input river file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%lake, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input lake file type.")
      end if
    end if

    call MPI_BCAST(st_in_type%rfra, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast input root fraction file type.")
      end if
    end if

  end subroutine bcast_bound_ftype

  subroutine senrec_neib_i4(nbtot, nbnum, sind, rind, sitem, ritem, inv, outv)
  !*********************************************************************************************
  ! senrec_neib_i4 -- Send and Receive neighbor integer value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:), inv(:)
    integer(I4), intent(out) :: outv(:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    integer(I4), allocatable :: sbufint(:), rbufint(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
    end do
    !$omp end do
    !$omp end parallel

    send_count = 0 ; recv_count = 0
    !$omp parallel do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end parallel do
    allocate(sbufint(send_count), rbufint(recv_count))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count
      sbufint(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count
      rbufint(i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, jj)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        sbufint(j) = inv(jj)
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)+1 ; is_end = sind(i)
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufint(is_sta), sbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)+1 ; ir_end = rind(i)
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufint(ir_sta), rbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive neighbor integer values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send neighbor integer values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, k, kk)
    do i = 1, nbtot
      do k = rind(i-1)+1, rind(i)
        kk = ritem(k)
        outv(kk) = rbufint(k)
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufint, rbufint)

  end subroutine senrec_neib_i4

  subroutine senrec_neib_r4(nbtot, nbnum, sind, rind, sitem, ritem, inv, outv)
  !*********************************************************************************************
  ! senrec_neib_r4 -- Send and Receive neighbor real4 value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:)
    real(SP), intent(in) :: inv(:)
    real(SP), intent(out) :: outv(:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    real(SP), allocatable :: sbufreal(:), rbufreal(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    send_count = 0 ; recv_count = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end do
    !$omp end parallel
    allocate(sbufreal(send_count), rbufreal(recv_count))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count
      sbufreal(i) = SZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count
      rbufreal(i) = SZERO
    end do
    !$omp end do

    !$omp do private(i, j, jj)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        sbufreal(j) = inv(jj)
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)+1 ; is_end = sind(i)
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufreal(is_sta), sbuflen, MPI_REAL4, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)+1 ; ir_end = rind(i)
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufreal(ir_sta), rbuflen, MPI_REAL4, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive neighbor real4 values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send neighbor real4 values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, k, kk)
    do i = 1, nbtot
      do k = rind(i-1)+1, rind(i)
        kk = ritem(k)
        outv(kk) = rbufreal(k)
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufreal, rbufreal)

  end subroutine senrec_neib_r4

  subroutine senrec_neib_r8(nbtot, nbnum, sind, rind, sitem, ritem, inv, outv)
  !*********************************************************************************************
  ! senrec_neib_r8 -- Send and Receive neighbor real8 value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:)
    real(DP), intent(in) :: inv(:)
    real(DP), intent(out) :: outv(:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    real(DP), allocatable :: sbufreal(:), rbufreal(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    send_count = 0 ; recv_count = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end do
    !$omp end parallel
    allocate(sbufreal(send_count), rbufreal(recv_count))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count
      sbufreal(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count
      rbufreal(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, j, jj)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        sbufreal(j) = inv(jj)
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)+1 ; is_end = sind(i)
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufreal(is_sta), sbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)+1 ; ir_end = rind(i)
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufreal(ir_sta), rbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive neighbor real8 values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send neighbor real8 values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, k, kk)
    do i = 1, nbtot
      do k = rind(i-1)+1, rind(i)
        kk = ritem(k)
        outv(kk) = rbufreal(k)
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufreal, rbufreal)

  end subroutine senrec_neib_r8

  subroutine senrec_face_i4(nbtot, nbnum, sind, rind, sitem, ritem, ind, outd)
  !*********************************************************************************************
  ! senrec_face_i4 -- Send and Receive face integer value
  !*********************************************************************************************
    ! -- module
    use constval_module, only: FACE
    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:)
    integer(I4), intent(in) :: ind(:,:)
    integer(I4), intent(out) :: outd(:,:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    integer(I4), allocatable :: sbufreal(:), rbufreal(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    send_count = 0 ; recv_count = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end do
    !$omp end parallel
    allocate(sbufreal(send_count*FACE), rbufreal(recv_count*FACE))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count*FACE
      sbufreal(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count*FACE
      rbufreal(i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          sbufreal(kk) = ind(jj,k)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)*FACE+1 ; is_end = sind(i)*FACE
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufreal(is_sta), sbuflen, MPI_INTEGER, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)*FACE+1 ; ir_end = rind(i)*FACE
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufreal(ir_sta), rbuflen, MPI_INTEGER, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive face integer values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send face integer values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = rind(i-1)+1, rind(i)
        jj = ritem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          outd(jj,k) = rbufreal(kk)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufreal, rbufreal)

  end subroutine senrec_face_i4

  subroutine senrec_face_r4(nbtot, nbnum, sind, rind, sitem, ritem, ind, outd)
  !*********************************************************************************************
  ! senrec_face_r4 -- Send and Receive face real4 value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:)
    real(SP), intent(in) :: ind(:,:)
    real(SP), intent(out) :: outd(:,:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    real(SP), allocatable :: sbufreal(:), rbufreal(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    send_count = 0 ; recv_count = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
    end do
    !$omp end do

    !$omp do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end do
    !$omp end parallel
    allocate(sbufreal(send_count*FACE), rbufreal(recv_count*FACE))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count*FACE
      sbufreal(i) = SZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count*FACE
      rbufreal(i) = SZERO
    end do
    !$omp end do

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          sbufreal(kk) = ind(jj,k)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)*FACE+1 ; is_end = sind(i)*FACE
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufreal(is_sta), sbuflen, MPI_REAL4, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)*FACE+1 ; ir_end = rind(i)*FACE
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufreal(ir_sta), rbuflen, MPI_REAL4, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive face real4 values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send face real4 values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = rind(i-1)+1, rind(i)
        jj = ritem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          outd(jj,k) = rbufreal(kk)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufreal, rbufreal)

  end subroutine senrec_face_r4

  subroutine senrec_face_r8(nbtot, nbnum, sind, rind, sitem, ritem, ind, outd)
  !*********************************************************************************************
  ! senrec_face_r8 -- Send and Receive face real8 value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nbtot
    integer(I4), intent(in) :: nbnum(:), sind(0:), rind(0:), sitem(:), ritem(:)
    real(DP), intent(in) :: ind(:,:)
    real(DP), intent(out) :: outd(:,:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: sbuflen, rbuflen, send_count, recv_count
    integer(I4) :: is_sta, is_end, ir_sta, ir_end
    integer, allocatable :: requ_send(:), requ_recv(:)
    integer, allocatable :: stat_send(:,:), stat_recv(:,:)
    real(DP), allocatable :: sbufreal(:), rbufreal(:)
    !-------------------------------------------------------------------------------------------
    allocate(requ_send(nbtot), requ_recv(nbtot))
    allocate(stat_send(MPI_STATUS_SIZE,nbtot), stat_recv(MPI_STATUS_SIZE,nbtot))
    send_count = 0 ; recv_count = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, nbtot
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_send(:,i) = 0 ; stat_recv(:,i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, k) reduction(+:send_count, recv_count)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        send_count = send_count + 1
      end do
      do k = rind(i-1)+1, rind(i)
        recv_count = recv_count + 1
      end do
    end do
    !$omp end do
    !$omp end parallel
    allocate(sbufreal(send_count*FACE), rbufreal(recv_count*FACE))
    !$omp parallel
    !$omp do private(i)
    do i = 1, send_count*FACE
      sbufreal(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, recv_count*FACE
      rbufreal(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = sind(i-1)+1, sind(i)
        jj = sitem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          sbufreal(kk) = ind(jj,k)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    ierr = 0
    !$omp parallel
    !$omp single
    do i = 1, nbtot
      is_sta = sind(i-1)*FACE+1 ; is_end = sind(i)*FACE
      sbuflen = is_end - is_sta + 1
      if (sbuflen /= 0) then
        call MPI_ISEND(sbufreal(is_sta), sbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_send(i), ierr)
      end if
    end do
    do i = 1, nbtot
      ir_sta = rind(i-1)*FACE+1 ; ir_end = rind(i)*FACE
      rbuflen = ir_end - ir_sta + 1
      if (rbuflen /= 0) then
        call MPI_IRECV(rbufreal(ir_sta), rbuflen, MPI_REAL8, nbnum(i), 0, st_mpi%comm,&
                       requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(nbtot, requ_recv, stat_recv, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Receive face real8 values.")
      end if
    end if
    call MPI_WAITALL(nbtot, requ_send, stat_send, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Send face real8 values.")
      end if
    end if
    !$omp end single

    !$omp do private(i, j, jj, k, kk)
    do i = 1, nbtot
      do j = rind(i-1)+1, rind(i)
        jj = ritem(j)
        do k = 1, FACE
          kk = (j-1)*FACE + k
          outd(jj,k) = rbufreal(kk)
        end do
      end do
    end do
    !$omp end do
    !$omp end parallel

    deallocate(requ_send, requ_recv, stat_send, stat_recv, sbufreal, rbufreal)

  end subroutine senrec_face_r8

  subroutine bcast_retn_clas(clasn, reta, retn, res, retn_name)
  !*********************************************************************************************
  ! bcast_retn_clas -- Bcast retention classification value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: clasn
    real(SP), intent(inout) :: reta(:), retn(:), res(:)
    character(*), intent(inout) :: retn_name(:)
    ! -- local
    integer(I4) :: i, ierr, char_leng
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, clasn
      char_leng = len_trim(retn_name(i))
      call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast retention name "//retn_name(i)//" length.")
        end if
      end if

      call MPI_BCAST(retn_name(i), char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast retention name "//retn_name(i)//".")
        end if
      end if
    end do

    call MPI_BCAST(reta, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast van genuchten parameter alpha.")
      end if
    end if

    call MPI_BCAST(retn, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast van genuchten parameter n.")
      end if
    end if

    call MPI_BCAST(res, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast residual water content.")
      end if
    end if

  end subroutine bcast_retn_clas

  subroutine bcast_parm_clas(clasn, ksx, ksy, ksz, ss, ts, parm_name)
  !*********************************************************************************************
  ! bcast_parm_clas -- Bcast parameter classification value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: clasn
    real(SP), intent(inout) :: ksx(:), ksy(:), ksz(:), ss(:), ts(:)
    character(*), intent(inout) :: parm_name(:)
    ! -- local
    integer(I4) :: i, ierr, char_leng
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, clasn
      char_leng = len_trim(parm_name(i))
      call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast parameter name "//parm_name(i)//" length.")
        end if
      end if

      call MPI_BCAST(parm_name(i), char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast parameter name "//parm_name(i)//".")
        end if
      end if
    end do

    call MPI_BCAST(ksx, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast saturated hydraulic conductivity value in x direction.")
      end if
    end if

    call MPI_BCAST(ksy, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast saturated hydraulic conductivity value in y direction.")
      end if
    end if

    call MPI_BCAST(ksz, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast saturated hydraulic conductivity value in z direction.")
      end if
    end if

    call MPI_BCAST(ss, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast specific storage value.")
      end if
    end if

    call MPI_BCAST(ts, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast porosity value.")
      end if
    end if

  end subroutine bcast_parm_clas

  subroutine bcast_init_dep()
  !*********************************************************************************************
  ! bcast_init_dep -- Bcast initial depth
  !*********************************************************************************************
    ! -- module
    use initial_module, only: st_init
    ! -- inout

    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(st_init%depth, 1, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast initial depth value.")
      end if
    end if

  end subroutine bcast_init_dep

  subroutine bcast_clas_val_r4(clasn, cval, cname)
  !*********************************************************************************************
  ! bcast_clas_val_r4 -- Bcast real4 classification value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: clasn
    real(SP), intent(inout) :: cval(:)
    character(*), intent(inout) :: cname(:)
    ! -- local
    integer(I4) :: i, ierr, char_leng
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, clasn
      char_leng = len_trim(cname(i))
      call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast classification name "//cname(i)//" length.")
        end if
      end if

      call MPI_BCAST(cname(i), char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast classification name "//cname(i)//".")
        end if
      end if
    end do

    call MPI_BCAST(cval, clasn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast classification value.")
      end if
    end if

  end subroutine bcast_clas_val_r4

  subroutine bcast_clas_val_r8(clasn, cval, cname)
  !*********************************************************************************************
  ! bcast_clas_val_r8 -- Bcast real8 classification value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: clasn
    real(DP), intent(inout) :: cval(:)
    character(*), intent(inout) :: cname(:)
    ! -- local
    integer(I4) :: i, ierr, char_leng
    !-------------------------------------------------------------------------------------------
    ierr = 0
    do i = 1, clasn
      char_leng = len_trim(cname(i))
      call MPI_BCAST(char_leng, 1, MPI_INTEGER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast classification name "//cname(i)//" length.")
        end if
      end if

      call MPI_BCAST(cname(i), char_leng, MPI_CHARACTER, 0, st_mpi%comm, ierr)
      if (ierr /= MPI_SUCCESS) then
        if (st_mpi%rank == 0) then
          call write_err_stop("Broadcast classification name "//cname(i)//".")
        end if
      end if
    end do

    call MPI_BCAST(cval, clasn, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast classification value.")
      end if
    end if

  end subroutine bcast_clas_val_r8

  subroutine bcast_2dpoint(pointn, pi, pj, pval)
  !*********************************************************************************************
  ! bcast_2dpoint -- Bcast 2d point value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: pointn
    integer(I4), intent(inout) :: pi(:), pj(:)
    real(DP), intent(inout) :: pval(:)
    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(pi, pointn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d point position in x direction.")
      end if
    end if

    call MPI_BCAST(pj, pointn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d point position in y direction.")
      end if
    end if

    call MPI_BCAST(pval, pointn, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d point value.")
      end if
    end if


  end subroutine bcast_2dpoint

  subroutine bcast_3dpoint(pointn, pi, pj, pk, pval)
  !*********************************************************************************************
  ! bcast_3dpoint -- Bcast 3d point value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: pointn
    integer(I4), intent(inout) :: pi(:), pj(:), pk(:)
    real(DP), intent(inout) :: pval(:)
    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(pi, pointn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d point position in x direction.")
      end if
    end if

    call MPI_BCAST(pj, pointn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d point position in y direction.")
      end if
    end if

    call MPI_BCAST(pk, pointn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d point position in z direction.")
      end if
    end if

    call MPI_BCAST(pval, pointn, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d point value.")
      end if
    end if

  end subroutine bcast_3dpoint

  subroutine bcast_wellpoint(wpn, wid, wi, wj, wks, wke, wval)
  !*********************************************************************************************
  ! bcast_wellpoint -- Bcast well point value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: wpn
    integer(I4), intent(inout) :: wid(:), wi(:), wj(:), wks(:), wke(:)
    real(SP), intent(inout) :: wval(:)
    ! -- local
    integer(I4) :: ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(wid, wpn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point id.")
      end if
    end if

    call MPI_BCAST(wi, wpn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point position in x direction.")
      end if
    end if

    call MPI_BCAST(wj, wpn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point position in y direction.")
      end if
    end if

    call MPI_BCAST(wks, wpn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point start position in z direction.")
      end if
    end if

    call MPI_BCAST(wke, wpn, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point end position in z direction.")
      end if
    end if

    call MPI_BCAST(wval, wpn, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast well point value.")
      end if
    end if

  end subroutine bcast_wellpoint

  subroutine scatter_i4xy(loc_num, l2g_ij, xycell_in, xycalc_out)
  !*********************************************************************************************
  ! scatter_i4xy -- Scatter integer xy value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ij(:)
    integer(I4), intent(inout) :: xycell_in(:)
    integer(I4), intent(out) :: xycalc_out(:)
    ! -- local
    integer(I4) :: i, s_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xycell_in, st_grid%nx*st_grid%ny, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d integer value.")
      end if
    end if

    !$omp parallel do private(i, s_num)
    do i = 1, loc_num
      s_num = l2g_ij(i)
      xycalc_out(i) = xycell_in(s_num)
    end do
    !$omp end parallel do

  end subroutine scatter_i4xy

  subroutine scatter_r4xy(loc_num, l2g_ij, xycell_in, xycalc_out)
  !*********************************************************************************************
  ! scatter_r4xy -- Scatter real4 xy value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ij(:)
    real(SP), intent(inout) :: xycell_in(:)
    real(SP), intent(out) :: xycalc_out(:)
    ! -- local
    integer(I4) :: i, s_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xycell_in, st_grid%nx*st_grid%ny, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d real4 value.")
      end if
    end if

    !$omp parallel do private(i, s_num)
    do i = 1, loc_num
      s_num = l2g_ij(i)
      xycalc_out(i) = xycell_in(s_num)
    end do
    !$omp end parallel do

  end subroutine scatter_r4xy

  subroutine scatter_r8xy(loc_num, l2g_ij, xycell_in, xycalc_out)
  !*********************************************************************************************
  ! scatter_r8xy -- Scatter real8 xy value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ij(:)
    real(DP), intent(inout) :: xycell_in(:)
    real(DP), intent(out) :: xycalc_out(:)
    ! -- local
    integer(I4) :: i, s_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xycell_in, st_grid%nx*st_grid%ny, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 2d real8 value.")
      end if
    end if

    !$omp parallel do private(i, s_num)
    do i = 1, loc_num
      s_num = l2g_ij(i)
      xycalc_out(i) = xycell_in(s_num)
    end do
    !$omp end parallel do

  end subroutine scatter_r8xy

  subroutine scatter_i4xyz(loc_num, l2g_ijk, xyzcalc_in, xyzcalc_out)
  !*********************************************************************************************
  ! scatter_i4xyz -- Scatter integer xyz value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ijk(:)
    integer(I4), intent(inout) :: xyzcalc_in(:)
    integer(I4), intent(out) :: xyzcalc_out(:)
    ! -- local
    integer(I4) :: i, c_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xyzcalc_in, st_grid%nxyz, MPI_INTEGER, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d integer value.")
      end if
    end if

    !$omp parallel do private(i, c_num)
    do i = 1, loc_num
      c_num = l2g_ijk(i)
      xyzcalc_out(i) = xyzcalc_in(c_num)
    end do
    !$omp end parallel do

  end subroutine scatter_i4xyz

  subroutine scatter_r4xyz(loc_num, l2g_ijk, xyzcalc_in, xyzcalc_out)
  !*********************************************************************************************
  ! scatter_r4xyz -- Scatter real4 xyz value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ijk(:)
    real(SP), intent(inout) :: xyzcalc_in(:)
    real(SP), intent(out) :: xyzcalc_out(:)
    ! -- local
    integer(I4) :: i, c_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xyzcalc_in, st_grid%nxyz, MPI_REAL4, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d real4 value.")
      end if
    end if

    !$omp parallel do private(i, c_num)
    do i = 1, loc_num
      c_num = l2g_ijk(i)
      xyzcalc_out(i) = xyzcalc_in(c_num)
    end do
    !$omp end parallel do

  end subroutine scatter_r4xyz

  subroutine scatter_r8xyz(loc_num, l2g_ijk, xyzcalc_in, xyzcalc_out)
  !*********************************************************************************************
  ! scatter_r8xyz -- Scatter real8 xyz value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: l2g_ijk(:)
    real(DP), intent(inout) :: xyzcalc_in(:)
    real(DP), intent(out) :: xyzcalc_out(:)
    ! -- local
    integer(I4) :: i, c_num, ierr
    !-------------------------------------------------------------------------------------------
    ierr = 0
    call MPI_BCAST(xyzcalc_in, st_grid%nxyz, MPI_REAL8, 0, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast 3d real8 value.")
      end if
    end if

    !$omp parallel do private(i, c_num)
    do i = 1, loc_num
      c_num = l2g_ijk(i)
      xyzcalc_out(i) = xyzcalc_in(c_num)
    end do
    !$omp end parallel do

  end subroutine scatter_r8xyz

  subroutine bcast_solval()
  !*********************************************************************************************
  ! bcast_solval -- Bcast solution value
  !*********************************************************************************************
    ! -- module
    use mpi_utility, only: bcast_val
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    ! -- Bcast scalar value (val)
      call bcast_val(st_sim%ini_step, " initial time step value")
    ! -- Bcast scalar value (val)
      call bcast_val(st_sim%min_step, " minimum time step value")
    ! -- Bcast scalar value (val)
      call bcast_val(st_sim%max_step, " maximun time step value")
    ! -- Bcast scalar value (val)
      call bcast_val(st_sim%inc_fact, " increment multiplier value")
    ! -- Bcast scalar value (val)
      call bcast_val(st_sim%dec_fact, " decrement multiplier value")

  end subroutine bcast_solval

end module mpi_set

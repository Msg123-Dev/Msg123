module set_condition
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: CHALEN, SZERO, SNOVAL, SINFI, DZERO, DONE
  use types_module, only: hydr_set, bcnd_set, gmap_set
  use utility_module, only: st_mpi, gmap_init, gmap_put, gmap_get, gmap_free, close_file
  use utility_module, only: write_err_stop, get_ilen, conv_i2s, log_fnum
  use initial_module, only: in_type, st_grid, st_well, st_schm, st_clas
  use read_module, only: read_2dtxt, read_2dbin, read_3dtxt, read_3dbin, flat_2dto2d
  use read_module, only: flat_2dto3d, flat_3dto3d
  use set_cell, only: ncalc, ncals, neib_ncalc, st_conn, get_cals_grid
  use make_cell, only: st_geom
#ifdef MPI_MSG
  use mpi_utility, only: mpisum_val, mpimin_val
  use mpi_read, only: read_mpi_file, read_dist_file
  use mpi_set, only: scatter_xyval, scatter_xyzval
#endif

  implicit none
  private
  public :: set_clas2calc, set_clas2seal, set_point2seal, set_point2surf, set_bound2calc
  public :: set_mass2calc
  public :: set_2dfile2seal, set_3dfile2seal
  public :: set_2dfile2cals, set_2dfile2calc, set_3dfile2calc
  public :: set_point2well, set_2dwell, set_3dfile2well
  public :: read_wellscrn, set_well2index, set_well3d2index, set_wellprop
  public :: set_connect, set_srabyd, set_chabyd, check_surfw_area, set_wellconn

  interface set_clas2calc
    module procedure set_clas2calc_r4
    module procedure set_clas2calc_r8
  end interface

  interface set_2dfile2cals
    module procedure set_2di4_cals
    module procedure set_2dr4_cals
    module procedure set_2dr8_cals
  end interface

  interface set_2dfile2calc
    module procedure set_2di4_calc
    module procedure set_2dr4_calc
    module procedure set_2dr8_calc
  end interface

  interface set_3dfile2calc
    module procedure set_3di4_calc
    module procedure set_3dr4_calc
    module procedure set_3dr8_calc
  end interface

  integer(I4), public :: tconn_num
  integer(I4), allocatable, public :: off_row(:), off_index(:), conn_dir(:), sea_dir(:)
  integer(I4), allocatable, public :: left_off(:), right_off(:)
  type(hydr_set), public :: st_hydr
  type(bcnd_set), public :: st_bcnd
  !$acc declare create(st_hydr, st_bcnd)

  ! -- local
  integer(I4) :: scrn_miss = 0, nocell_wnum = 0, nocell_wmax = 0
  character(CHALEN) :: nocell_wpos = ""
  integer(I4), allocatable :: well_nflag(:), well_scrn(:), scrn_id(:)
  real(DP), allocatable :: scrn_top(:), scrn_bott(:), scrn_rad(:), skin_rad(:), skin_hyd(:)
  real(DP), allocatable :: reg_dis(:,:)
  real(DP), allocatable :: surf_dis(:)
  type(gmap_set) :: scrn_map

  contains

  subroutine set_clas2calc_r4(tgn, tg_val, tg_name, calc_val, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_clas2calc_r4 -- Set real4 calculation value from classification
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(in) :: tgn
    real(SP), intent(in) :: tg_val(:)
    character(*), intent(in) :: tg_name(:)
    real(SP), intent(inout) :: calc_val(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: out_num
    integer(I4), allocatable :: temp_flag(:)
    !-------------------------------------------------------------------------------------------
    out_num = size(calc_val(:))
    allocate(temp_flag(out_num))
    !$omp parallel do private(i)
    do i = 1, out_num
      temp_flag(i) = 0
    end do
    !$omp end parallel do

    do i = 1, tgn
      if (tg_val(i) /= SNOVAL) then
        do k = 1, st_clas%totn
          if (tg_name(i) == st_clas%name(k)) then
            !$omp parallel do private(j)
            do j = 1, out_num
              if (st_conn%clas_flag(j,k) == 1) then
                calc_val(j) = tg_val(i)
                temp_flag(j) = 1
              end if
            end do
            !$omp end parallel do
          end if
        end do
      end if
    end do

    if (present(tg_flag)) then
      !$omp parallel do private(i)
      do i = 1, out_num
        tg_flag(i) = temp_flag(i)
      end do
      !$omp end parallel do
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

    deallocate(temp_flag)

  end subroutine set_clas2calc_r4

  subroutine set_clas2calc_r8(tgn, tg_val, tg_name, calc_val, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_clas2calc_r8 -- Set real8 calculation value from classification
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(in) :: tgn
    real(DP), intent(in) :: tg_val(:)
    character(*), intent(in) :: tg_name(:)
    real(DP), intent(inout) :: calc_val(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: out_num
    integer(I4), allocatable :: temp_flag(:)
    !-------------------------------------------------------------------------------------------
    out_num = size(calc_val(:))
    allocate(temp_flag(out_num))
    !$omp parallel do private(i)
    do i = 1, out_num
      temp_flag(i) = 0
    end do
    !$omp end parallel do

    do i = 1, tgn
      if (tg_val(i) /= SNOVAL) then
        do k = 1, st_clas%totn
          if (tg_name(i) == st_clas%name(k)) then
            !$omp parallel do private(j)
            do j = 1, out_num
              if (st_conn%clas_flag(j,k) == 1) then
                calc_val(j) = tg_val(i)
                temp_flag(j) = 1
              end if
            end do
            !$omp end parallel do
          end if
        end do
      end if
    end do

    if (present(tg_flag)) then
      !$omp parallel do private(i)
      do i = 1, out_num
        tg_flag(i) = temp_flag(i)
      end do
      !$omp end parallel do
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

    deallocate(temp_flag)

  end subroutine set_clas2calc_r8

  subroutine set_clas2seal(tgn, tg_val, tg_name, tg_flag, tg_num, cell_val)
  !*********************************************************************************************
  ! set_clas2seal -- Set seal value from classification
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(in) :: tgn
    real(DP), intent(in) :: tg_val(:)
    character(*), intent(in) :: tg_name(:)
    integer(I4), intent(out) :: tg_flag(:)
    integer(I4), intent(out) :: tg_num
    real(DP), intent(out) :: cell_val(:)
    ! -- local
    integer(I4) :: i, j, k, mpi_ncalc, out_num
    !-------------------------------------------------------------------------------------------
    mpi_ncalc = ncalc + neib_ncalc ; out_num = size(cell_val(:))
    !$omp parallel do private(i)
    do i = 1, ncalc
      tg_flag(i) = 0
    end do
    !$omp end parallel do

    do i = 1, tgn
      if (tg_val(i) /= SNOVAL) then
        do k = 1, st_clas%totn
          if (tg_name(i) == st_clas%name(k)) then
            !$omp parallel do private(j)
            do j = 1, out_num
              if (st_conn%clas_flag(j,k) == 1 .and. j > mpi_ncalc) then
                cell_val(j-mpi_ncalc) = tg_val(i)
                tg_flag(j-mpi_ncalc) = 1
              end if
            end do
            !$omp end parallel do
          end if
        end do
      end if
    end do

    call count_flag(tg_flag, tg_num)

  end subroutine set_clas2seal

  subroutine set_point2seal(tgn, p_i, p_j, p_k, tg_val, tg_flag, tg_num, cell_val)
  !*********************************************************************************************
  ! set_point2seal -- Set seal value from point
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: tgn
    integer(I4), intent(in) :: p_i(:), p_j(:), p_k(:)
    real(DP), intent(in) :: tg_val(:)
    integer(I4), intent(out) :: tg_flag(:)
    integer(I4), intent(out) :: tg_num
    real(DP), intent(out) :: cell_val(:)
    ! -- local
    integer(I4) :: i, c_num, ii, jj, kk, mpi_ncalc, cnum
    integer(I4) :: gridx, gridy, gridz
    integer(I4) :: pi, pj, pk, ist, ien, jst, jen, kst, ken, l_ijk
    !-------------------------------------------------------------------------------------------
    mpi_ncalc = ncalc + neib_ncalc ; cnum = size(cell_val(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz
    !$omp parallel do private(i)
    do i = 1, ncalc
      tg_flag(i) = 0
    end do
    !$omp end parallel do
    do i = 1, tgn
      if (tg_val(i) /= SNOVAL) then
        pi = p_i(i) ; pj = p_j(i) ; pk = p_k(i)
        if (pi == -1 .and. pj == -1 .and. pk == -1) then !all cells
          ist = 1 ; ien = gridx ; jst = 1 ; jen = gridy ; kst = 1 ; ken = gridz
        else if (pi == -1 .and. pj == -1) then !i,j cells
          ist = 1 ; ien = gridx ; jst = 1 ; jen = gridy ; kst = pk ; ken = pk
        else if (pi == -1 .and. pk == -1) then !i,k cells
          ist = 1 ; ien = gridx ; jst = pj ; jen = pj ; kst = 1 ; ken = gridz
        else if (pj == -1 .and. pk == -1) then !j,k cells
          ist = pi ; ien = pi ; jst = 1 ; jen = gridy ; kst = 1 ; ken = gridz
        else if (pi == -1) then !only i cell
          ist = 1 ; ien = gridx ; jst = pj ; jen = pj ; kst = pk ; ken = pk
        else if (pj == -1) then !only j cell
          ist = pi ; ien = pi ; jst = 1 ; jen = gridy ; kst = pk ; ken = pk
        else if (pk == -1) then !only k cell
          ist = pi ; ien = pi ; jst = pj ; jen = pj ; kst = 1 ; ken = gridz
        else !others
          ist = pi ; ien = pi ; jst = pj ; jen = pj ; kst = pk ; ken = pk
        end if

        do ii = ist, ien
          do jj = jst, jen
            do kk = kst, ken
              c_num = gridx*(gridy*(kk-1) + (jj-1)) + ii
              l_ijk = 0 ; l_ijk = gmap_get(st_conn%glo2loc_map, c_num)
              if (l_ijk > mpi_ncalc .and. l_ijk <= cnum) then
                cell_val(l_ijk-mpi_ncalc) = tg_val(i)
                tg_flag(l_ijk-mpi_ncalc) = 1
              end if
            end do
          end do
        end do
      end if
    end do

    call count_flag(tg_flag, tg_num)

  end subroutine set_point2seal

  subroutine set_point2surf(tgn, p_i, p_j, tg_val, tg_flag, tg_num, cell_val)
  !*********************************************************************************************
  ! set_point2surf -- Set surface value from point
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: surf_map
    ! -- inout
    integer(I4), intent(in) :: tgn
    integer(I4), intent(in) :: p_i(:), p_j(:)
    real(DP), intent(in) :: tg_val(:)
    integer(I4), intent(out) :: tg_flag(:)
    integer(I4), intent(out) :: tg_num
    real(DP), intent(out) :: cell_val(:)
    ! -- local
    integer(I4) :: i, s_num, ii, jj
    integer(I4) :: gridx, gridy
    integer(I4) :: pi, pj, ist, ien, jst, jen, l_ij
    !-------------------------------------------------------------------------------------------
    gridx = st_grid%nx ; gridy = st_grid%ny
    !$omp parallel do private(i)
    do i = 1, ncals
      tg_flag(i) = 0
    end do
    !$omp end parallel do
    do i = 1, tgn
      pi = p_i(i) ; pj = p_j(i)
      if (pi == -1 .and. pj == -1) then !all i,j cells
        ist = 1 ; ien = gridx ; jst = 1 ; jen = gridy
      else if (pi == -1) then !only i cell
        ist = 1 ; ien = gridx ; jst = pj ; jen = pj
      else if (pj == -1) then !only j cell
        ist = pi ; ien = pi ; jst = 1 ; jen = gridy
      else !others
        ist = pi ; ien = pi ; jst = pj ; jen = pj
      end if

      do ii = ist, ien
        do jj = jst, jen
          s_num = gridx*(jj-1) + ii
          l_ij = 0 ; l_ij = gmap_get(surf_map, s_num)
          if (l_ij > 0 .and. l_ij <= ncals) then
            cell_val(l_ij) = tg_val(i)
            tg_flag(l_ij) = 1
          end if
        end do
      end do

    end do

    call count_flag(tg_flag, tg_num)

  end subroutine set_point2surf

  subroutine set_bound2calc(bound_num, c_flag, cell_val, bound2calc, b_val)
  !*********************************************************************************************
  ! set_bound2calc -- Set boundary value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: bound_num
    integer(I4), intent(in) :: c_flag(:)
    real(DP), intent(in) :: cell_val(:)
    integer(I4), intent(out) :: bound2calc(:)
    real(DP), intent(out) :: b_val(:)
    ! -- local
    integer(I4) :: i, bc
    !-------------------------------------------------------------------------------------------
    bc = 0
    do i = 1, bound_num
      if (c_flag(i) == 1) then
        bc = bc + 1
        bound2calc(bc) = i
        b_val(bc) = cell_val(i)
      end if
    end do

  end subroutine set_bound2calc

  subroutine set_mass2calc(mass_num, c_flag, cell_val, mass2calc, mass_val)
  !*********************************************************************************************
  ! set_mass2calc -- Set massbalance value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: mass_num
    integer(I4), intent(in) :: c_flag(:), cell_val(:)
    integer(I4), intent(out) :: mass2calc(:), mass_val(:)
    ! -- local
    integer(I4) :: i, bc
    !-------------------------------------------------------------------------------------------
    bc = 0
    do i = 1, mass_num
      if (c_flag(i) == 1) then
        bc = bc + 1
        mass2calc(bc) = i
        mass_val(bc) = cell_val(i)
      end if
    end do

  end subroutine set_mass2calc

  subroutine set_2dfile2seal(fnum, ftype, int_ft, rsnum, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2dfile2seal -- Set sea level value from 2d file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_set, only: seal_2d_glo
#endif
    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, rsnum
    real(DP), intent(in) :: no_val
    real(DP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
#ifdef MPI_MSG
    integer(I4) :: k, s
    real(SP), allocatable :: array_seas(:)
#else
    integer(I4) :: dummy
    real(SP), allocatable :: bin_flat(:)
    real(SP), allocatable :: bin_read(:,:)
#endif
    real(DP), allocatable :: array_flat(:)
    real(DP), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridxyz))
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel
        !$omp do private(i)
        do i = 1, gridxyz
          array_flat(i) = no_val
        end do
        !$omp end do
        !$omp do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end do
        !$omp end parallel
        call read_2dtxt(fnum, gridx, gridy, array_read)
        call flat_2dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      allocate(array_seas(rsnum), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, rsnum
        array_seas(i) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_mpi_file(ftype, int_ft, fnum, rsnum, array_seas)
      !$omp parallel do private(i, j, k, s)
      do i = 1, rsnum
        s = 0 ; s = seal_2d_glo(i)
        if (s /= 0) then
          do j = 1, gridz
            k = gridx*gridy*(j-1) + s
            array_flat(k) = array_seas(i)
          end do
        end if
      end do
      !$omp end parallel do
      deallocate(array_seas)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#else
      dummy = rsnum
      allocate(bin_read(gridx,gridy), bin_flat(gridxyz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        bin_flat(i) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        bin_read(:,j) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, real(no_val, kind=SP), bin_read)
      call flat_2dto3d(gridx, gridy, gridz, bin_read, bin_flat)
      array_flat(:) = bin_flat(:)
      deallocate(bin_read, bin_flat)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real8(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2dfile2seal

  subroutine set_3dfile2seal(fnum, ftype, int_ft, rcnum, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_3dfile2seal -- Set sea level from 3d file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_set, only: seal_3d_glo
#endif
    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, rcnum
    real(DP), intent(in) :: no_val
    real(DP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
#ifdef MPI_MSG
    integer(I4) :: c
    real(SP), allocatable :: array_seac(:)
#else
    integer(I4) :: dummy
    real(SP), allocatable :: bin_flat(:)
    real(SP), allocatable :: bin_read(:,:,:)
#endif
    real(DP), allocatable :: array_flat(:)
    real(DP), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(5) .or. int_ft == in_type(5)) then
      allocate(array_flat(gridxyz))
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy,gridz))
        !$omp parallel
        !$omp do private(i)
        do i = 1, gridxyz
          array_flat(i) = no_val
        end do
        !$omp end do
        !$omp do private(k)
        do k = 1, gridz
          array_read(:,:,k) = no_val
        end do
        !$omp end do
        !$omp end parallel
        call read_3dtxt(fnum, gridx, gridy, gridz, array_read)
        call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(6) .or. int_ft == in_type(6)) then
#ifdef MPI_MSG
      allocate(array_seac(rcnum), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, rcnum
        array_seac(i) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_mpi_file(ftype, int_ft, fnum, rcnum, array_seac)
      !$omp parallel do private(i, c)
      do i = 1, rcnum
        c = 0 ; c = seal_3d_glo(i)
        if (c /= 0) then
          array_flat(c) = array_seac(i)
        end if
      end do
      !$omp end parallel do
      deallocate(array_seac)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#else
      dummy = rcnum
      allocate(bin_read(gridx,gridy,gridz), bin_flat(gridxyz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        bin_flat(i) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp do private(k)
      do k = 1, gridz
        bin_read(:,:,k) = real(no_val, kind=SP)
      end do
      !$omp end do
      !$omp end parallel
      call read_3dbin(fnum, gridx, gridy, gridz, real(no_val, kind=SP), bin_read)
      call flat_3dto3d(gridx, gridy, gridz, bin_read, bin_flat)
      array_flat(:) = bin_flat(:)
      deallocate(bin_read, bin_flat)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real8(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_3dfile2seal

  subroutine set_2di4_cals(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2di4_cals -- Set surface calculation value from 2d array integer file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
#endif
    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, no_val
    integer(I4), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, snum
    integer(I4) :: gridx, gridy
    integer(I4), allocatable :: array_flat(:)
    integer(I4), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    snum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridx*gridy))
      !$omp parallel do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        array_flat(:) = reshape(array_read(:,:), shape(array_flat))
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xy value (xyval)
        call scatter_xyval(snum, st_conn%loc2glo_ij, array_flat, val_out)
#else
      call set_calci4(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      allocate(array_flat(snum))
      !$omp parallel do private(i)
      do i = 1, snum
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      call read_mpi_file(ftype, int_ft, fnum, snum, array_flat)
      !$omp parallel do private(i)
      do i = 1, snum
        val_out(i) = array_flat(i)
      end do
      !$omp end parallel do
#else
      allocate(array_read(gridx,gridy), array_flat(gridx*gridy))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      array_flat(:) = reshape(array_read(:,:), shape(array_flat))
      deallocate(array_read)
      call set_calci4(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_int(snum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2di4_cals

  subroutine set_2dr4_cals(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2dr4_cals -- Set surface calculation value from 2d real4 array file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
#endif
    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft
    real(SP), intent(in) :: no_val
    real(SP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, snum
    integer(I4) :: gridx, gridy
    real(SP), allocatable :: array_flat(:)
    real(SP), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    snum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridx*gridy))
      !$omp parallel do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        call flat_2dto2d(gridx, gridy, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xy value (xyval)
        call scatter_xyval(snum, st_conn%loc2glo_ij, array_flat, val_out)
#else
      call set_calcr4(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      allocate(array_flat(snum))
      !$omp parallel do private(i)
      do i = 1, snum
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      call read_mpi_file(ftype, int_ft, fnum, snum, array_flat)
      !$omp parallel do private(i)
      do i = 1, snum
        val_out(i) = array_flat(i)
      end do
      !$omp end parallel do
#else
      allocate(array_read(gridx,gridy), array_flat(gridx*gridy))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      call flat_2dto2d(gridx, gridy, array_read, array_flat)
      deallocate(array_read)
      call set_calcr4(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real4(snum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2dr4_cals

  subroutine set_2dr8_cals(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2dr8_cals -- Set surface calculation value from 2d real8 array file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
#endif
    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft
    real(DP), intent(in) :: no_val
    real(DP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, snum
    integer(I4) :: gridx, gridy
    real(DP), allocatable :: array_flat(:)
    real(DP), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    snum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridx*gridy))
      !$omp parallel do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        call flat_2dto2d(gridx, gridy, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter real xy value (rxyval)
        call scatter_xyval(snum, st_conn%loc2glo_ij, array_flat, val_out)
#else
      call set_calcr8(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      allocate(array_flat(snum))
      !$omp parallel do private(i)
      do i = 1, snum
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      call read_mpi_file(ftype, int_ft, fnum, snum, array_flat)
      !$omp parallel do private(i)
      do i = 1, snum
        val_out(i) = array_flat(i)
      end do
      !$omp end parallel do
#else
      allocate(array_read(gridx,gridy), array_flat(gridx*gridy))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridx*gridy
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      call flat_2dto2d(gridx, gridy, array_read, array_flat)
      deallocate(array_read)
      call set_calcr8(snum, st_conn%loc2glo_ij, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real8(snum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2dr8_cals

  subroutine set_2di4_calc(fnum, ftype, int_ft, snum, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2di4_calc -- Set calculation value from 2d integer file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, snum, no_val
    integer(I4), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    integer(I4), allocatable :: array_flat(:)
    integer(I4), allocatable :: array_read(:,:)
    integer(I4) :: dummy
#ifdef MPI_MSG
    integer(I4) :: col_num
    integer(I4), allocatable :: col_glo(:), calc_col(:), col_val(:)
#endif
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        !$omp parallel do private(j, k)
        do k = 1, gridz
          j = gridx*gridy*(k-1) + 1
          array_flat(j:j+gridx*gridy-1) = reshape(array_read(:,:), [gridx*gridy])
        end do
        !$omp end parallel do
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calci4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      dummy = snum
      ! -- Get calculation column (calc_col)
        call get_calc_col(cnum, col_num, col_glo, calc_col)
      allocate(col_val(col_num))
      !$omp parallel do private(i)
      do i = 1, col_num
        col_val(i) = no_val
      end do
      !$omp end parallel do
      ! -- Read distributed file (dist_file)
        call read_dist_file(ftype, int_ft, fnum, col_num, gridx*gridy, col_glo, col_val)
      call set_calci4(cnum, calc_col, no_val, col_val, val_out)
      deallocate(col_glo, calc_col, col_val)
#else
      dummy = snum
      allocate(array_read(gridx,gridy), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      !$omp parallel do private(j, k)
      do k = 1, gridz
        j = gridx*gridy*(k-1) + 1
        array_flat(j:j+gridx*gridy-1) = reshape(array_read(:,:), [gridx*gridy])
      end do
      !$omp end parallel do
      deallocate(array_read)
      call set_calci4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_int(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2di4_calc

  subroutine set_2dr4_calc(fnum, ftype, int_ft, snum, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2dr4_calc -- Set calculation value from 2d real4 file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, snum
    real(SP), intent(in) :: no_val
    real(SP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    real(SP), allocatable :: array_flat(:)
    real(SP), allocatable :: array_read(:,:)
    integer(I4) :: dummy
#ifdef MPI_MSG
    integer(I4) :: col_num
    integer(I4), allocatable :: col_glo(:), calc_col(:)
    real(SP), allocatable :: col_val(:)
#endif
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        call flat_2dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      dummy = snum
      ! -- Get calculation column (calc_col)
        call get_calc_col(cnum, col_num, col_glo, calc_col)
      allocate(col_val(col_num))
      !$omp parallel do private(i)
      do i = 1, col_num
        col_val(i) = no_val
      end do
      !$omp end parallel do
      ! -- Read distributed file (dist_file)
        call read_dist_file(ftype, int_ft, fnum, col_num, gridx*gridy, col_glo, col_val)
      call set_calcr4(cnum, calc_col, no_val, col_val, val_out)
      deallocate(col_glo, calc_col, col_val)
#else
      dummy = snum
      allocate(array_read(gridx,gridy), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      call flat_2dto3d(gridx, gridy, gridz, array_read, array_flat)
      deallocate(array_read)
      call set_calcr4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real4(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2dr4_calc

  subroutine set_2dr8_calc(fnum, ftype, int_ft, snum, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_2dr8_calc -- Set calculation value from 2d real8 file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, snum
    real(DP), intent(in) :: no_val
    real(DP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, j, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    real(DP), allocatable :: array_flat(:)
    real(DP), allocatable :: array_read(:,:)
    integer(I4) :: dummy
#ifdef MPI_MSG
    integer(I4) :: col_num
    integer(I4), allocatable :: col_glo(:), calc_col(:)
    real(DP), allocatable :: col_val(:)
#endif
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(3) .or. int_ft == in_type(3)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy))
        !$omp parallel do private(j)
        do j = 1, gridy
          array_read(:,j) = no_val
        end do
        !$omp end parallel do
        call read_2dtxt(fnum, gridx, gridy, array_read)
        call flat_2dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(4) .or. int_ft == in_type(4)) then
#ifdef MPI_MSG
      dummy = snum
      ! -- Get calculation column (calc_col)
        call get_calc_col(cnum, col_num, col_glo, calc_col)
      allocate(col_val(col_num))
      !$omp parallel do private(i)
      do i = 1, col_num
        col_val(i) = no_val
      end do
      !$omp end parallel do
      ! -- Read distributed file (dist_file)
        call read_dist_file(ftype, int_ft, fnum, col_num, gridx*gridy, col_glo, col_val)
      call set_calcr8(cnum, calc_col, no_val, col_val, val_out)
      deallocate(col_glo, calc_col, col_val)
#else
      dummy = snum
      allocate(array_read(gridx,gridy), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, gridy
        array_read(:,j) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_2dbin(fnum, gridx, gridy, no_val, array_read)
      call flat_2dto3d(gridx, gridy, gridz, array_read, array_flat)
      deallocate(array_read)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real8(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_2dr8_calc

  subroutine set_3di4_calc(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_3di4_calc -- Set calculation value from 3d integer file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft, no_val
    integer(I4), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    integer(I4), allocatable :: array_flat(:)
    integer(I4), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(5) .or. int_ft == in_type(5)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy,gridz))
        !$omp parallel do private(k)
        do k = 1, gridz
          array_read(:,:,k) = no_val
        end do
        !$omp end parallel do
        call read_3dtxt(fnum, gridx, gridy, gridz, array_read)
        array_flat(:) = reshape(array_read(:,:,:), shape(array_flat))
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calci4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(6) .or. int_ft == in_type(6)) then
#ifdef MPI_MSG
      call read_mpi_file(ftype, int_ft, fnum, cnum, val_out)
#else
      allocate(array_read(gridx,gridy,gridz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(k)
      do k = 1, gridz
        array_read(:,:,k) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_3dbin(fnum, gridx, gridy, gridz, no_val, array_read)
      array_flat(:) = reshape(array_read(:,:,:), shape(array_flat))
      deallocate(array_read)
      call set_calci4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_int(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_3di4_calc

  subroutine set_3dr4_calc(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_3dr4_calc -- Set calculation value from 3d real4 file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft
    real(SP), intent(in) :: no_val
    real(SP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    real(SP), allocatable :: array_flat(:)
    real(SP), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(5) .or. int_ft == in_type(5)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy,gridz))
        !$omp parallel do private(k)
        do k = 1, gridz
          array_read(:,:,k) = no_val
        end do
        !$omp end parallel do
        call read_3dtxt(fnum, gridx, gridy, gridz, array_read)
        call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(6) .or. int_ft == in_type(6)) then
#ifdef MPI_MSG
      call read_mpi_file(ftype, int_ft, fnum, cnum, val_out)
#else
      allocate(array_read(gridx,gridy,gridz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(k)
      do k = 1, gridz
        array_read(:,:,k) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_3dbin(fnum, gridx, gridy, gridz, no_val, array_read)
      call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
      deallocate(array_read)
      call set_calcr4(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real4(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_3dr4_calc

  subroutine set_3dr8_calc(fnum, ftype, int_ft, no_val, val_out, tg_flag, tg_num)
  !*********************************************************************************************
  ! set_3dr8_calc -- Set calculation value from 3d real8 file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum, ftype, int_ft
    real(DP), intent(in) :: no_val
    real(DP), intent(inout) :: val_out(:)
    integer(I4), intent(out), optional :: tg_flag(:)
    integer(I4), intent(out), optional :: tg_num
    ! -- local
    integer(I4) :: i, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    real(DP), allocatable :: array_flat(:)
    real(DP), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(val_out(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    if (ftype == in_type(5) .or. int_ft == in_type(5)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy,gridz))
        !$omp parallel do private(k)
        do k = 1, gridz
          array_read(:,:,k) = no_val
        end do
        !$omp end parallel do
        call read_3dtxt(fnum, gridx, gridy, gridz, array_read)
        call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif

    else if (ftype == in_type(6) .or. int_ft == in_type(6)) then
#ifdef MPI_MSG
      ! -- Read distributed file (dist_file)
        call read_dist_file(ftype, int_ft, fnum, cnum, gridxyz, st_conn%loc2glo_ijk, val_out)
#else
      allocate(array_read(gridx,gridy,gridz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = no_val
      end do
      !$omp end do
      !$omp do private(k)
      do k = 1, gridz
        array_read(:,:,k) = no_val
      end do
      !$omp end do
      !$omp end parallel
      call read_3dbin(fnum, gridx, gridy, gridz, no_val, array_read)
      call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
      deallocate(array_read)
      call set_calcr8(cnum, st_conn%loc2glo_ijk, no_val, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    if (present(tg_flag)) then
      call set_calc_flag_real8(cnum, no_val, val_out, tg_flag)
    end if

    if (present(tg_num)) then
      call count_flag(tg_flag, tg_num)
    end if

  end subroutine set_3dr8_calc

  subroutine set_point2well(mw_fnum, mw_totn)
  !*********************************************************************************************
  ! set_point2well -- Set well from point file
  !*********************************************************************************************
    ! -- modules
    use read_module, only: read_wpointf
#ifdef MPI_MSG
    use mpi_set, only: bcast_wellpoint
#endif
    ! -- inout
    integer(I4), intent(in) :: mw_fnum
    integer(I4), intent(out) :: mw_totn
    ! -- local
    integer(I4) :: i, k, c_num, s_num, rwn, locwn, cwn, l_num
    integer(I4), allocatable :: rw_id(:), rw_i(:), rw_j(:), rw_ks(:), rw_ke(:), rw_cell(:)
    integer(I4), allocatable :: w_id(:), w_ij(:), w_ks(:), w_ke(:)
    real(SP), allocatable :: rw_val(:), w_val(:)
#ifdef MPI_MSG
    integer(I4), allocatable :: sum_cell(:)
#endif
    !-------------------------------------------------------------------------------------------
    rwn = st_well%totn
    allocate(rw_id(rwn), rw_i(rwn), rw_j(rwn), rw_ks(rwn), rw_ke(rwn))
    allocate(rw_cell(rwn), rw_val(rwn))
    !$omp parallel do private(i)
    do i = 1, rwn
      rw_id(i) = 0 ; rw_i(i) = 0 ; rw_j(i) = 0 ; rw_ks(i) = 0 ; rw_ke(i) = 0 ; rw_cell(i) = 0
      rw_val(i) = SZERO
    end do
    !$omp end parallel do

    if (st_mpi%rank == 0) then
      call read_wpointf(mw_fnum, rwn, rw_id, rw_i, rw_j, rw_ks, rw_ke, rw_val)
    end if

#ifdef MPI_MSG
    call bcast_wellpoint(rwn, rw_id, rw_i, rw_j, rw_ks, rw_ke, rw_val)
#endif

    locwn = rwn
    allocate(w_id(locwn), w_ij(locwn), w_ks(locwn), w_ke(locwn))
    allocate(w_val(locwn))
    !$omp parallel do private(i)
    do i = 1, locwn
      w_id(i) = 0 ; w_ij(i) = 0 ; w_ks(i) = 0 ; w_ke(i) = 0 ; w_val(i) = SZERO
    end do
    !$omp end parallel do

    cwn = 0
    do i = 1, locwn
      s_num = st_grid%nx*(rw_j(i)-1) + rw_i(i)
      do k = rw_ks(i), rw_ke(i)
        c_num = st_grid%nx*st_grid%ny*(k-1) + s_num
        l_num = gmap_get(st_conn%glo2loc_map, c_num)
        if (l_num /= 0 .and. l_num <= ncalc) then
          cwn = cwn + 1 ; w_id(cwn) = rw_id(i) ; w_ij(cwn) = s_num
          w_ks(cwn) = rw_ks(i) ; w_ke(cwn) = rw_ke(i) ; w_val(cwn) = rw_val(i)
          rw_cell(i) = 1
          exit
        end if
      end do
    end do

#ifdef MPI_MSG
    allocate(sum_cell(rwn))
    ! -- Sum value for MPI (val)
      call mpisum_val(rw_cell, "well with calculated cell", sum_cell)
    rw_cell(:) = sum_cell(:)
    deallocate(sum_cell)
#endif

    ! only rank 0 has the number, set_well2index sums it over the ranks
    nocell_wnum = 0
    if (st_mpi%rank == 0) then
      do i = 1, rwn
        if (rw_cell(i) == 0) then
          nocell_wnum = nocell_wnum + 1
          if (nocell_wnum == 1) then
            write(nocell_wpos,'(5(a,i0))') "well ", rw_id(i), " at x = ", rw_i(i), ", y = ",&
                                           rw_j(i), ", layers ", rw_ks(i), " to ", rw_ke(i)
          end if
        end if
      end do
    end if

    deallocate(rw_id, rw_i, rw_j, rw_ks, rw_ke, rw_cell, rw_val)

    if (allocated(well_nflag)) then
      deallocate(well_nflag, st_well%ij, st_well%ks, st_well%ke)
    end if
    allocate(well_nflag(cwn), st_well%ij(cwn), st_well%ks(cwn), st_well%ke(cwn))
    allocate(st_well%value(cwn))
    !$omp parallel do private(i)
    do i = 1, cwn
      well_nflag(i) = w_id(i) ; st_well%ij(i) = w_ij(i) ; st_well%ks(i) = w_ks(i)
      st_well%ke(i) = w_ke(i) ; st_well%value(i) = w_val(i)
    end do
    !$omp end parallel do
    mw_totn = cwn
    deallocate(w_id, w_ij, w_ks, w_ke, w_val)

  end subroutine set_point2well

  subroutine set_2dwell(wfnum, wf_ftype, wf_int_ft, ws_ftype, we_ftype, mw_totn)
  !*********************************************************************************************
  ! set_2dwell -- Set well from 2d file
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_step_flag, st_weks, st_weke
    ! -- inout
    integer(I4), intent(in) :: wfnum, wf_ftype, wf_int_ft, ws_ftype, we_ftype
    integer(I4), intent(inout) :: mw_totn
    ! -- local
    integer(I4) :: i, w
    integer(I4), allocatable :: w_ij(:), cals2well(:)
    integer(I4), allocatable, save :: w_ks(:), w_ke(:)
    real(SP), allocatable, save :: w_val(:)
    !-------------------------------------------------------------------------------------------
    if (.not. allocated(w_val)) then
      allocate(w_ks(ncals), w_ke(ncals), w_val(ncals))
    end if

    if (st_step_flag%well == 1) then
      !$omp parallel do private(i)
      do i = 1, ncals
        w_val(i) = SZERO
      end do
      !$omp end parallel do
      call set_2dfile2cals(wfnum, wf_ftype, wf_int_ft, SZERO, w_val)
    end if

    if (st_step_flag%weks == 1) then
      ! -- Set well layer (well_layer)
        call set_well_layer(ws_ftype, st_weks, w_ks)
    end if
    if (st_step_flag%weke == 1) then
      ! -- Set well layer (well_layer)
        call set_well_layer(we_ftype, st_weke, w_ke)
    end if

    allocate(w_ij(ncals), cals2well(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      w_ij(i) = 0 ; cals2well(i) = 0
    end do
    !$omp end parallel do

    mw_totn = 0 ; nocell_wnum = 0
    call set_cals2well(w_ks, w_ke, mw_totn, cals2well, w_ij)

    if (allocated(well_nflag)) then
      deallocate(well_nflag, st_well%ij, st_well%ks, st_well%ke)
    end if
    allocate(well_nflag(mw_totn), st_well%ij(mw_totn))
    allocate(st_well%ks(mw_totn), st_well%ke(mw_totn))
    allocate(st_well%value(mw_totn))
    !$omp parallel
    !$omp do private(i)
    do i = 1, mw_totn
      well_nflag(i) = 0 ; st_well%ij(i) = 0 ; st_well%ks(i) = 0 ; st_well%ke(i) = 0
      st_well%value(i) = SZERO
    end do
    !$omp end do

    !$omp do private(i, w)
    do i = 1, ncals
      w = cals2well(i)
      if (w /= 0) then
        st_well%ij(w) = w_ij(i) ; st_well%ks(w) = w_ks(i) ; st_well%ke(w) = w_ke(i)
        st_well%value(w) = w_val(i) ; well_nflag(w) = w_ij(i)
      end if
    end do
    !$omp end do
    !$omp end parallel

    deallocate(w_ij, cals2well)

  end subroutine set_2dwell

  subroutine set_well_layer(lay_ftype, st_wlay, w_lay)
  !*********************************************************************************************
  ! set_well_layer -- Set well layer from 2d file
  !*********************************************************************************************
    ! -- modules
    use types_module, only: well_set
#ifdef MPI_MSG
    use mpi_read, only: close_mpi_file
#endif
    ! -- inout
    integer(I4), intent(in) :: lay_ftype
    type(well_set), intent(inout) :: st_wlay
    integer(I4), intent(out) :: w_lay(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, ncals
      w_lay(i) = 0
    end do
    !$omp end parallel do

    if (st_wlay%multi /= SINFI) then
      call set_2dfile2cals(st_wlay%fnum, lay_ftype, lay_ftype, 0, w_lay)
      return
    end if

    call set_2dfile2cals(st_wlay%fnum, lay_ftype, 0, 0, w_lay)
    if (lay_ftype == in_type(3) .and. st_mpi%rank == 0) then
      call close_file(st_wlay%fnum)
    else if (lay_ftype == in_type(4)) then
#ifdef MPI_MSG
      call close_mpi_file(st_wlay%fnum)
#else
      call close_file(st_wlay%fnum)
#endif
    end if

  end subroutine set_well_layer

  subroutine set_cals2well(wks, wke, wnum, s2w, wij)
  !*********************************************************************************************
  ! set_cals2well -- Set relationship between cals and well
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: wks(:), wke(:)
    integer(I4), intent(inout) :: wnum
    integer(I4), intent(inout) :: s2w(:)
    integer(I4), intent(out) :: wij(:)
    ! -- local
    integer(I4) :: i, xn, yn
    character(CHALEN) :: str_pos
    !-------------------------------------------------------------------------------------------
    do i = 1, ncals
      if (wks(i) > 0 .and. wke(i) > 0) then
        if (wks(i) > wke(i) .or. wke(i) > st_grid%nz) then
          call get_cals_grid(i, xn, yn)
          write(str_pos,'(2(a,i0),2(a,i0))') "x = ", xn, ", y = ", yn, " has wrong layers: ",&
                                             wks(i), ", ", wke(i)
          call write_err_stop("The well at "//trim(str_pos)//". Check the well start and "//&
                              "end layer files.")
        end if
        wij(i) = st_conn%loc2glo_ij(i)
        if (s2w(i) == 0) then
          wnum = wnum + 1
          s2w(i) = wnum
        end if
      end if
    end do

  end subroutine set_cals2well

  subroutine set_3dfile2well(wfnum, ftype, int_ft, w2c, wnum)
  !*********************************************************************************************
  ! set_3dfile2well -- Set well value from 3d file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: wfnum, ftype, int_ft
    integer(I4), intent(inout) :: w2c(:)
    integer(I4), intent(out) :: wnum
    ! -- local
    integer(I4) :: i, k, cnum
    integer(I4) :: gridx, gridy, gridz, gridxyz
    real(SP), allocatable :: array_flat(:), val_out(:), array_val(:)
    real(SP), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    cnum = size(w2c(:))
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz ; gridxyz = st_grid%nxyz
    allocate(val_out(cnum))
    !$omp parallel do private(i)
    do i = 1, cnum
      val_out(i) = SZERO
    end do
    !$omp end parallel do

    if (ftype == in_type(5) .or. int_ft == in_type(5)) then
      allocate(array_flat(gridxyz))
      !$omp parallel do private(i)
      do i = 1, gridxyz
        array_flat(i) = SZERO
      end do
      !$omp end parallel do
      if (st_mpi%rank == 0) then
        allocate(array_read(gridx,gridy,gridz))
        !$omp parallel do private(k)
        do k = 1, gridz
          array_read(:,:,k) = SZERO
        end do
        !$omp end parallel do
        call read_3dtxt(wfnum, gridx, gridy, gridz, array_read)
        call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
        deallocate(array_read)
      end if
#ifdef MPI_MSG
      ! -- Scatter xyz value (xyzval)
        call scatter_xyzval(cnum, st_conn%loc2glo_ijk, array_flat, val_out)
#else
      call set_calcr4(cnum, st_conn%loc2glo_ijk, SZERO, array_flat, val_out)
#endif

    else if (ftype == in_type(6) .or. int_ft == in_type(6)) then
#ifdef MPI_MSG
      call read_mpi_file(ftype, int_ft, wfnum, cnum, val_out)
#else
      allocate(array_read(gridx,gridy,gridz), array_flat(gridxyz))
      !$omp parallel
      !$omp do private(i)
      do i = 1, gridxyz
        array_flat(i) = SZERO
      end do
      !$omp end do
      !$omp do private(k)
      do k = 1, gridz
        array_read(:,:,k) = SZERO
      end do
      !$omp end do
      !$omp end parallel
      call read_3dbin(wfnum, gridx, gridy, gridz, SZERO, array_read)
      call flat_3dto3d(gridx, gridy, gridz, array_read, array_flat)
      deallocate(array_read)
      call set_calcr4(cnum, st_conn%loc2glo_ijk, SZERO, array_flat, val_out)
#endif
    end if

    if (allocated(array_flat)) then
      deallocate(array_flat)
    end if

    allocate(array_val(cnum))
    !$omp parallel do private(i)
    do i = 1, cnum
      array_val(i) = SZERO
    end do
    !$omp end parallel do

    wnum = 0
    do i = 1, cnum
      if (val_out(i) /= SZERO) then
        wnum = wnum + 1
        w2c(wnum) = i
        array_val(wnum) = val_out(i)
      end if
    end do

    allocate(st_well%value(wnum))
    !$omp parallel do private(i)
    do i = 1, wnum
      st_well%value(i) = array_val(i)
    end do
    !$omp end parallel do

    deallocate(val_out, array_val)

  end subroutine set_3dfile2well

  subroutine read_wellscrn(scrn_path)
  !*********************************************************************************************
  ! read_wellscrn -- Read well screen file
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: open_new_rtxt, write_err_read
    use read_module, only: read_totn_line
    use read_input, only: len_scal_inv, z_base
#ifdef MPI_MSG
    use mpi_utility, only: bcast_val
#endif
    ! -- inout
    character(*), intent(in) :: scrn_path
    ! -- local
    integer(I4) :: i, scrn_fnum, scrn_num, ierr
    character(:), allocatable :: str_id
    !-------------------------------------------------------------------------------------------
    scrn_num = 0
    if (st_mpi%rank == 0) then
      ! -- Open new read text file (new_rtxt)
        call open_new_rtxt(1, 1, scrn_path, "input well screen", scrn_fnum)
      ! -- Read total number line (totn_line)
        call read_totn_line(scrn_fnum, "well screen", scrn_num, ierr)
      if (ierr /= 0) then
        call write_err_read(scrn_fnum)
      end if
    end if
#ifdef MPI_MSG
    ! -- Bcast value (val)
      call bcast_val(scrn_num, "well screen total number")
#endif
    allocate(scrn_id(scrn_num), scrn_top(scrn_num), scrn_bott(scrn_num), scrn_rad(scrn_num))
    allocate(skin_rad(scrn_num), skin_hyd(scrn_num))
    if (st_mpi%rank == 0) then
      do i = 1, scrn_num
        read(unit=scrn_fnum,fmt=*,iostat=ierr) scrn_id(i), scrn_top(i), scrn_bott(i),&
                                               scrn_rad(i), skin_rad(i), skin_hyd(i)
        if (ierr /= 0) then
          call write_err_read(scrn_fnum)
        end if
      end do
      call close_file(scrn_fnum)
    end if
#ifdef MPI_MSG
    ! -- Bcast value (val)
      call bcast_val(scrn_id, "well screen id")
      call bcast_val(scrn_top, "well screen top")
      call bcast_val(scrn_bott, "well screen bottom")
      call bcast_val(scrn_rad, "well radius")
      call bcast_val(skin_rad, "well skin radius")
      call bcast_val(skin_hyd, "well skin conductivity")
#endif

    call gmap_init(scrn_map, scrn_num)
    do i = 1, scrn_num
      allocate(character(get_ilen(scrn_id(i))) :: str_id)
      call conv_i2s(scrn_id(i), str_id)
      if (st_mpi%rank == 0) then
        if (scrn_id(i) <= 0) then
          call write_err_stop("Input a positive well number in well screen file.")
        else if (gmap_get(scrn_map, scrn_id(i)) /= 0) then
          call write_err_stop("The well number "//str_id//" appears twice in well screen file.")
        else if (.not. scrn_top(i) > scrn_bott(i)) then
          call write_err_stop("The screen top is not above the bottom for well "//str_id//".")
        else if (.not. scrn_rad(i) > DZERO .or. .not. skin_rad(i) >= scrn_rad(i)) then
          call write_err_stop("The well radius or the skin radius is wrong for well "//&
                              str_id//".")
        else if (.not. skin_hyd(i) > DZERO) then
          call write_err_stop("The skin conductivity is not positive for well "//str_id//".")
        end if
      end if
      call gmap_put(scrn_map, scrn_id(i), i)
      scrn_top(i) = (scrn_top(i)-z_base)*len_scal_inv
      scrn_bott(i) = (scrn_bott(i)-z_base)*len_scal_inv
      scrn_rad(i) = scrn_rad(i)*len_scal_inv ; skin_rad(i) = skin_rad(i)*len_scal_inv
      skin_hyd(i) = skin_hyd(i)*len_scal_inv
      deallocate(str_id)
    end do

  end subroutine read_wellscrn

  subroutine set_well2index(wnum)
  !*********************************************************************************************
  ! set_well2index -- Set well index
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: check_col_part
    ! -- inout
    integer(I4), intent(in) :: wnum
    ! -- local
    integer(I4) :: i, k, s, index_count, c_num, l_num, miss_num, low_ij
    integer(I4), allocatable :: temp_wconn(:)
    logical :: open_flag
#ifdef MPI_MSG
    integer(I4) :: sum_miss, min_ij
#endif
    !-------------------------------------------------------------------------------------------
    ! -- Check the column partition (col_part)
      call check_col_part()

    allocate(temp_wconn(st_grid%nz*wnum), st_bcnd%well_index(0:wnum))
    st_bcnd%well_index(0) = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, st_grid%nz*wnum
      temp_wconn(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, wnum
      st_bcnd%well_index(i) = 0
    end do
    !$omp end do
    !$omp end parallel

    if (allocated(well_scrn)) then
      deallocate(well_scrn)
    end if
    allocate(well_scrn(wnum))
    index_count = 0 ; miss_num = 0 ; low_ij = huge(low_ij)
    do i = 1, wnum
      s = 0 ; open_flag = .false.
      if (allocated(scrn_top)) then
        s = gmap_get(scrn_map, well_nflag(i))
      end if
      do k = st_well%ks(i), st_well%ke(i)
        c_num = st_grid%nx*st_grid%ny*(k-1) + st_well%ij(i)
        l_num = 0 ; l_num = gmap_get(st_conn%glo2loc_map, c_num)
        if (l_num /= 0 .and. l_num <= ncalc .and. s /= 0) then
          open_flag = open_flag .or. is_screen_cell(s, l_num)
        end if
      end do
      if (s /= 0 .and. .not. open_flag) then
        s = 0 ; miss_num = miss_num + 1
      end if
      well_scrn(i) = s
      do k = st_well%ks(i), st_well%ke(i)
        c_num = st_grid%nx*st_grid%ny*(k-1) + st_well%ij(i)
        l_num = 0 ; l_num = gmap_get(st_conn%glo2loc_map, c_num)
        if (l_num /= 0 .and. l_num <= ncalc) then
          if (s /= 0) then
            if (.not. is_screen_cell(s, l_num)) then
              cycle
            end if
          end if
          index_count = index_count + 1
          temp_wconn(index_count) = l_num
        end if
      end do
      st_bcnd%well_index(i) = index_count
      if (index_count == st_bcnd%well_index(i-1)) then
        nocell_wnum = nocell_wnum + 1 ; low_ij = min(low_ij, st_well%ij(i))
      end if
    end do
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(miss_num, "well screen miss number", sum_miss)
      miss_num = sum_miss
      ! -- Sum value for MPI (val)
        call mpisum_val(nocell_wnum, "well without cell number", sum_miss)
      nocell_wnum = sum_miss
      ! -- Minimum value for MPI (val)
        call mpimin_val(low_ij, "well without cell position", min_ij)
      low_ij = min_ij
    end if
#endif
    if (low_ij /= huge(low_ij)) then
      write(nocell_wpos,'(2(a,i0))') "at x = ", mod(low_ij-1, st_grid%nx)+1, ", y = ",&
                                     (low_ij-1)/st_grid%nx+1
    end if
    if (nocell_wnum > nocell_wmax .and. st_mpi%rank == 0) then
      write(log_fnum,'(a,i0,a)') "Warning!! ", nocell_wnum, " well(s) have no calculated "//&
                                 "cell. They are not used. The first is "//&
                                 trim(nocell_wpos)//"."
    end if
    nocell_wmax = max(nocell_wmax, nocell_wnum)
    if (miss_num > scrn_miss .and. st_mpi%rank == 0) then
      write(log_fnum,'(a,i0,a)') "Warning!! The screens of ", miss_num, " well(s) are "//&
                                 "outside their cells. The cell thickness is used for them."
    end if
    scrn_miss = max(scrn_miss, miss_num)

    allocate(st_bcnd%well_conn(max(index_count,1)))
    !$omp parallel do private(i)
    do i = 1, index_count
      st_bcnd%well_conn(i) = temp_wconn(i)
    end do
    !$omp end parallel do

    deallocate(temp_wconn)

  end subroutine set_well2index

  subroutine set_well3d2index(wnum, w2c)
  !*********************************************************************************************
  ! set_well3d2index -- Set well index from 3d well
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: wnum
    integer(I4), intent(in) :: w2c(:)
    ! -- local
    integer(I4) :: i, index_count
    !-------------------------------------------------------------------------------------------
    allocate(st_bcnd%well_conn(wnum), st_bcnd%well_index(0:wnum))
    st_bcnd%well_index(0) = 0
    !$omp parallel do private(i)
    do i = 1, wnum
      st_bcnd%well_conn(i) = 0 ; st_bcnd%well_index(i) = 0
    end do
    !$omp end parallel do

    index_count = 0
    do i = 1, wnum
      index_count = index_count + 1
      st_bcnd%well_conn(index_count) = w2c(i)
      st_bcnd%well_index(i) = index_count
    end do

  end subroutine set_well3d2index

  subroutine set_wellprop(wnum, wtop, wbott)
  !*********************************************************************************************
  ! set_wellprop -- Set well property (top ,bottom)
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: wnum
    real(DP), intent(out) :: wtop(:), wbott(:)
    ! -- local
    integer(I4) :: i, bott_calc, surf_calc
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, surf_calc, bott_calc)
    do i = 1, wnum
      wtop(i) = DZERO ; wbott(i) = DZERO
      if (st_bcnd%well_index(i) > st_bcnd%well_index(i-1)) then
        surf_calc = st_bcnd%well_conn(st_bcnd%well_index(i-1)+1)
        bott_calc = st_bcnd%well_conn(st_bcnd%well_index(i))
        wtop(i) = st_geom%cell_top(surf_calc)
        wbott(i) = st_geom%cell_bot(bott_calc)
      end if
    end do
    !$omp end parallel do

  end subroutine set_wellprop

  subroutine set_connect(cksx, cksy, cksz)
  !*********************************************************************************************
  ! set_connect -- Set connectivity
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: FACE
    use initial_module, only: st_sim, st_out_type
    use set_cell, only: get_calc_grid, seal_cnum
#ifdef MPI_MSG
    use mpi_set, only: senrec_neibval, senrec_faceval
    use set_cell, only: neib_mpi_totn, send_cind, recv_cind, send_citem, recv_citem, neib_num
    use set_cell, only: send2recv
#endif
    ! -- inout
    real(SP), intent(in) :: cksx(:), cksy(:), cksz(:)
    ! -- local
    integer(I4) :: i, j, off_num, seaflag, mpi_send, left_num, right_num, totn_clac
    integer(I4) :: i_num, j_num, k_num, g_num, n_num, w_num, e_num, s_num, u_num, d_num
    integer(I4) :: loc_n, loc_w, loc_e, loc_s, loc_u, loc_d
    integer(I4) :: gridx, gridy, gridz
    real(DP) :: dis1, dis2, dis12, hyd_face, tks, aks
    real(DP), allocatable :: reg_cksx(:), reg_cksy(:), reg_cksz(:)
    real(DP), allocatable :: reg_fare(:,:)
#ifdef MPI_MSG
    integer(I4) :: calc_num
    real(SP), allocatable :: mpi_cksx(:), mpi_cksy(:), mpi_cksz(:)
#endif
    !-------------------------------------------------------------------------------------------
    totn_clac = ncalc + neib_ncalc
    gridx = st_grid%nx ; gridy = st_grid%ny ; gridz = st_grid%nz
    allocate(off_row(totn_clac*FACE), off_index(0:totn_clac), conn_dir(totn_clac*FACE))
    allocate(st_hydr%area_dis(totn_clac*FACE), st_hydr%sat_hydf(totn_clac*FACE))
    allocate(st_hydr%surf_area(ncals), st_hydr%rech_area(ncals))
    allocate(st_hydr%surf_net(ncals), st_hydr%rech_net(ncals))
    allocate(st_hydr%hydf_surf(ncals), st_hydr%abyd_surf(ncals))
    allocate(st_hydr%sea_abyd(seal_cnum*FACE), st_hydr%sea_hydf(seal_cnum*FACE))
    allocate(st_hydr%sea_krpos(seal_cnum*FACE))
    allocate(left_off(totn_clac*FACE), right_off(totn_clac*FACE))
    allocate(st_geom%cell_down(ncalc))
    off_index(0) = 0
    !$omp parallel
    !$omp do private(i)
    do i = 1, totn_clac*FACE
      off_row(i) = 0 ; conn_dir(i) = 0
      st_hydr%area_dis(i) = DZERO ; st_hydr%sat_hydf(i) = DZERO
      left_off(i) = 0 ; right_off(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, totn_clac
      off_index(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      st_hydr%surf_area(i) = DZERO ; st_hydr%rech_area(i) = DZERO
      st_hydr%surf_net(i) = DZERO ; st_hydr%rech_net(i) = DZERO
      st_hydr%hydf_surf(i) = DZERO ; st_hydr%abyd_surf(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncalc
      st_geom%cell_down(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, seal_cnum*FACE
      st_hydr%sea_abyd(i) = DZERO ; st_hydr%sea_hydf(i) = DZERO ; st_hydr%sea_krpos(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    if (st_out_type%velc > 0) then
      allocate(st_hydr%conn_dis(totn_clac*FACE))
      allocate(st_hydr%sea_dis(seal_cnum*FACE), sea_dir(seal_cnum*FACE))
      !$omp parallel
      !$omp do private(i)
      do i = 1, totn_clac*FACE
        st_hydr%conn_dis(i) = DZERO
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, seal_cnum*FACE
        st_hydr%sea_dis(i) = DZERO
        sea_dir(i) = 0
      end do
      !$omp end do
      !$omp end parallel
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      allocate(reg_dis(totn_clac,FACE), reg_fare(totn_clac,FACE))
      !$omp parallel do private(j)
      do j = 1, FACE
        reg_dis(:,j) = DZERO ; reg_fare(:,j) = DZERO
      end do
      !$omp end parallel do
      ! -- Send and Receive face value (faceval)
        call senrec_faceval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                            recv_citem, st_geom%dis2face, reg_dis)
        call senrec_faceval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                            recv_citem, st_geom%face_area, reg_fare)
      !$omp parallel do private(j)
      do j = 1, FACE
        reg_dis(1:ncalc,j) = st_geom%dis2face(1:ncalc,j)
        reg_fare(1:ncalc,j) = st_geom%face_area(1:ncalc,j)
      end do
      !$omp end parallel do

      allocate(reg_cksx(totn_clac), mpi_cksx(totn_clac))
      !$omp parallel do private(i)
      do i = 1, totn_clac
        reg_cksx(i) = DZERO ; mpi_cksx(i) = SZERO
      end do
      !$omp end parallel do
      ! -- Send and Receive neighbor value (neibval)
        call senrec_neibval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                            recv_citem, cksx, mpi_cksx)
      !$omp parallel
      !$omp do private(i)
      do i = 1, ncalc
        reg_cksx(i) = real(cksx(i), kind=DP)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, neib_ncalc
        reg_cksx(ncalc+i) = real(mpi_cksx(ncalc+i), kind=DP)
      end do
      !$omp end do
      !$omp end parallel
      deallocate(mpi_cksx)

      allocate(reg_cksy(totn_clac), mpi_cksy(totn_clac))
      !$omp parallel do private(i)
      do i = 1, totn_clac
        reg_cksy(i) = DZERO ; mpi_cksy(i) = SZERO
      end do
      !$omp end parallel do
      ! -- Send and Receive neighbor value (neibval)
        call senrec_neibval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                            recv_citem, cksy, mpi_cksy)
      !$omp parallel
      !$omp do private(i)
      do i = 1, ncalc
        reg_cksy(i) = real(cksy(i), kind=DP)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, neib_ncalc
        reg_cksy(ncalc+i) = real(mpi_cksy(ncalc+i), kind=DP)
      end do
      !$omp end do
      !$omp end parallel
      deallocate(mpi_cksy)

      allocate(reg_cksz(totn_clac), mpi_cksz(totn_clac))
      !$omp parallel do private(i)
      do i = 1, totn_clac
        reg_cksz(i) = DZERO ; mpi_cksz(i) = SZERO
      end do
      !$omp end parallel do
      ! -- Send and Receive neighbor value (neibval)
        call senrec_neibval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                            recv_citem, cksz, mpi_cksz)
      !$omp parallel
      !$omp do private(i)
      do i = 1, ncalc
        reg_cksz(i) = real(cksz(i), kind=DP)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, neib_ncalc
        reg_cksz(ncalc+i) = real(mpi_cksz(ncalc+i), kind=DP)
      end do
      !$omp end do
      !$omp end parallel
      deallocate(mpi_cksz)
    else
      allocate(reg_dis(ncalc,FACE), reg_fare(ncalc,FACE))
      allocate(reg_cksx(ncalc), reg_cksy(ncalc), reg_cksz(ncalc))
      !$omp parallel
      !$omp do private(i)
      do i = 1, ncalc
        reg_cksx(i) = cksx(i) ; reg_cksy(i) = cksy(i) ; reg_cksz(i) = cksz(i)
      end do
      !$omp end do
      !$omp do private(j)
      do j = 1, FACE
        reg_dis(:,j) = st_geom%dis2face(:,j) ; reg_fare(:,j) = st_geom%face_area(:,j)
      end do
      !$omp end do
      !$omp end parallel
      neib_ncalc = 0
    end if
#else
    allocate(reg_dis(ncalc,FACE), reg_fare(ncalc,FACE))
    allocate(reg_cksx(ncalc), reg_cksy(ncalc), reg_cksz(ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      reg_cksx(i) = cksx(i) ; reg_cksy(i) = cksy(i) ; reg_cksz(i) = cksz(i)
    end do
    !$omp end do
    !$omp do private(j)
    do j = 1, FACE
      reg_dis(:,j) = st_geom%dis2face(:,j) ; reg_fare(:,j) = st_geom%face_area(:,j)
    end do
    !$omp end do
    !$omp end parallel
    neib_ncalc = 0
#endif

    allocate(surf_dis(ncals), st_bcnd%sea2cal(seal_cnum*FACE), st_bcnd%sea2sea(seal_cnum*FACE))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncals
      surf_dis(i) = st_geom%dis2face(i,1)
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, seal_cnum*FACE
      st_bcnd%sea2cal(i) = 0 ; st_bcnd%sea2sea(i) = 0
    end do
    !$omp end do
    !$omp end parallel
    deallocate(st_geom%dis2face, st_geom%face_area)

    st_bcnd%seal_num = 0 ; tconn_num = 0 ; mpi_send = 0 ; left_num = 0 ; right_num = 0
    do i = 1, totn_clac
      ! -- Get calculation number from grid number (calc_grid)
        call get_calc_grid(i, i_num, j_num, k_num)
      g_num = st_conn%loc2glo_ijk(i)
      ! up direction
      if (k_num /= 1) then
        u_num = g_num-gridx*gridy ; loc_u = gmap_get(st_conn%glo2loc_map, u_num)
        if (loc_u > 0) then
          off_num = loc_u ; tks = reg_cksz(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(1, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,1)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_top(i)
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 1
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksz(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 1
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(1, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,1)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksz(i) ; aks = reg_cksz(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 1
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(1, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,1)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      else if (i <= ncals) then
        st_hydr%surf_area(i) = reg_fare(i,1)
        st_hydr%rech_area(i) = st_geom%area_r(i)
        st_hydr%surf_net(i) = reg_fare(i,1)
        st_hydr%rech_net(i) = st_geom%area_r(i)
        st_hydr%hydf_surf(i) = reg_cksz(i)
      end if
      ! north direction
      if (j_num /= 1) then
        n_num = g_num-gridx ; loc_n = gmap_get(st_conn%glo2loc_map, n_num)
        if (loc_n > 0) then
          off_num = loc_n ; tks = reg_cksy(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(2, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,2)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            if (st_schm%krpos_type == 1) then
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_cent(i)
            else
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_top(i)
            end if
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 2
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksy(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 2
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(2, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,2)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksy(i) ; aks = reg_cksy(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 2
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(2, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,2)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      end if
      ! west direction
      if (i_num /= 1) then
        w_num = g_num-1 ; loc_w = gmap_get(st_conn%glo2loc_map, w_num)
        if (loc_w > 0) then
          off_num = loc_w ; tks = reg_cksx(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(3, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,3)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            if (st_schm%krpos_type == 1) then
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_cent(i)
            else
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_top(i)
            end if
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 3
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksx(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 3
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(3, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,3)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksx(i) ; aks = reg_cksx(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 3
              left_num = left_num + 1 ; left_off(tconn_num) = left_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(3, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,3)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      end if
      ! east direction
      if (i_num /= gridx) then
        e_num = g_num+1 ; loc_e = gmap_get(st_conn%glo2loc_map, e_num)
        if (loc_e > 0) then
          off_num = loc_e ; tks = reg_cksx(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(4, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,4)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            if (st_schm%krpos_type == 1) then
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_cent(i)
            else
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_top(i)
            end if
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 4
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksx(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 4
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(4, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,4)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksx(i) ; aks = reg_cksx(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 4
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(4, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,4)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      end if
      ! south direction
      if (j_num /= gridy) then
        s_num = g_num+gridx ; loc_s = gmap_get(st_conn%glo2loc_map, s_num)
        if (loc_s > 0) then
          off_num = loc_s ; tks = reg_cksy(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(5, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,5)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            if (st_schm%krpos_type == 1) then
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_cent(i)
            else
              st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_top(i)
            end if
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 5
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksy(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 5
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(5, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,5)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksy(i) ; aks = reg_cksy(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 5
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(5, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,5)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      end if
      ! down direction
      if (k_num /= gridz) then
        d_num = g_num+gridx*gridy ; loc_d = gmap_get(st_conn%glo2loc_map, d_num)
        if (loc_d > 0) then
          off_num = loc_d ; tks = reg_cksz(i)
          if (off_num > totn_clac .and. i <= ncalc) then !sea grid
            seaflag = 1
            st_bcnd%seal_num = st_bcnd%seal_num + 1
            st_bcnd%sea2cal(st_bcnd%seal_num) = i
            st_bcnd%sea2sea(st_bcnd%seal_num) = off_num - totn_clac
            ! -- Set distance between adjacent cell (dis_adj)
              call set_dis_adj(6, seaflag, i, off_num, dis1, dis2, dis12)
            ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
              call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
            st_hydr%sea_abyd(st_bcnd%seal_num) = reg_fare(i,6)/dis12
            st_hydr%sea_hydf(st_bcnd%seal_num) = hyd_face
            st_hydr%sea_krpos(st_bcnd%seal_num) = st_geom%cell_bot(i)
            if (st_out_type%velc > 0) then
              st_hydr%sea_dis(st_bcnd%seal_num) = DONE/dis12 ; sea_dir(st_bcnd%seal_num) = 6
            end if
          else if (0 < off_num .and. off_num <= ncalc) then
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              seaflag = 0 ; aks = reg_cksz(off_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = off_num ; conn_dir(tconn_num) = 6
              if (i <= ncalc) then
                st_geom%cell_down(i) = off_num
              end if
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(6, seaflag, i, off_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,6)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
          else if (i <= ncalc) then !for mpi
#ifdef MPI_MSG
            if (st_conn%calc2reg(i) == st_conn%calc2reg(off_num) .or. st_sim%reg_neib == 1) then
              mpi_send = mpi_send + 1 ; calc_num = recv_citem(send2recv(mpi_send))
              tks = reg_cksz(i) ; aks = reg_cksz(calc_num) ; tconn_num = tconn_num + 1
              off_row(tconn_num) = calc_num ; seaflag = 0 ; conn_dir(tconn_num) = 6
              right_num = right_num + 1 ; right_off(tconn_num) = right_num
              ! -- Set distance between adjacent cell (dis_adj)
                call set_dis_adj(6, seaflag, i, calc_num, dis1, dis2, dis12)
              ! -- Set saturated hydradulic conductivity by harmonic mean (sat_hyd)
                call set_sat_hyd(seaflag, tks, aks, dis1, dis2, hyd_face)
              st_hydr%area_dis(tconn_num) = reg_fare(i,6)/dis12
              st_hydr%sat_hydf(tconn_num) = hyd_face
              if (st_out_type%velc > 0) then
                st_hydr%conn_dis(tconn_num) = DONE/dis12
              end if
            end if
#endif
          end if
        end if
      end if
      off_index(i) = tconn_num
    end do

    off_index(0) = 0

    deallocate(reg_cksx, reg_cksy, reg_cksz)
    deallocate(reg_dis, reg_fare)

  end subroutine set_connect

  subroutine set_wellconn(wnum, wksx, wksy)
  !*********************************************************************************************
  ! set_wellconn -- Set well connectivity
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: SHALF
    ! -- inout
    integer(I4), intent(in) :: wnum
    real(SP), intent(in) :: wksx(:), wksy(:)
    ! -- local
    integer(I4) :: i, j, k, s, bad_scrn, wcell_num
    real(SP) :: cksxy
    real(DP) :: hydk, kyx_rati, cell_rad, loss
    real(DP), parameter :: TWO_PI = 2.0_DP*acos(-1.0_DP)
    character(:), allocatable :: str_id
    !-------------------------------------------------------------------------------------------
    ! the GPU does not find arrays of length 0
    wcell_num = max(st_bcnd%well_index(wnum), 1)
    allocate(st_hydr%abyd_well(wcell_num), st_hydr%well_rati(wcell_num))
    allocate(st_hydr%deri_well(wcell_num), st_hydr%open_top(wcell_num))
    allocate(st_hydr%open_bott(wcell_num), st_hydr%wcell_bott(wcell_num))
    bad_scrn = huge(0)
    !$omp parallel
    !$omp do private(i)
    do i = 1, wcell_num
      st_hydr%abyd_well(i) = DZERO ; st_hydr%well_rati(i) = DZERO
      st_hydr%deri_well(i) = DZERO ; st_hydr%open_top(i) = DZERO ; st_hydr%open_bott(i) = DZERO
      st_hydr%wcell_bott(i) = -huge(DONE)
    end do
    !$omp end do

    !$omp do private(i, j, k, s, cksxy, hydk, kyx_rati, cell_rad, loss)&
    !$omp    reduction(min:bad_scrn)
    do i = 1, wnum
      s = 0
      if (allocated(scrn_top)) then
        s = well_scrn(i)
      end if
      do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
        j = st_bcnd%well_conn(k)
        cksxy = (wksx(j)*wksy(j))**SHALF ; hydk = real(cksxy, kind=DP)
        st_hydr%open_top(k) = st_geom%cell_top(j) ; st_hydr%open_bott(k) = st_geom%cell_bot(j)
        if (s /= 0) then
          st_hydr%open_top(k) = min(st_hydr%open_top(k), scrn_top(s))
          st_hydr%open_bott(k) = max(st_hydr%open_bott(k), scrn_bott(s))
          st_hydr%wcell_bott(k) = st_geom%cell_bot(j) -&
                                 st_geom%cell_bot(st_bcnd%well_conn(st_bcnd%well_index(i)))
          if (hydk > DZERO) then
            ! head loss between the cell and the well by Peaceman (1983) with the skin
            kyx_rati = sqrt(real(wksy(j), kind=DP)/real(wksx(j), kind=DP))
            cell_rad = 0.28_DP*sqrt(kyx_rati*st_geom%cell_lenx(j)**2 +&
                                    st_geom%cell_leny(j)**2/kyx_rati)/&
                       (sqrt(kyx_rati) + DONE/sqrt(kyx_rati))
            loss = log(cell_rad/scrn_rad(s)) +&
                   (hydk/skin_hyd(s)-DONE)*log(skin_rad(s)/scrn_rad(s))
            if (loss > DZERO) then
              hydk = hydk*TWO_PI/loss
            else
              bad_scrn = min(bad_scrn, s)
            end if
          end if
        end if
        st_hydr%abyd_well(k) = hydk*(st_hydr%open_top(k)-st_hydr%open_bott(k))
      end do
      if (s /= 0 .and. st_schm%well_bott_type == 0) then
        ! the lowest conductive cell has no bottom so that the whole rate is pumped
        do k = st_bcnd%well_index(i), st_bcnd%well_index(i-1)+1, -1
          if (st_hydr%abyd_well(k) > DZERO) then
            st_hydr%wcell_bott(k) = -huge(DONE)
            exit
          end if
        end do
      end if
    end do
    !$omp end do
    !$omp end parallel
    if (bad_scrn /= huge(0)) then
      allocate(character(get_ilen(scrn_id(bad_scrn))) :: str_id)
      call conv_i2s(scrn_id(bad_scrn), str_id)
      call write_err_stop("The head loss is not positive for well "//str_id//". Check the "//&
                          "radii and the skin conductivity in well screen file.")
    end if

  end subroutine set_wellconn

  subroutine set_srabyd(surfn, surf2surf, bott_s, area_s, abyd_surftemp, thick_s)
  !*********************************************************************************************
  ! set_srabyd -- Set surface&recharge area and area by distance
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: surfn, surf2surf(:)
    real(DP), intent(in) :: bott_s(:), area_s(:)
    real(DP), intent(out) :: abyd_surftemp(:)
    real(DP), intent(in), optional :: thick_s(:)
    ! -- local
    integer(I4) :: i, s
    real(DP) :: dis_s, dis_h
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, s, dis_s, dis_h)
    do i = 1, surfn
      s = surf2surf(i)
      dis_h = st_geom%cell_top(s) - st_geom%cell_cent(s)
      select case (st_schm%abyd_type)
      case (1)
        dis_s = max(abs(bott_s(i) - st_geom%cell_cent(s)), st_schm%abyd_ratio*dis_h)
      case (2)
        dis_s = dis_h
      case default
        dis_s = abs(bott_s(i) - st_geom%cell_cent(s))
      end select
      if (present(thick_s)) then
        if (thick_s(i) > DZERO) then
          dis_s = thick_s(i)
        end if
      end if
      abyd_surftemp(i) = abs(area_s(i))/dis_s
      st_hydr%surf_net(s) = st_hydr%surf_net(s) - area_s(i)
      st_hydr%rech_net(s) = st_hydr%rech_net(s) - area_s(i)
      st_hydr%surf_area(s) = st_hydr%surf_net(s)
      st_hydr%rech_area(s) = st_hydr%rech_net(s)
      if (st_hydr%surf_area(s) < DZERO) then
        st_hydr%surf_area(s) = DZERO
      end if
      if (st_hydr%rech_area(s) < DZERO) then
        st_hydr%rech_area(s) = DZERO
      end if
    end do
    !$omp end parallel do

  end subroutine set_srabyd

  subroutine set_chabyd()
  !*********************************************************************************************
  ! set_chabyd -- Set charge area by distance
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, ncals
      st_hydr%abyd_surf(i) = st_hydr%surf_area(i)/surf_dis(i)
    end do
    !$omp end parallel do

  end subroutine set_chabyd

  subroutine check_surfw_area()
  !*********************************************************************************************
  ! check_surfw_area -- Check river and lake area against cell area
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_utility, only: mpimax_val
#endif
    ! -- inout

    ! -- local
    integer(I4) :: i, over_num
    integer(I4), save :: max_over = 0
    real(DP), parameter :: AREA_LIMIT = 1.002_DP
    real(DP) :: water_area, cell_area, area_rati, max_rati
#ifdef MPI_MSG
    integer(I4) :: sum_over
    real(DP) :: all_rati
#endif
    !-------------------------------------------------------------------------------------------
    over_num = 0 ; max_rati = DZERO
    !$omp parallel do private(i, water_area, cell_area, area_rati) reduction(+:over_num)&
    !$omp    reduction(max:max_rati)
    do i = 1, ncals
      ! the area of the sloped cell top is left in surf_net and the flat area in rech_net
      water_area = st_geom%area_r(i) - st_hydr%rech_net(i)
      cell_area = max(st_hydr%surf_net(i)+water_area, st_geom%area_r(i))
      area_rati = water_area/cell_area
      if (area_rati > AREA_LIMIT) then
        over_num = over_num + 1 ; max_rati = max(max_rati, area_rati)
      end if
    end do
    !$omp end parallel do
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(over_num, "river and lake area over number", sum_over)
      ! -- Max value for MPI (val)
        call mpimax_val(max_rati, "river and lake area ratio", all_rati)
      over_num = sum_over ; max_rati = all_rati
    end if
#endif
    if (over_num > max_over .and. st_mpi%rank == 0) then
      write(log_fnum,'(a,i0,a,f0.3,a)') "Warning!! The river and lake area is larger than "//&
                                        "the cell area in ", over_num, " cell(s). The "//&
                                        "largest ratio is ", max_rati, "."
      flush(log_fnum)
    end if
    max_over = max(max_over, over_num)

  end subroutine check_surfw_area

  subroutine set_dis_adj(dir, bf, targc, adjac, d1, d2, d12)
  !*********************************************************************************************
  ! set_dis_adj -- Set distance between adjacent cell
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: dir, bf, targc, adjac
    real(DP), intent(out) :: d1, d2, d12
    ! -- local

    !-------------------------------------------------------------------------------------------
    d1 = reg_dis(targc,dir)
    if (bf == 1) then
      d2 = d1
      d12 = d1
    else
      d2 = reg_dis(adjac,7-dir)
      d12 = d1 + d2
    end if

  end subroutine set_dis_adj

  subroutine set_sat_hyd(bf, hyd_c1, hyd_c2, d1, d2, hydf)
  !*********************************************************************************************
  ! set_sat_hyd -- Set saturated hydradulic conductivity by harmonic mean
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: bf
    real(DP), intent(in) :: hyd_c1, hyd_c2, d1, d2
    real(DP), intent(out) :: hydf
    ! -- local
    real(DP) :: c1, c2, d12, cd, cd12
    !-------------------------------------------------------------------------------------------
    if (bf == 1) then
      hydf = hyd_c1
    else if (hyd_c1 == DZERO .and. hyd_c2 == DZERO) then
      hydf = DZERO
    else
      d12 = d1 + d2
      c1 = hyd_c1*d12
      c2 = hyd_c2*d12
      cd12 = d1*c2+d2*c1
      cd = DONE/cd12
      hydf = c1*c2*cd
    end if

  end subroutine set_sat_hyd

  subroutine set_calc_flag_int(val_num, nonval, inval, tg_flag)
  !*********************************************************************************************
  ! set_calc_flag_int -- Set calculation target flag from integer
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: val_num
    integer(I4), intent(in) :: nonval
    integer(I4), intent(in) :: inval(:)
    integer(I4), intent(out) :: tg_flag(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, val_num
      if (inval(i) /= nonval) then
        tg_flag(i) = 1
      end if
    end do
    !$omp end parallel do

  end subroutine set_calc_flag_int

  subroutine set_calc_flag_real4(val_num, nonval, inval, tg_flag)
  !*********************************************************************************************
  ! set_calc_flag_real4 -- Set calculation target flag from real4
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: val_num
    real(SP), intent(in) :: nonval
    real(SP), intent(in) :: inval(:)
    integer(I4), intent(out) :: tg_flag(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, val_num
      if (inval(i) /= nonval) then
        tg_flag(i) = 1
      end if
    end do
    !$omp end parallel do

  end subroutine set_calc_flag_real4

  subroutine set_calc_flag_real8(val_num, nonval, inval, tg_flag)
  !*********************************************************************************************
  ! set_calc_flag_real8 -- Set calculation target flag from real8
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: val_num
    real(DP), intent(in) :: nonval
    real(DP), intent(in) :: inval(:)
    integer(I4), intent(out) :: tg_flag(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, val_num
      if (inval(i) /= nonval) then
        tg_flag(i) = 1
      end if
    end do
    !$omp end parallel do

  end subroutine set_calc_flag_real8

  subroutine count_flag(tg_flag, count)
  !*********************************************************************************************
  ! count_flag -- Count flag number
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: tg_flag(:)
    integer(I4), intent(out) :: count
    ! -- local
    integer(I4) :: i, tg_num
    !-------------------------------------------------------------------------------------------
    count = 0 ; tg_num = 0
    tg_num = size(tg_flag)
    !$omp parallel do private(i) reduction(+:count)
    do i = 1, tg_num
      count = count + tg_flag(i)
    end do
    !$omp end parallel do

  end subroutine count_flag

  subroutine set_calci4(loc_num, cal2glo, noval, in_val, out_val)
  !*********************************************************************************************
  ! set_calci4 -- Set calculation integer value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: cal2glo(:)
    integer(I4), intent(in) :: noval
    integer(I4), intent(in) :: in_val(:)
    integer(I4), intent(out) :: out_val(:)
    ! -- local
    integer(I4) :: i, c
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, c)
    do i = 1, loc_num
      c = cal2glo(i)
      if (in_val(c) /= noval) then
        out_val(i) = in_val(c)
      end if
    end do
    !$omp end parallel do

  end subroutine set_calci4

  subroutine set_calcr4(loc_num, cal2glo, noval, in_val, out_val)
  !*********************************************************************************************
  ! set_calcr4 -- Set calculation real4 value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: cal2glo(:)
    real(SP), intent(in) :: noval
    real(SP), intent(in) :: in_val(:)
    real(SP), intent(out) :: out_val(:)
    ! -- local
    integer(I4) :: i, c
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, c)
    do i = 1, loc_num
      c = cal2glo(i)
      if (in_val(c) /= noval) then
        out_val(i) = in_val(c)
      end if
    end do
    !$omp end parallel do

  end subroutine set_calcr4

  subroutine set_calcr8(loc_num, cal2glo, noval, in_val, out_val)
  !*********************************************************************************************
  ! set_calcr8 -- Set calculation real8 value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: loc_num
    integer(I4), intent(in) :: cal2glo(:)
    real(DP), intent(in) :: noval
    real(DP), intent(in) :: in_val(:)
    real(DP), intent(out) :: out_val(:)
    ! -- local
    integer(I4) :: i, c
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, c)
    do i = 1, loc_num
      c = cal2glo(i)
      if (in_val(c) /= noval) then
        out_val(i) = in_val(c)
      end if
    end do
    !$omp end parallel do

  end subroutine set_calcr8

#ifdef MPI_MSG
  subroutine get_calc_col(cnum, col_num, col_glo, calc_col)
  !*********************************************************************************************
  ! get_calc_col -- Get columns of calculation cells
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: iheap_sort
    ! -- inout
    integer(I4), intent(in) :: cnum
    integer(I4), intent(out) :: col_num
    integer(I4), allocatable, intent(out) :: col_glo(:), calc_col(:)
    ! -- local
    integer(I4) :: i, nxy
    integer(I4), allocatable :: col_sort(:)
    type(gmap_set) :: col_map
    !-------------------------------------------------------------------------------------------
    nxy = st_grid%nx*st_grid%ny
    allocate(calc_col(cnum), col_sort(cnum))
    !$omp parallel do private(i)
    do i = 1, cnum
      col_sort(i) = mod(st_conn%loc2glo_ijk(i)-1, nxy) + 1
    end do
    !$omp end parallel do
    if (cnum > 1) then
      call iheap_sort(col_sort, 1, cnum)
    end if

    col_num = 0
    do i = 1, cnum
      if (i == 1) then
        col_num = 1
      else if (col_sort(i) /= col_sort(col_num)) then
        col_num = col_num + 1 ; col_sort(col_num) = col_sort(i)
      end if
    end do

    allocate(col_glo(col_num))
    call gmap_init(col_map, col_num)
    do i = 1, col_num
      col_glo(i) = col_sort(i)
      call gmap_put(col_map, col_glo(i), i)
    end do
    !$omp parallel do private(i)
    do i = 1, cnum
      calc_col(i) = gmap_get(col_map, mod(st_conn%loc2glo_ijk(i)-1, nxy) + 1)
    end do
    !$omp end parallel do
    call gmap_free(col_map)
    deallocate(col_sort)

  end subroutine get_calc_col
#endif

  function is_screen_cell(scrn_num, calc_num) result(open_flag)
  !*********************************************************************************************
  ! is_screen_cell -- Check whether the well screen is in the cell
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: scrn_num, calc_num
    ! -- local
    logical :: open_flag
    !-------------------------------------------------------------------------------------------
    open_flag = min(scrn_top(scrn_num), st_geom%cell_top(calc_num)) >&
                max(scrn_bott(scrn_num), st_geom%cell_bot(calc_num))

  end function is_screen_cell

end module set_condition

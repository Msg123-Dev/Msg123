module check_condition
  ! -- modules
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use kind_module, only: I4, SP, DP
  use constval_module, only: CHALEN, VARLEN, SZERO, SONE, SNOVAL
  use utility_module, only: st_mpi, write_err_stop, get_ilen, conv_i2s, close_file
  use utility_module, only: open_new_rtxt
  use initial_module, only: in_type, out_type, st_grid, st_in_type, st_seal, st_out_type
  use initial_module, only: st_sim, st_in_path, st_in_unit
  use initial_module, only: st_out_path, st_out_unit, st_out_time, st_out_step
  use read_module, only: read_clasf, read_3dpointf, read_totn_line
  use open_file, only: open_out_binf
  use read_input, only: len_scal, len_scal_inv
#ifdef MPI_MSG
  use mpi_utility, only: mpisum_val
  use mpi_read, only: set_real4_fview
  use mpi_set, only: write_2dview, write_3dview
#endif

  implicit none
  private
  public :: check_calc_retn, check_calc_parm, check_calc_init, check_outf_cond
  public :: read_seal_set, read_seal_clasf, read_seal_point, read_sea_allv
  public :: check_input_nan, check_input_range

  interface check_input_nan
    module procedure check_input_nan_r4
    module procedure check_input_nan_r8
  end interface

  type :: fnum_out
    integer(I4) :: conv, head, rest, srat, wtab, mass, velx, vely, velz
    integer(I4) :: rivr, lakr, sufr, dunr, horr, seal, well, rech, calg, wrat
  end type fnum_out
  type(fnum_out), public :: st_out_fnum

  ! -- local
  integer(I4) :: intse_type

  contains

  subroutine read_seal_set(eff_type, eff_path)
  !*********************************************************************************************
  ! read_seal_set -- Read sea level file set
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(out) :: eff_type
    character(*), intent(out) :: eff_path
    ! -- local
    integer(I4) :: list_fnum, list_type
    real(SP) :: list_step, list_end
    character(CHALEN) :: list_path
    !-------------------------------------------------------------------------------------------
    eff_path = repeat(' ', len(eff_path))
    if (st_in_type%seal <= 0) then
      eff_type = 0
    else if (st_in_type%seal == in_type(7)) then
      ! -- interval list: the header names the inner type, the next line the first data file
      list_path = repeat(' ', CHALEN)
      call open_new_rtxt(1, 1, st_in_path%seal, "input sea level interval for check", list_fnum)
      read(list_fnum,*) list_type, list_step, list_end
      read(list_fnum,'(a)') list_path
      call close_file(list_fnum)
      eff_type = list_type ; eff_path = trim(adjustl(list_path))
    else
      eff_type = st_in_type%seal ; eff_path = trim(adjustl(st_in_path%seal))
    end if

  end subroutine read_seal_set

  subroutine read_seal_clasf(nclas, clas_val, clas_name)
  !*********************************************************************************************
  ! read_seal_clasf -- Read the sea level classfication file
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(out) :: nclas
    real(SP), allocatable, intent(out) :: clas_val(:)
    character(VARLEN), allocatable, intent(out) :: clas_name(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    call open_sealf(st_in_type%seal, st_in_path%seal, st_in_unit%seal)
    nclas = st_seal%totn
    allocate(clas_name(max(nclas,1)), clas_val(max(nclas,1)))
    do i = 1, max(nclas,1)
      clas_name(i) = "" ; clas_val(i) = SNOVAL
    end do
    if (nclas > 0) then
      call read_clasf(st_seal%fnum, nclas, clas_val, clas_name)
    end if
    call close_file(st_seal%fnum)

  end subroutine read_seal_clasf

  subroutine read_seal_point(sea_ptn, sp_i, sp_j, sp_k, sp_v)
  !*********************************************************************************************
  ! read_seal_point -- Read sea level point file
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(out) :: sea_ptn
    integer(I4), allocatable, intent(out) :: sp_i(:), sp_j(:), sp_k(:)
    real(SP), allocatable, intent(out) :: sp_v(:)
    ! -- local
    integer(I4) :: p, npt, keep
    integer(I4), allocatable :: r_i(:), r_j(:), r_k(:)
    real(SP), allocatable :: r_v(:)
    !-------------------------------------------------------------------------------------------
    call open_sealf(st_in_type%seal, st_in_path%seal, st_in_unit%seal)
    npt = st_seal%totn
    allocate(r_i(npt), r_j(npt), r_k(npt), r_v(npt))
    call read_3dpointf(st_seal%fnum, npt, r_i, r_j, r_k, r_v)
    call close_file(st_seal%fnum)

    keep = 0
    do p = 1, npt
      if (r_v(p) /= SNOVAL) then
        keep = keep + 1
      end if
    end do
    sea_ptn = keep
    allocate(sp_i(keep+1), sp_j(keep+1), sp_k(keep+1), sp_v(keep+1))
    keep = 0
    do p = 1, npt
      if (r_v(p) /= SNOVAL) then
        keep = keep + 1
        sp_i(keep) = r_i(p) ; sp_j(keep) = r_j(p) ; sp_k(keep) = r_k(p) ; sp_v(keep) = r_v(p)
      end if
    end do
    deallocate(r_i, r_j, r_k, r_v)

  end subroutine read_seal_point

  subroutine read_sea_allv(allv)
  !*********************************************************************************************
  ! read_sea_allv -- Read sea level all value
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(SP), intent(out) :: allv(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    do i = 1, size(allv(:))
      allv(i) = SNOVAL
    end do
    call open_sealf(st_in_type%seal, st_in_path%seal, st_in_unit%seal)
    call read_sealf(st_in_type%seal, st_seal%totn, allv)

  end subroutine read_sea_allv

  subroutine check_calc_retn(calcn, calc_reta, calc_retn, calc_resi)
  !*********************************************************************************************
  ! check_calc_retn -- Check calculation retention value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: calcn
    real(SP), intent(in) :: calc_reta(:), calc_retn(:), calc_resi(:)
    ! -- local
    integer(I4) :: check_flag, sum_checkf
    character(:), allocatable :: str_num, err_mes
    !-------------------------------------------------------------------------------------------
    check_flag = 0 ; sum_checkf = 0

    ! -- Check read value (read_val)
      call check_read_val(calcn, calc_reta, len_scal_inv, check_flag)
      call check_read_val(calcn, calc_retn, SONE, check_flag)
      call check_read_val(calcn, calc_resi, SONE, check_flag)
#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(check_flag, "check retention", sum_checkf)
#else
    sum_checkf = check_flag
#endif
    if (sum_checkf > 0 .and. st_mpi%rank == 0) then
      allocate(character(get_ilen(sum_checkf)) :: str_num)
      allocate(character(len=0) :: err_mes)
      call conv_i2s(sum_checkf, str_num)
      err_mes = "There are "//str_num//" cells which have no retention value."
      call write_err_stop(err_mes)
      deallocate(err_mes)
    end if

    ! -- Check input range (input_range)
      call check_input_range(count(calc_reta(1:calcn) <= SZERO),&
                             "van genuchten parameter alpha", "positive")
      call check_input_range(count(calc_retn(1:calcn) <= SONE), "van genuchten parameter n",&
                             "greater than 1")
      call check_input_range(count(calc_resi(1:calcn) < SZERO), "residual water content",&
                             "0 or more")

  end subroutine check_calc_retn

  subroutine check_calc_parm(calcn, calc_ksx, calc_ksy, calc_ksz, calc_ss, calc_por, calc_resi)
  !*********************************************************************************************
  ! check_calc_parm -- Check calculation parameter value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: calcn
    real(SP), intent(in) :: calc_ksx(:), calc_ksy(:), calc_ksz(:), calc_ss(:), calc_por(:)
    real(SP), intent(in) :: calc_resi(:)
    ! -- local
    integer(I4) :: check_flag, sum_checkf
    character(:), allocatable :: str_num, err_mes
    !-------------------------------------------------------------------------------------------
    check_flag = 0 ; sum_checkf = 0
    ! -- Check read value (read_val)
      call check_read_val(calcn, calc_ksx, len_scal, check_flag)
      call check_read_val(calcn, calc_ksy, len_scal, check_flag)
      call check_read_val(calcn, calc_ksz, len_scal, check_flag)
      call check_read_val(calcn, calc_ss, len_scal_inv, check_flag)
      call check_read_val(calcn, calc_por, SONE, check_flag)
#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(check_flag, "check parameter", sum_checkf)
#else
    sum_checkf = check_flag
#endif
    if (sum_checkf > 0 .and. st_mpi%rank == 0) then
      allocate(character(get_ilen(sum_checkf)) :: str_num)
      allocate(character(len=0) :: err_mes)
      call conv_i2s(sum_checkf, str_num)
      err_mes = "There are "//str_num//" cells which have no parameter value."
      call write_err_stop(err_mes)
      deallocate(str_num, err_mes)
    end if

    ! -- Check input range (input_range)
      call check_input_range(count(calc_por(1:calcn) <= SZERO), "porosity", "positive")
      call check_input_range(count(calc_por(1:calcn) > SONE), "porosity", "at most 1")
      call check_input_range(count(calc_resi(1:calcn) >= calc_por(1:calcn)),&
                             "residual water content", "less than the porosity")

  end subroutine check_calc_parm

  subroutine check_calc_init(calcn, calc_init)
  !*********************************************************************************************
  ! check_calc_init -- Check calculation initial value
  !*********************************************************************************************
    ! -- modules
    use kind_module, only: DP
    ! -- inout
    integer(I4), intent(in) :: calcn
    real(DP), intent(in) :: calc_init(:)
    ! -- local
    integer(I4) :: check_flag, sum_checkf
    character(:), allocatable :: str_num, err_mes
    !-------------------------------------------------------------------------------------------
    check_flag = 0 ; sum_checkf = 0
    ! -- Check read value (read_val)
      call check_read_val(calcn, real(calc_init, kind=SP), SONE, check_flag)
#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(check_flag, "check initial", sum_checkf)
#else
    sum_checkf = check_flag
#endif
    if (sum_checkf > 0 .and. st_mpi%rank == 0) then
      allocate(character(get_ilen(sum_checkf)) :: str_num)
      allocate(character(len=0) :: err_mes)
      call conv_i2s(sum_checkf, str_num)
      err_mes = "There are "//str_num//" cells which have no initial value."
      call write_err_stop(err_mes)
      deallocate(str_num, err_mes)
    end if

  end subroutine check_calc_init

  subroutine open_sealf(seal_ftype, seal_path, seal_unit)
  !*********************************************************************************************
  ! open_sealf -- Open input sea level file for check
  !*********************************************************************************************
    ! -- modules
    use kind_module, only: SP
    use utility_module, only: open_new_rbin, write_err_read
    ! -- inout
    integer(I4), intent(in) :: seal_ftype
    character(*), intent(in) :: seal_path, seal_unit
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: seal_fnum, intse_num
    integer(I4), allocatable :: type_txt(:), type_bin(:)
    real(SP) :: intse_step, intse_end, temp_etime
    character(:), allocatable :: err_mes
    character(CHALEN) :: intsep
    !-------------------------------------------------------------------------------------------
    ierr = 0
    allocate(type_txt(4), type_bin(2))
    allocate(character(len=0) :: err_mes)
    type_txt(:) = [in_type(1:3), in_type(5)] ; type_bin(:) = [in_type(4), in_type(6)]
    err_mes = "input sea level for check" ; intsep = repeat(' ', CHALEN)
    if (any(seal_ftype == type_txt(:))) then
      ! -- Open new read text file (new_rtxt)
        call open_new_rtxt(1, 1, seal_path, err_mes, seal_fnum)
      st_seal%fnum = seal_fnum
    else if (any(seal_ftype == type_bin(:))) then
      ! -- Open new read binary file (new_rbin)
        call open_new_rbin(1, 1, seal_path, err_mes, seal_fnum)
      st_seal%fnum = seal_fnum
    else if (seal_ftype == in_type(7)) then
      ! -- Open new read text file (new_rtxt)
        call open_new_rtxt(1, 1, seal_path, err_mes, seal_fnum)
      read(seal_fnum,*) intse_type, intse_step, intse_end
      read(seal_fnum,'(a)') intsep
      err_mes = "input sea level time interval for check"
      if (intse_type == in_type(3) .or. intse_type == in_type(5)) then
        ! -- Open new read text file (new_rtxt)
          call open_new_rtxt(1, 1, trim(adjustl(intsep)), err_mes, intse_num)
        st_seal%fnum = intse_num
      else if (any(intse_type == type_bin(:))) then
        ! -- Open new read binary file (new_rbin)
          call open_new_rbin(1, 1, trim(adjustl(intsep)), err_mes, intse_num)
        st_seal%fnum = intse_num
      else
        call write_err_stop("Specified wrong sea level time interval number.")
      end if
    end if

    deallocate(err_mes)

    st_seal%totn = st_grid%nxyz

    if (len_trim(adjustl(seal_unit)) /= 0) then
      if (seal_ftype == in_type(1) .or. seal_ftype == in_type(2)) then
        call read_totn_line(st_seal%fnum, "input sea level for check", st_seal%totn, ierr,&
                            st_seal%etime)
      else if (seal_ftype == in_type(3) .or. seal_ftype == in_type(5)) then
        read(unit=st_seal%fnum,fmt=*,iostat=ierr) st_seal%etime
      else if (any(seal_ftype == type_bin(:))) then
        read(unit=st_seal%fnum,iostat=ierr) temp_etime
        st_seal%etime = temp_etime
      end if
    else if (seal_ftype == in_type(1) .or. seal_ftype == in_type(2)) then
      call read_totn_line(st_seal%fnum, "input sea level for check", st_seal%totn, ierr)
    end if

    if (ierr /= 0) then
      call write_err_read(st_seal%fnum)
    end if

    deallocate(type_txt, type_bin)

  end subroutine open_sealf

  subroutine read_sealf(seal_ftype, seal_num, seal_val)
  !*********************************************************************************************
  ! read_sealf -- Read sea level value for check
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(in) :: seal_ftype, seal_num
    real(SP), intent(out) :: seal_val(:)
    ! -- local
    integer(I4) :: i, seal_fnum
    integer(I4), allocatable :: seal_i(:), seal_j(:), seal_k(:)
    integer(I4), allocatable :: type_2d(:), type_3d(:)
    real(SP), allocatable :: seal_read(:)
    character(VARLEN), allocatable :: seal_name(:)
    !-------------------------------------------------------------------------------------------
    allocate(type_2d(2), type_3d(2))
    type_2d(:) = [in_type(3:4)] ; type_3d(:) = [in_type(5:6)]
    seal_fnum = st_seal%fnum

    if (seal_ftype == in_type(1)) then
      allocate(seal_read(seal_num), seal_name(seal_num))
      !$omp parallel do private(i)
      do i = 1, seal_num
        seal_read(i) = SNOVAL
        seal_name(i) = ""
      end do
      !$omp end parallel do
      call read_clasf(seal_fnum, seal_num, seal_read, seal_name)
      call close_file(seal_fnum)

      call set_clas2seal(seal_num, seal_read, seal_name, seal_val)
      deallocate(seal_read, seal_name)
    else if (seal_ftype == in_type(2)) then
      allocate(seal_read(seal_num))
      allocate(seal_i(seal_num), seal_j(seal_num), seal_k(seal_num))
      !$omp parallel do private(i)
      do i = 1, seal_num
        seal_read(i) = SNOVAL
        seal_i(i) = 0 ; seal_j(i) = 0 ; seal_k(i) = 0
      end do
      !$omp end parallel do
      call read_3dpointf(seal_fnum, seal_num, seal_i, seal_j, seal_k, seal_read)
      call close_file(seal_fnum)

      call set_point2seal(seal_num, seal_i, seal_j, seal_k, seal_read, seal_val)
      deallocate(seal_i, seal_j, seal_k, seal_read)
    else if (any(seal_ftype == type_2d(:))) then
      call set_2dfile2seal(seal_fnum, seal_ftype, SNOVAL, seal_val)
      call close_file(seal_fnum)
    else if (any(seal_ftype == type_3d(:))) then
      call set_3dfile2seal(seal_fnum, seal_ftype, SNOVAL, seal_val)
      call close_file(seal_fnum)
    else if (seal_ftype == in_type(7)) then
      if (any(intse_type == type_2d(:))) then
        call set_2dfile2seal(seal_fnum, intse_type, SNOVAL, seal_val)
      else if (any(intse_type == type_3d(:))) then
        call set_3dfile2seal(seal_fnum, intse_type, SNOVAL, seal_val)
      end if
      call close_file(seal_fnum)
    end if

  end subroutine read_sealf

  subroutine check_outf_cond()
  !*********************************************************************************************
  ! check_outf_cond -- Check output file condition
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    ! -- Check convergence file (convf)
      call check_convf()

    ! -- Check head file (headf)
      call check_headf()

    ! -- Check restart file (restf)
      call check_restf()

    ! -- Check saturation file (sratf)
      call check_sratf()

    ! -- Check water table file (wtabf)
      call check_wtabf()

    ! -- Check massbalance file (massf)
      call check_massf()

    ! -- Check velocity file (velcf)
      call check_velcf()

    ! -- Check river runoff file (rivrf)
      call check_rivrf()

    ! -- Check lake runoff file (lakrf)
      call check_lakrf()

    ! -- Check surface runoff file (sufrf)
      call check_sufrf()

    ! -- Check dunne runoff file (dunrf)
      call check_dunrf()

    ! -- Check horton runoff file (horrf)
      call check_horrf()

    ! -- Check output sea results file (out_sealf)
      call check_out_sealf()

    ! -- Check output recharge results file (out_rechf)
      call check_out_rechf()

    ! -- Check output well pumping results file (out_wellf)
      call check_out_wellf()

    ! -- Check wet part of the ground file (wratf)
      call check_wratf()

  end subroutine check_outf_cond

  subroutine check_read_val(readn, readv, cunit, cflag)
  !*********************************************************************************************
  ! check_read_val -- Check read value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: readn
    real(SP), intent(in) :: readv(:)
    real(SP), intent(in) :: cunit
    integer(I4), intent(inout) :: cflag
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i) reduction(+:cflag)
    do i = 1, readn
      if (readv(i)*cunit == SNOVAL) then
        cflag = cflag + 1
      end if
    end do
    !$omp end parallel do

  end subroutine check_read_val

  subroutine set_clas2seal(clasn, clas_val, clas_name, tg_val)
  !*********************************************************************************************
  ! set_clas2seal -- Set sea level from classification file
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_clas
    ! -- inout
    integer(I4), intent(in) :: clasn
    real(SP), intent(in) :: clas_val(:)
    character(*), intent(in) :: clas_name(:)
    real(SP), intent(out) :: tg_val(:)
    ! -- local
    integer(I4) :: i, k, p, ii, jj, kk, c_num, clasi, clasj, clask
    integer(I4), allocatable :: temp_clas(:)
    !-------------------------------------------------------------------------------------------
    allocate(temp_clas(clasn))
    !$omp parallel do private(i)
    do i = 1, clasn
      temp_clas(i) = 0
    end do
    !$omp end parallel do

    do i = 1, clasn
      do k = 1, st_clas%totn
        if (clas_name(i) == st_clas%name(k)) then
          temp_clas(i) = k
        end if
      end do
    end do

    do i = 1, clasn
      k = temp_clas(i)
      if (k == 0) cycle
      do p = 1, st_clas%num(k)
        clasi = st_clas%i(p,k) ; clasj = st_clas%j(p,k) ; clask = st_clas%k(p,k)
        if (clasi == -1 .and. clasj == -1 .and. clask == -1) then !all cells
          tg_val(1:st_grid%nxyz) = clas_val(i)
        else if (clasi == -1 .and. clasj == -1) then !i,j cells
          do jj = 1, st_grid%ny
            do ii = 1, st_grid%nx
              c_num = st_grid%nx*(st_grid%ny*(clask-1) + (jj-1)) + ii
              tg_val(c_num) = clas_val(i)
            end do
          end do
        else if (clasi == -1 .and. clask == -1) then !i,k cells
          do kk = 1, st_grid%nz
            do ii = 1, st_grid%nx
              c_num = st_grid%nx*(st_grid%ny*(kk-1) + (clasj-1)) + ii
              tg_val(c_num) = clas_val(i)
            end do
          end do
        else if (clasj == -1 .and. clask == -1) then !j,k cells
          do kk = 1, st_grid%nz
            do jj = 1, st_grid%ny
              c_num = st_grid%nx*(st_grid%ny*(kk-1) + (jj-1)) + clasi
              tg_val(c_num) = clas_val(i)
            end do
          end do
        else if (clasi == -1) then !only i cell
          do ii = 1, st_grid%nx
            c_num = st_grid%nx*(st_grid%ny*(clask-1) + (clasj-1)) + ii
            tg_val(c_num) = clas_val(i)
          end do
        else if (clasj == -1) then !only j cell
          do jj = 1, st_grid%ny
            c_num = st_grid%nx*(st_grid%ny*(clask-1) + (jj-1)) + clasi
            tg_val(c_num) = clas_val(i)
          end do
        else if (clask == -1) then !only k cell
          do kk = 1, st_grid%nz
            c_num = st_grid%nx*(st_grid%ny*(kk-1) + (clasj-1)) + clasi
            tg_val(c_num) = clas_val(i)
          end do
        else !others
          c_num = st_grid%nx*(st_grid%ny*(clask-1) + (clasj-1)) + clasi
          tg_val(c_num) = clas_val(i)
        end if
      end do
    end do

    deallocate(temp_clas)

  end subroutine set_clas2seal

  subroutine set_point2seal(pointn, p_i, p_j, p_k, poin_val, tg_val)
  !*********************************************************************************************
  ! set_point2seal -- Set sea level from point
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: pointn
    integer(I4), intent(in) :: p_i(:), p_j(:), p_k(:)
    real(SP), intent(in) :: poin_val(:)
    real(SP), intent(out) :: tg_val(:)
    ! -- local
    integer(I4) :: i, c_num, ii, jj, kk
    integer(I4) :: pi, pj, pk, ist, ien, jst, jen, kst, ken
    !-------------------------------------------------------------------------------------------
    do i = 1, pointn
      pi = p_i(i) ; pj = p_j(i) ; pk = p_k(i)
      if (pi == -1 .and. pj == -1 .and. pk == -1) then !all cells
        ist = 1 ; ien = st_grid%nx ; jst = 1 ; jen = st_grid%ny ; kst = 1 ; ken = st_grid%nz
      else if (pi == -1 .and. pj == -1) then !i,j cells
        ist = 1 ; ien = st_grid%nx ; jst = 1 ; jen = st_grid%ny ; kst = pk ; ken = pk
      else if (pi == -1 .and. pk == -1) then !i,k cells
        ist = 1 ; ien = st_grid%nx ; jst = pj ; jen = pj ; kst = 1 ; ken = st_grid%nz
      else if (pj == -1 .and. pk == -1) then !j,k cells
        ist = pi ; ien = pi ; jst = 1 ; jen = st_grid%ny ; kst = 1 ; ken = st_grid%nz
      else if (pi == -1) then !only i cell
        ist = 1 ; ien = st_grid%nx ; jst = pj ; jen = pj ; kst = pk ; ken = pk
      else if (pj == -1) then !only j cell
        ist = pi ; ien = pi ; jst = 1 ; jen = st_grid%ny ; kst = pk ; ken = pk
      else if (pk == -1) then !only k cell
        ist = pi ; ien = pi ; jst = pj ; jen = pj ; kst = 1 ; ken = st_grid%nz
      else !others
        ist = pi ; ien = pi ; jst = pj ; jen = pj ; kst = pk ; ken = pk
      end if

      do ii = ist, ien
        do jj = jst, jen
          do kk = kst, ken
            c_num = st_grid%nx*(st_grid%ny*(kk-1) + (jj-1)) + ii
            tg_val(c_num) = poin_val(i)
          end do
        end do
      end do
    end do

  end subroutine set_point2seal

  subroutine set_2dfile2seal(fnum, file_type, no_val, tg_val)
  !*********************************************************************************************
  ! set_2dfile2seal -- Set sea level value from 2d file
  !*********************************************************************************************
    ! -- modules
    use read_module, only: read_2dtxt, read_2dbin, flat_2dto3d
    ! -- inout
    integer(I4), intent(in) :: fnum, file_type
    real(SP), intent(in) :: no_val
    real(SP), intent(out) :: tg_val(:)
    ! -- local
    integer(I4) :: j
    real(SP), allocatable :: array_read(:,:)
    !-------------------------------------------------------------------------------------------
    allocate(array_read(st_grid%nx,st_grid%ny))
    !$omp parallel do private(j)
    do j = 1, st_grid%ny
      array_read(:,j) = no_val
    end do
    !$omp end parallel do

    if (file_type == in_type(3)) then
      call read_2dtxt(fnum, st_grid%nx, st_grid%ny, array_read)
    else if (file_type == in_type(4)) then
      call read_2dbin(fnum, st_grid%nx, st_grid%ny, no_val, array_read)
    end if

    call flat_2dto3d(st_grid%nx, st_grid%ny, st_grid%nz, array_read, tg_val)
    deallocate(array_read)

  end subroutine set_2dfile2seal

  subroutine set_3dfile2seal(fnum, file_type, no_val, tg_val)
  !*********************************************************************************************
  ! set_3dfile2seal -- Set sea level value from 3d file
  !*********************************************************************************************
    ! -- modules
    use read_module, only: read_3dtxt, read_3dbin, flat_3dto3d
    ! -- inout
    integer(I4), intent(in) :: fnum, file_type
    real(SP), intent(in) :: no_val
    real(SP), intent(out) :: tg_val(:)
    ! -- local
    integer(I4) :: k
    real(SP), allocatable :: array_read(:,:,:)
    !-------------------------------------------------------------------------------------------
    allocate(array_read(st_grid%nx,st_grid%ny,st_grid%nz))
    !$omp parallel do private(k)
    do k = 1, st_grid%nz
      array_read(:,:,k) = no_val
    end do
    !$omp end parallel do

    if (file_type == in_type(5)) then
      call read_3dtxt(fnum, st_grid%nx, st_grid%ny, st_grid%nz, array_read)
    else if (file_type == in_type(6)) then
      call read_3dbin(fnum, st_grid%nx, st_grid%ny, st_grid%nz, no_val, array_read)
    end if
    call flat_3dto3d(st_grid%nx, st_grid%ny, st_grid%nz, array_read, tg_val)

    deallocate(array_read)

  end subroutine set_3dfile2seal

  subroutine check_convf()
  !*********************************************************************************************
  ! check_convf -- Check convergence file
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_out_convf
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    if (st_mpi%rank == 0) then
      ! -- Open output convergence file (out_convf)
        call open_out_convf(st_out_path%conv, st_out_fnum%conv)
    end if

  end subroutine check_convf

  subroutine check_headf()
  !*********************************************************************************************
  ! check_headf -- Check head file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: head_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    allocate(character(len=0) :: out_mess)
    head_file = 0 ; out_mess = "output head"
    ! -- Open output binary file (out_binf)
      call open_out_binf(head_file, st_out_time%head, st_out_path%head, st_out_unit%head,&
                         out_mess, st_out_step%head)

#ifdef MPI_MSG
    ! -- Set real4 file view (real4_fview)
      call set_real4_fview(head_file, write_3dview, out_mess)
#endif

    st_out_fnum%head = head_file

    deallocate(out_mess)

  end subroutine check_headf

  subroutine check_restf()
  !*********************************************************************************************
  ! check_restf -- Check restart file
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_read, only: set_real8_fview
    use mpi_set, only: rest_view
#endif
    ! -- inout

    ! -- local
    integer(I4) :: rest_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    allocate(character(len=0) :: out_mess)
    rest_file = 0 ; out_mess = "output restart"
    ! -- Open output binary file (out_binf)
      call open_out_binf(rest_file, st_out_time%rest, st_out_path%rest, st_out_unit%rest,&
                         out_mess, st_out_step%rest)

#ifdef MPI_MSG
    ! -- Set real8 file view (real8_fview)
      call set_real8_fview(rest_file, rest_view, out_mess)
#endif

    st_out_fnum%rest = rest_file

    deallocate(out_mess)

  end subroutine check_restf

  subroutine check_sratf()
  !*********************************************************************************************
  ! check_sratf -- Check saturation file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: srat_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%srat == out_type(3)) then
      allocate(character(len=0) :: out_mess)
      srat_file = 0 ; out_mess = "output saturation"
      ! -- Open output binary file (out_binf)
        call open_out_binf(srat_file, st_out_time%srat, st_out_path%srat, st_out_unit%srat,&
                           out_mess, st_out_step%srat)

#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(srat_file, write_3dview, out_mess)
#endif

      st_out_fnum%srat = srat_file

      deallocate(out_mess)
    end if

  end subroutine check_sratf

  subroutine check_wtabf()
  !*********************************************************************************************
  ! check_wtabf -- Check water table file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: wtab_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%wtab == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      wtab_file = 0 ; out_mess = "output water table"
      ! -- Open output binary file (out_binf)
        call open_out_binf(wtab_file, st_out_time%wtab, st_out_path%wtab, st_out_unit%wtab,&
                           out_mess, st_out_step%wtab)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(wtab_file, write_2dview, out_mess)
#endif
      st_out_fnum%wtab = wtab_file
      deallocate(out_mess)
    end if

  end subroutine check_wtabf

  subroutine check_massf()
  !*********************************************************************************************
  ! check_massf -- Check massbalance file
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: write_logf
    use open_file, only: open_out_massf
    ! -- inout

    ! -- local
    integer(I4) :: mass_file
    integer(I4), allocatable :: all_mass(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_mass(6))
    all_mass(:) = [in_type(1), in_type(3:7)]

    if (any(st_in_type%mass == all_mass(:)) .and. st_out_type%mass == out_type(1)) then
      mass_file = 0
      ! -- Open output massbalance file (out_massf)
        call open_out_massf(st_out_time%mass, st_out_path%mass, st_out_unit%mass, mass_file)
        st_out_fnum%mass = mass_file
    else if (st_mpi%rank == 0) then
      call write_logf("Set not to use massbalance output function.")
    end if

    deallocate(all_mass)

  end subroutine check_massf

  subroutine check_velcf()
  !*********************************************************************************************
  ! check_velcf -- Check velocity file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: velc_file
    character(:), allocatable :: out_mess, new_velc
    !-------------------------------------------------------------------------------------------
    if (st_out_type%velc == out_type(3)) then
      allocate(character(len=0) :: out_mess, new_velc)
      out_mess = "output velocity x direction" ; new_velc = st_out_path%velx
      ! -- Open output binary file (out_binf)
        call open_out_binf(velc_file, st_out_time%velc, new_velc, st_out_unit%velc, out_mess,&
                           st_out_step%velc)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(velc_file, write_3dview, out_mess)
#endif
      st_out_fnum%velx = velc_file

      out_mess = "output velocity y direction" ; new_velc = st_out_path%vely
      ! -- Open output binary file (out_binf)
        call open_out_binf(velc_file, st_out_time%velc, new_velc, st_out_unit%velc, out_mess,&
                           st_out_step%velc)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(velc_file, write_3dview, out_mess)
#endif
      st_out_fnum%vely = velc_file

      out_mess = "output velocity z direction" ; new_velc = st_out_path%velz
      ! -- Open output binary file (out_binf)
        call open_out_binf(velc_file, st_out_time%velc, new_velc, st_out_unit%velc, out_mess,&
                           st_out_step%velc)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(velc_file, write_3dview, out_mess)
#endif

      st_out_fnum%velz = velc_file

      deallocate(out_mess, new_velc)
    end if

  end subroutine check_velcf

  subroutine check_rivrf()
  !*********************************************************************************************
  ! check_rivrf -- Check river runoff file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: rivr_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%rivr == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      rivr_file = 0 ; out_mess = "output river runoff"
      ! -- Open output binary file (out_binf)
        call open_out_binf(rivr_file, st_out_time%rivr, st_out_path%rivr, st_out_unit%rivr,&
                           out_mess, st_out_step%rivr)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(rivr_file, write_2dview, out_mess)
#endif
      st_out_fnum%rivr = rivr_file

      deallocate(out_mess)
    end if

  end subroutine check_rivrf

  subroutine check_lakrf()
  !*********************************************************************************************
  ! check_lakrf -- Check lake runoff file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: lakr_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%lakr == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      lakr_file = 0 ; out_mess = "output lake runoff"
      ! -- Open output binary file (out_binf)
        call open_out_binf(lakr_file, st_out_time%lakr, st_out_path%lakr, st_out_unit%lakr,&
                           out_mess, st_out_step%lakr)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(lakr_file, write_2dview, out_mess)
#endif
      st_out_fnum%lakr = lakr_file

      deallocate(out_mess)
    end if

  end subroutine check_lakrf

  subroutine check_sufrf()
  !*********************************************************************************************
  ! check_sufrf -- Check surface runoff file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: sufr_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%sufr == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      sufr_file = 0 ; out_mess = "output surface runoff"
      ! -- Open output binary file (out_binf)
        call open_out_binf(sufr_file, st_out_time%sufr, st_out_path%sufr, st_out_unit%sufr,&
                           out_mess, st_out_step%sufr)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(sufr_file, write_2dview, out_mess)
#endif
      st_out_fnum%sufr = sufr_file

      deallocate(out_mess)
    end if

  end subroutine check_sufrf

  subroutine check_dunrf()
  !*********************************************************************************************
  ! check_dunrf -- Check dunne runoff file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: dunr_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%dunr == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      dunr_file = 0 ; out_mess = "output dunne runoff"
      ! -- Open output binary file (out_binf)
        call open_out_binf(dunr_file, st_out_time%dunr, st_out_path%dunr, st_out_unit%dunr,&
                           out_mess, st_out_step%dunr)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(dunr_file, write_2dview, out_mess)
#endif
      st_out_fnum%dunr = dunr_file

      deallocate(out_mess)
    end if

  end subroutine check_dunrf

  subroutine check_horrf()
  !*********************************************************************************************
  ! check_horrf -- Check horton runoff file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: horr_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%horr == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      horr_file = 0 ; out_mess = "output horton runoff"
      ! -- Open output binary file (out_binf)
        call open_out_binf(horr_file, st_out_time%horr, st_out_path%horr, st_out_unit%horr,&
                           out_mess, st_out_step%horr)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(horr_file, write_2dview, out_mess)
#endif
      st_out_fnum%horr = horr_file

      deallocate(out_mess)
    end if

  end subroutine check_horrf

  subroutine check_out_sealf()
  !*********************************************************************************************
  ! check_out_sealf -- Check sea results file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: seal_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%seal == out_type(3)) then
      allocate(character(len=0) :: out_mess)
      seal_file = 0 ; out_mess = "output sea"
      ! -- Open output binary file (out_binf)
        call open_out_binf(seal_file, st_out_time%seal, st_out_path%seal, st_out_unit%seal,&
                           out_mess, st_out_step%seal)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(seal_file, write_3dview, out_mess)
#endif
      st_out_fnum%seal = seal_file

      deallocate(out_mess)
    end if

  end subroutine check_out_sealf

  subroutine check_out_rechf()
  !*********************************************************************************************
  ! check_out_rechf -- Check output recharge results file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: rech_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%rech == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      rech_file = 0 ; out_mess = "output recharge"
      ! -- Open output binary file (out_binf)
        call open_out_binf(rech_file, st_out_time%rech, st_out_path%rech, st_out_unit%rech,&
                           out_mess, st_out_step%rech)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(rech_file, write_2dview, out_mess)
#endif
      st_out_fnum%rech = rech_file

      deallocate(out_mess)
    end if

  end subroutine check_out_rechf

  subroutine check_out_wellf()
  !*********************************************************************************************
  ! check_out_wellf -- Check output well pumping results file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: well_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%well == out_type(3)) then
      allocate(character(len=0) :: out_mess)
      well_file = 0 ; out_mess = "output well"
      ! -- Open output binary file (out_binf)
        call open_out_binf(well_file, st_out_time%well, st_out_path%well, st_out_unit%well,&
                           out_mess, st_out_step%well)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(well_file, write_3dview, out_mess)
#endif
      st_out_fnum%well = well_file

      deallocate(out_mess)
    end if

  end subroutine check_out_wellf

  subroutine check_wratf()
  !*********************************************************************************************
  ! check_wratf -- Check wet part of the ground file
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: wrat_file
    character(:), allocatable :: out_mess
    !-------------------------------------------------------------------------------------------
    if (st_out_type%wrat == out_type(2)) then
      allocate(character(len=0) :: out_mess)
      wrat_file = 0 ; out_mess = "output wet part of the ground"
      ! -- Open output binary file (out_binf)
        call open_out_binf(wrat_file, st_out_time%wrat, st_out_path%wrat, st_out_unit%wrat,&
                           out_mess, st_out_step%wrat)
#ifdef MPI_MSG
      ! -- Set real4 file view (real4_fview)
        call set_real4_fview(wrat_file, write_2dview, out_mess)
#endif
      st_out_fnum%wrat = wrat_file
      deallocate(out_mess)
    end if

  end subroutine check_wratf

  subroutine check_input_nan_r4(in_val, in_name, in_time)
  !*********************************************************************************************
  ! check_input_nan_r4 -- Check nan in real4 input
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(SP), intent(in) :: in_val(:)
    character(*), intent(in) :: in_name
    real(DP), intent(in), optional :: in_time
    ! -- local
    integer(I4) :: nan_num
#ifdef MPI_MSG
    integer(I4) :: sum_nan
#endif
    character(32) :: str_time
    !-------------------------------------------------------------------------------------------
    nan_num = count(ieee_is_nan(in_val))
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(nan_num, "nan input", sum_nan)
      nan_num = sum_nan
    end if
#endif
    if (nan_num > 0 .and. st_mpi%rank == 0) then
      if (present(in_time)) then
        write(str_time,'(f0.3)') in_time
        call write_err_stop("NaN in the "//in_name//" input at "//trim(str_time)//&
                            trim(st_sim%cal_unit)//".")
      else
        call write_err_stop("NaN in the "//in_name//" input.")
      end if
    end if

  end subroutine check_input_nan_r4

  subroutine check_input_nan_r8(in_val, in_name, in_time)
  !*********************************************************************************************
  ! check_input_nan_r8 -- Check nan in real8 input
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: in_val(:)
    character(*), intent(in) :: in_name
    real(DP), intent(in), optional :: in_time
    ! -- local
    integer(I4) :: nan_num
#ifdef MPI_MSG
    integer(I4) :: sum_nan
#endif
    character(32) :: str_time
    !-------------------------------------------------------------------------------------------
    nan_num = count(ieee_is_nan(in_val))
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(nan_num, "nan input", sum_nan)
      nan_num = sum_nan
    end if
#endif
    if (nan_num > 0 .and. st_mpi%rank == 0) then
      if (present(in_time)) then
        write(str_time,'(f0.3)') in_time
        call write_err_stop("NaN in the "//in_name//" input at "//trim(str_time)//&
                            trim(st_sim%cal_unit)//".")
      else
        call write_err_stop("NaN in the "//in_name//" input.")
      end if
    end if

  end subroutine check_input_nan_r8

  subroutine check_input_range(bad_num, in_name, in_cond)
  !*********************************************************************************************
  ! check_input_range -- Check input range
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: bad_num
    character(*), intent(in) :: in_name, in_cond
    ! -- local
    integer(I4) :: sum_bad
    character(:), allocatable :: str_num
    !-------------------------------------------------------------------------------------------
    sum_bad = bad_num
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(bad_num, "input range", sum_bad)
    end if
#endif
    if (sum_bad > 0 .and. st_mpi%rank == 0) then
      allocate(character(get_ilen(sum_bad)) :: str_num)
      call conv_i2s(sum_bad, str_num)
      call write_err_stop("There are "//str_num//" cells where the "//in_name//" is not "//&
                          in_cond//".")
    end if

  end subroutine check_input_range

end module check_condition

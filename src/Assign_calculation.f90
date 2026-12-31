module assign_calc
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: VARLEN, SZERO, SNOVAL, DNOVAL
  use utility_module, only: st_mpi, close_file, write_err_stop, gmap_get
  use initial_module, only: in_type, st_grid, st_init, st_schm
  use read_input, only: len_scal, len_scal_inv, z_base
  use check_condition, only: check_input_nan, check_input_range
  use set_cell, only: ncalc, ncals, st_conn
  use set_condition, only: set_clas2calc, set_2dfile2calc, set_3dfile2calc, st_hydr
#ifdef MPI_MSG
  use mpi_utility, only: bcast_val
  use mpi_read, only: close_mpi_file
#endif

  implicit none
  private
  public :: assign_retnv, assign_parmv, assign_geogv, assign_initv, assign_massv
  integer(I4), public :: geog_num = 0, mass_num = 0, msout_tnum
  integer(I4), allocatable, public :: int_mass(:), mass2calc(:)
  character(VARLEN), allocatable, public :: massout_name(:)

  ! -- local

  contains

  subroutine assign_retnv(retn_ftype)
  !*********************************************************************************************
  ! assign_retnv -- Assign retention value
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_retf_type, st_retn_fnum, st_retn
#ifdef MPI_MSG
    use mpi_set, only: bcast_retn_clas
#endif
    ! -- inout
    integer(I4), intent(in) :: retn_ftype
    ! -- local
    integer(I4) :: i, j, ierr
    integer(I4), allocatable :: ret_fnum(:), ret_ftype(:)
    real(SP), allocatable :: ret_val(:)
    !-------------------------------------------------------------------------------------------
    allocate(st_hydr%read_vana(ncalc), st_hydr%read_vann(ncalc), st_hydr%read_resi(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      st_hydr%read_vana(i) = SNOVAL
      st_hydr%read_vann(i) = SNOVAL
      st_hydr%read_resi(i) = SNOVAL
    end do
    !$omp end parallel do

    if (retn_ftype == in_type(0)) then
      allocate(ret_fnum(3), ret_ftype(3))
      allocate(ret_val(ncalc))
      ret_fnum(1) = st_retn_fnum%vana ; ret_fnum(2) = st_retn_fnum%vann
      ret_fnum(3) = st_retn_fnum%resi
      ret_ftype(1) = st_retf_type%vana ; ret_ftype(2) = st_retf_type%vann
      ret_ftype(3) = st_retf_type%resi

      do i = 1, 3
        !$omp parallel do private(j)
        do j = 1, ncalc
          ret_val(j) = SNOVAL
        end do
        !$omp end parallel do
        if (any(ret_fnum(1:i-1) == ret_fnum(i) .and. ret_ftype(1:i-1) == ret_ftype(i))) then
          if (st_mpi%rank == 0) rewind(ret_fnum(i))
        end if
        if (ret_ftype(i) == in_type(3) .or. ret_ftype(i) == in_type(4)) then
          call set_2dfile2calc(ret_fnum(i), ret_ftype(i), 0, ncals, SNOVAL, ret_val)
        else if (ret_ftype(i) == in_type(5) .or. ret_ftype(i) == in_type(6)) then
          call set_3dfile2calc(ret_fnum(i), ret_ftype(i), 0, SNOVAL, ret_val)
        end if

        select case (i)
        case (1)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_vana(j) = ret_val(j)
          end do
          !$omp end parallel do
        case (2)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_vann(j) = ret_val(j)
          end do
          !$omp end parallel do
        case (3)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_resi(j) = ret_val(j)
          end do
          !$omp end parallel do
        end select
      end do
      deallocate(ret_val)

    else if (retn_ftype == in_type(1)) then
      allocate(st_retn%name(st_retn%totn))
      allocate(st_retn%a(st_retn%totn), st_retn%n(st_retn%totn))
      allocate(st_retn%r(st_retn%totn))
      !$omp parallel do private(i)
      do i = 1, st_retn%totn
        st_retn%name(i) = "" ; st_retn%a(i) = SNOVAL
        st_retn%n(i) = SNOVAL ; st_retn%r(i) = SNOVAL
      end do
      !$omp end parallel do

      if (st_mpi%rank == 0) then
        ierr = 0
        do i = 1, st_retn%totn
          read(unit=st_retn%fnum,fmt=*,iostat=ierr) st_retn%name(i), st_retn%a(i),&
                                                    st_retn%n(i), st_retn%r(i)
          if (ierr /= 0) then
            call write_err_stop("While reading in retention file.")
          end if
        end do
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        call bcast_retn_clas(st_retn%totn, st_retn%a, st_retn%n, st_retn%r, st_retn%name)
      end if
#endif
      call set_clas2calc(st_retn%totn, st_retn%a, st_retn%name, st_hydr%read_vana)
      call set_clas2calc(st_retn%totn, st_retn%n, st_retn%name, st_hydr%read_vann)
      call set_clas2calc(st_retn%totn, st_retn%r, st_retn%name, st_hydr%read_resi)
      deallocate(st_retn%a, st_retn%n, st_retn%r)
    end if

    !$omp parallel do private(i)
    do i = 1, ncalc
      st_hydr%read_vana(i) = st_hydr%read_vana(i)*len_scal
    end do
    !$omp end parallel do

#ifdef MPI_MSG
    if (st_mpi%rank == 0) then
      call close_file(st_retn%fnum)
    end if
    if (retn_ftype == in_type(0)) then
      do i = 1, 3
        if (ret_ftype(i) == in_type(3) .or. ret_ftype(i) == in_type(5)) then
          if (st_mpi%rank == 0) then
            call close_file(ret_fnum(i))
          end if
        else if (ret_ftype(i) == in_type(4) .or. ret_ftype(i) == in_type(6)) then
          call close_mpi_file(ret_fnum(i))
        end if
      end do
    end if
#else
    call close_file(st_retn%fnum)
    if (retn_ftype == in_type(0)) then
      do i = 1, 3
        if (ret_ftype(i) == in_type(3) .or. ret_ftype(i) == in_type(4) .or.&
            ret_ftype(i) == in_type(5) .or. ret_ftype(i) == in_type(6)) then
          call close_file(ret_fnum(i))
        end if
      end do
    end if
#endif

    if (retn_ftype == in_type(0)) then
      deallocate(ret_fnum, ret_ftype)
    end if

    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_vana, "van genuchten parameter alpha")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_vann, "van genuchten parameter n")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_resi, "residual water content")

  end subroutine assign_retnv

  subroutine assign_parmv(parm_ftype)
  !*********************************************************************************************
  ! assign_parmv -- Assign parameter value
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_parf_type, st_parm_fnum, st_parm
#ifdef MPI_MSG
    use mpi_set, only: bcast_parm_clas
#endif
    ! -- inout
    integer(I4), intent(in) :: parm_ftype
    ! -- local
    integer(I4) :: i, j, ierr
    integer(I4), allocatable :: par_ftype(:), par_fnum(:)
    real(SP), allocatable :: par_val(:)
    !-------------------------------------------------------------------------------------------
    allocate(st_hydr%read_hydx(ncalc), st_hydr%read_hydy(ncalc), st_hydr%read_hydz(ncalc))
    allocate(st_hydr%read_spst(ncalc), st_hydr%read_pors(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      st_hydr%read_hydx(i) = SNOVAL ; st_hydr%read_hydy(i) = SNOVAL
      st_hydr%read_hydz(i) = SNOVAL ; st_hydr%read_spst(i) = SNOVAL
      st_hydr%read_pors(i) = SNOVAL
    end do
    !$omp end parallel do

    if (parm_ftype == in_type(0)) then
      allocate(par_fnum(6), par_ftype(6))
      allocate(par_val(ncalc))
      par_fnum(1) = st_parm_fnum%pakx ; par_fnum(2) = st_parm_fnum%paky
      par_fnum(3) = st_parm_fnum%pakz ; par_fnum(4) = st_parm_fnum%pass
      par_fnum(5) = st_parm_fnum%pats ; par_fnum(6) = st_parm_fnum%rfra
      par_ftype(1) = st_parf_type%pakx ; par_ftype(2) = st_parf_type%paky
      par_ftype(3) = st_parf_type%pakz ; par_ftype(4) = st_parf_type%pass
      par_ftype(5) = st_parf_type%pats ; par_ftype(6) = st_parf_type%rfra
      if (par_ftype(6) > 0) then
        allocate(st_hydr%read_rfra(ncalc))
      end if

      do i = 1, 6
        !$omp parallel do private(j)
        do j = 1, ncalc
          par_val(j) = SNOVAL
        end do
        !$omp end parallel do
        if (any(par_fnum(1:i-1) == par_fnum(i) .and. par_ftype(1:i-1) == par_ftype(i))) then
          if (st_mpi%rank == 0) rewind(par_fnum(i))
        end if
        if (par_ftype(i) == in_type(3) .or. par_ftype(i) == in_type(4)) then
          call set_2dfile2calc(par_fnum(i), par_ftype(i), 0, ncals, SNOVAL, par_val)
        else if (par_ftype(i) == in_type(5) .or. par_ftype(i) == in_type(6)) then
          call set_3dfile2calc(par_fnum(i), par_ftype(i), 0, SNOVAL, par_val)
        end if

        select case (i)
        case (1)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_hydx(j) = par_val(j)
          end do
          !$omp end parallel do
        case (2)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_hydy(j) = par_val(j)
          end do
          !$omp end parallel do
        case (3)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_hydz(j) = par_val(j)
          end do
          !$omp end parallel do
        case (4)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_spst(j) = par_val(j)
          end do
          !$omp end parallel do
        case (5)
          !$omp parallel do private(j)
          do j = 1, ncalc
            st_hydr%read_pors(j) = par_val(j)
          end do
          !$omp end parallel do
        case (6)
          if (par_ftype(i) > 0) then
            !$omp parallel do private(j)
            do j = 1, ncalc
              st_hydr%read_rfra(j) = par_val(j)
            end do
            !$omp end parallel do
          end if
        end select
      end do
      deallocate(par_val)

    else if (parm_ftype == in_type(1)) then
      allocate(st_parm%name(st_parm%totn))
      allocate(st_parm%ksx(st_parm%totn), st_parm%ksy(st_parm%totn))
      allocate(st_parm%ksz(st_parm%totn))
      allocate(st_parm%ss(st_parm%totn), st_parm%ts(st_parm%totn))
      !$omp parallel do private(i)
      do i = 1, st_parm%totn
        st_parm%name(i) = "" ; st_parm%ksx(i) = SNOVAL ; st_parm%ksy(i) = SNOVAL
        st_parm%ksz(i) = SNOVAL ; st_parm%ss(i) = SNOVAL ; st_parm%ts(i) = SNOVAL
      end do
      !$omp end parallel do

      if (st_mpi%rank == 0) then
        do i = 1, st_parm%totn
          read(unit=st_parm%fnum,fmt=*,iostat=ierr) st_parm%name(i), st_parm%ksx(i),&
                                                    st_parm%ksy(i), st_parm%ksz(i),&
                                                    st_parm%ss(i), st_parm%ts(i)
          if (ierr /= 0) then
            call write_err_stop("While reading in parameter file.")
          end if
        end do
      end if

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        call bcast_parm_clas(st_parm%totn, st_parm%ksx, st_parm%ksy, st_parm%ksz, st_parm%ss,&
                             st_parm%ts, st_parm%name)
      end if
#endif
      call set_clas2calc(st_parm%totn, st_parm%ksx, st_parm%name, st_hydr%read_hydx)
      call set_clas2calc(st_parm%totn, st_parm%ksy, st_parm%name, st_hydr%read_hydy)
      call set_clas2calc(st_parm%totn, st_parm%ksz, st_parm%name, st_hydr%read_hydz)
      call set_clas2calc(st_parm%totn, st_parm%ss, st_parm%name, st_hydr%read_spst)
      call set_clas2calc(st_parm%totn, st_parm%ts, st_parm%name, st_hydr%read_pors)
      deallocate(st_parm%ksx, st_parm%ksy, st_parm%ksz, st_parm%ss, st_parm%ts)
    end if

    !$omp parallel do private(i)
    do i = 1, ncalc
      st_hydr%read_hydx(i) = st_hydr%read_hydx(i)*len_scal_inv
      st_hydr%read_hydy(i) = st_hydr%read_hydy(i)*len_scal_inv
      st_hydr%read_hydz(i) = st_hydr%read_hydz(i)*len_scal_inv
      st_hydr%read_spst(i) = st_hydr%read_spst(i)*len_scal
    end do
    !$omp end parallel do

#ifdef MPI_MSG
    if (st_mpi%rank == 0) then
      call close_file(st_parm%fnum)
    end if
    if (parm_ftype == in_type(0)) then
      do i = 1, 6
        if (par_ftype(i) == in_type(3) .or. par_ftype(i) == in_type(5)) then
          if (st_mpi%rank == 0) then
            call close_file(par_fnum(i))
          end if
        else if (par_ftype(i) == in_type(4) .or. par_ftype(i) == in_type(6)) then
          call close_mpi_file(par_fnum(i))
        end if
      end do
    end if
#else
    call close_file(st_parm%fnum)
    if (parm_ftype == in_type(0)) then
      do i = 1, 6
        if (par_ftype(i) == in_type(3) .or. par_ftype(i) == in_type(4) .or.&
            par_ftype(i) == in_type(5) .or. par_ftype(i) == in_type(6)) then
          call close_file(par_fnum(i))
        end if
      end do
    end if
#endif

    if (parm_ftype == in_type(0)) then
      deallocate(par_fnum, par_ftype)
    end if

    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_hydx, "saturated hydraulic conductivity in x direction")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_hydy, "saturated hydraulic conductivity in y direction")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_hydz, "saturated hydraulic conductivity in z direction")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_spst, "specific storage")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_pors, "porosity")
    if (allocated(st_hydr%read_rfra)) then
      ! -- Check input nan (input_nan)
        call check_input_nan(st_hydr%read_rfra, "root fraction")
    end if

  end subroutine assign_parmv

  subroutine assign_geogv()
  !*********************************************************************************************
  ! assign_geogv -- Assign geography value
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DZERO, DONE
    use initial_module, only: st_geof_type, st_geog_fnum
    use set_condition, only: set_2dfile2cals
    ! -- inout

    ! -- local
    integer(I4) :: i, j, read_num
    integer(I4), allocatable :: geo_fnum(:), geo_ftype(:)
    integer(I4), allocatable :: geo_cflag(:)
    real(DP), allocatable :: geo_val(:)
    real(SP), allocatable :: geo_r4(:)
    !-------------------------------------------------------------------------------------------
    allocate(geo_fnum(6), geo_ftype(6))
    allocate(geo_cflag(ncals), st_hydr%surf_parm(ncals))
    allocate(geo_val(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      geo_cflag(i) = 0
      st_hydr%surf_parm(i) = DZERO
    end do
    !$omp end parallel do
    if (st_schm%geog_flow_type == 1) then
      allocate(st_hydr%surf_parb(ncals), st_hydr%surf_drain(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_hydr%surf_parb(i) = DONE ; st_hydr%surf_drain(i) = DZERO
      end do
      !$omp end parallel do
    end if

    geo_fnum(1) = st_geog_fnum%geoz ; geo_fnum(2) = st_geog_fnum%geor
    geo_fnum(3) = st_geog_fnum%geoa ; geo_fnum(4) = st_geog_fnum%geob
    geo_fnum(5) = st_geog_fnum%geop ; geo_fnum(6) = st_geog_fnum%geoe
    geo_ftype(1) = st_geof_type%geoz ; geo_ftype(2) = st_geof_type%geor
    geo_ftype(3) = st_geof_type%geoa ; geo_ftype(4) = st_geof_type%geob
    geo_ftype(5) = st_geof_type%geop ; geo_ftype(6) = st_geof_type%geoe

    do i = 1, 6
      if (i > 3 .and. geo_ftype(i) == -1) then
        cycle
      end if
      !$omp parallel do private(j)
      do j = 1, ncals
        geo_val(j) = DNOVAL
      end do
      !$omp end parallel do

      if (i < 3 .and. geo_ftype(i) == in_type(3)) then
        call set_2dfile2cals(geo_fnum(i), geo_ftype(i), 0, DNOVAL, geo_val, geo_cflag, geog_num)
      else
        allocate(geo_r4(ncals))
        geo_r4(:) = SNOVAL
        call set_2dfile2cals(geo_fnum(i), geo_ftype(i), 0, SNOVAL, geo_r4, geo_cflag, read_num)
        geog_num = merge(read_num, geog_num, i <= 3)
        geo_val(:) = geo_r4(:)
        deallocate(geo_r4)
      end if

      select case (i)
      case (1)
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_bott(j) = geo_val(j)
        end do
        !$omp end parallel do
      case (2)
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_reli(j) = geo_val(j)
        end do
        !$omp end parallel do
      case (3)
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_parm(j) = geo_val(j)
        end do
        !$omp end parallel do
      case (4)
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_parb(j) = geo_val(j)
        end do
        !$omp end parallel do
      case (5)
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_drain(j) = geo_val(j)
        end do
        !$omp end parallel do
      case (6)
        allocate(st_hydr%surf_mean(ncals))
        !$omp parallel do private(j)
        do j = 1, ncals
          st_hydr%surf_mean(j) = geo_val(j)
        end do
        !$omp end parallel do
      end select
    end do

    deallocate(geo_val, geo_cflag)

    if (st_schm%geog_flow_type == 1) then
      ! -- Check input range (input_range)
        call check_input_range(count(st_hydr%surf_bott(:) == DNOVAL), "minimum z elevation",&
                               "given")
        call check_input_range(count(st_hydr%surf_reli(:) <= DZERO), "relief", "positive")
        call check_input_range(count(st_hydr%surf_parm(:) <= DZERO), "geography parameter",&
                               "positive")
        call check_input_range(count(st_hydr%surf_parb(:) <= DZERO),&
                               "second geography parameter", "positive")
        call check_input_range(count(st_hydr%surf_drain(:) < DZERO .or.&
                               st_hydr%surf_drain(:) > DONE), "share of the drainage",&
                               "from 0 to 1")
    end if
    if (allocated(st_hydr%surf_mean)) then
      ! -- Check input range (input_range)
        call check_input_range(count(st_hydr%surf_mean(:) == DNOVAL), "mean z elevation",&
                               "given")
        call check_input_range(count(st_hydr%surf_mean(:) < st_hydr%surf_bott(:)),&
                               "mean z elevation", "at or above the minimum z elevation")
    end if

    !$omp parallel do private(i)
    do i = 1, ncals
      st_hydr%surf_bott(i) = (st_hydr%surf_bott(i)-z_base)*len_scal_inv
      st_hydr%surf_reli(i) = st_hydr%surf_reli(i)*len_scal_inv
    end do
    !$omp end parallel do
    if (allocated(st_hydr%surf_mean)) then
      !$omp parallel do private(i)
      do i = 1, ncals
        st_hydr%surf_mean(i) = (st_hydr%surf_mean(i)-z_base)*len_scal_inv
      end do
      !$omp end parallel do
    end if

    do i = 1, 6
      if (geo_ftype(i) == in_type(3)) then
        if (st_mpi%rank == 0) then
          call close_file(geo_fnum(i))
        end if
      else if (geo_ftype(i) == in_type(4)) then
#ifdef MPI_MSG
        call close_mpi_file(geo_fnum(i))
#else
        call close_file(geo_fnum(i))
#endif
      end if
    end do

    deallocate(geo_fnum, geo_ftype)

    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%surf_bott, "minimum z elevation")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%surf_reli, "relief")
    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%surf_parm, "geography parameter")

  end subroutine assign_geogv

  subroutine assign_initv(init_ftype, init_unit)
  !*********************************************************************************************
  ! assign_initv -- Assign initial value
  !*********************************************************************************************
    ! -- modules
    use kind_module, only: I8
    use initial_module, only: conv_unit_sec
#ifdef MPI_MSG
    use mpi_read, only: read_mpi_restf, read_mpi_head
    use mpi_set, only: bcast_init_dep
#endif
    ! -- inout
    integer(I4), intent(in) :: init_ftype
    character(*), intent(in) :: init_unit
    ! -- local
    integer(I4) :: i, ierr
    integer(I4) :: init_fnum, init_inttype
#ifndef MPI_MSG
    integer(I8) :: file_size
#endif
    real(DP) :: temp_end, temp_delt
    !-------------------------------------------------------------------------------------------
    allocate(st_hydr%read_init(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      st_hydr%read_init(i) = DNOVAL
    end do
    !$omp end parallel do

    ierr = 0 ; temp_delt = SZERO
    if (init_ftype == in_type(0)) then
#ifdef MPI_MSG
    ! -- Read mpi restart file (mpi_restf)
      call read_mpi_restf(st_init%fnum, ncalc, temp_end, temp_delt, st_hydr%read_init)
      call close_mpi_file(st_init%fnum)
#else
      inquire(unit=st_init%fnum, size=file_size)
      if (all(file_size /= [ncalc+1, ncalc+2]*8_I8)) then
        call write_err_stop("Initial file size does not match calculation cells.")
      end if
      read(unit=st_init%fnum,iostat=ierr) temp_end
      if (ierr /= 0) then
        call write_err_stop("While reading header time in initial file.")
      end if
      read(unit=st_init%fnum,iostat=ierr) (st_hydr%read_init(i), i = 1, ncalc)
      if (ierr /= 0) then
        call write_err_stop("While reading initial value in initial file.")
      end if
      read(unit=st_init%fnum,iostat=ierr) temp_delt
      if (ierr /= 0) then
        temp_delt = SZERO
      end if
      call close_file(st_init%fnum)
#endif
    st_init%rest_time = temp_end
    !$omp parallel do private(i)
    do i = 1, ncalc
      if (st_hydr%read_init(i) /= DNOVAL) then
        st_hydr%read_init(i) = (st_hydr%read_init(i)-z_base)*len_scal_inv
      end if
    end do
    !$omp end parallel do

    else if (init_ftype /= in_type(7)) then
      init_fnum = st_init%fnum ; init_inttype = 0
      if (len_trim(adjustl(init_unit)) /= 0) then
        if (init_ftype == in_type(3) .or. init_ftype == in_type(5)) then
          if (st_mpi%rank == 0) then
            read(unit=init_fnum,fmt=*,iostat=ierr) st_init%rest_time
            if (ierr /= 0) then
              call write_err_stop("While reading header time in initial file.")
            end if
          end if
        else if (init_ftype == in_type(4) .or. init_ftype == in_type(6)) then
          init_inttype = init_ftype
#ifdef MPI_MSG
          ! -- Read mpi header (mpi_head)
            call read_mpi_head(init_fnum, ierr, temp_end)
#else
          read(unit=init_fnum,iostat=ierr) temp_end
#endif
          st_init%rest_time = temp_end
          if (ierr /= 0 .and. st_mpi%rank == 0) then
            call write_err_stop("While reading header time in initial file.")
          end if
        end if
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Bcast scalar value (val)
            call bcast_val(st_init%rest_time, "restart time value")
        end if
#endif
      end if
      if (init_ftype == in_type(3) .or. init_ftype == in_type(4)) then
        call set_2dfile2calc(init_fnum, init_ftype, init_inttype, ncals, DNOVAL,&
                             st_hydr%read_init)
      else if (init_ftype == in_type(5) .or. init_ftype == in_type(6)) then
        call set_3dfile2calc(init_fnum, init_ftype, init_inttype, DNOVAL, st_hydr%read_init)
      end if
      !$omp parallel do private(i)
      do i = 1, ncalc
        if (st_hydr%read_init(i) /= DNOVAL) then
          st_hydr%read_init(i) = (st_hydr%read_init(i)-z_base)*len_scal_inv
        end if
      end do
      !$omp end parallel do
      if (init_ftype == in_type(3) .or. init_ftype == in_type(5)) then
        if (st_mpi%rank == 0) then
          call close_file(init_fnum)
        end if
      else if (init_ftype == in_type(4) .or. init_ftype == in_type(6)) then
#ifdef MPI_MSG
        call close_mpi_file(init_fnum)
#else
        call close_file(init_fnum)
#endif
      end if
    else if (init_ftype == in_type(7)) then
      st_init%rest_time = SZERO
      st_init%depth = st_init%depth*len_scal_inv
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast initial depth (init_dep)
          call bcast_init_dep()
      end if
#endif
      ! -- Set initial waterlevel from surface elevation (init_elev)
        call set_init_elev()
    end if

    st_init%rest_time = conv_unit_sec(st_init%rest_time, st_init%multi)
    st_init%rest_delt = temp_delt*st_init%multi

    ! -- Check input nan (input_nan)
      call check_input_nan(st_hydr%read_init, "initial")

  end subroutine assign_initv

  subroutine assign_massv(mass_ftype)
  !*********************************************************************************************
  ! assign_massv -- Assign massbalance value
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: log_fnum
    use open_file, only: inmas_fnum
    use set_condition, only: set_mass2calc
#ifdef MPI_MSG
    use mpi_utility, only: mpimax_val, mpisum_val
    use mpi_set, only: bcast_clas_val
#endif
    ! -- inout
    integer(I4), intent(in) :: mass_ftype
    ! -- local
    integer(I4) :: i, ierr
    integer(I4) :: massun, neg_num
#ifdef MPI_MSG
    integer(I4) :: neg_sum
#endif
    integer(I4), allocatable :: mass_cflag(:)
    integer(I4), allocatable :: all_mass_type(:)
    integer(I4), allocatable :: mass_val(:), calc_mass(:)
    real(SP), allocatable :: clas_mass(:), real_mass(:)
    !-------------------------------------------------------------------------------------------
    allocate(mass_val(ncalc), mass_cflag(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      mass_val(i) = 0
      mass_cflag(i) = 0
    end do
    !$omp end parallel do

    if (mass_ftype == in_type(1)) then
      if (st_mpi%rank == 0) then
        read(unit=inmas_fnum,fmt=*,iostat=ierr) msout_tnum
        if (ierr /= 0) then
          call write_err_stop("While reading massbalance output number in mass file.")
        else if (msout_tnum <= 0) then
          call write_err_stop("Specified wrong number for massbalance output.")
        end if
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
         call bcast_val(msout_tnum, "massbalance output number")
      end if
#endif
      allocate(massout_name(msout_tnum))
      allocate(clas_mass(msout_tnum), real_mass(ncalc))
      !$omp parallel
      !$omp do private(i)
      do i = 1, msout_tnum
        massout_name(i) = ""
        clas_mass(i) = SZERO
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, ncalc
        real_mass(i) = SZERO
      end do
      !$omp end do
      !$omp end parallel
      if (st_mpi%rank == 0) then
        do i = 1, msout_tnum
          read(unit=inmas_fnum,fmt=*,iostat=ierr) massout_name(i)
          if (ierr /= 0) then
            call write_err_stop("While reading massbalance output name in mass file.")
          end if
          clas_mass(i) = real(i, kind=SP)
        end do
        call close_file(inmas_fnum)
      end if

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        call bcast_clas_val(msout_tnum, clas_mass, massout_name)
      end if
#endif

      call set_clas2calc(msout_tnum, clas_mass, massout_name, real_mass, mass_cflag, mass_num)
      !$omp parallel do private(i)
      do i = 1, ncalc
        mass_val(i) = nint(real_mass(i))
      end do
      !$omp end parallel do
      deallocate(clas_mass, real_mass)

    else if (mass_ftype /= in_type(7)) then
        massun = inmas_fnum
      if (mass_ftype == in_type(3) .or. mass_ftype == in_type(4)) then
        call set_2dfile2calc(massun, mass_ftype, 0, ncals, 0, mass_val, mass_cflag, mass_num)
      else if (mass_ftype == in_type(5) .or. mass_ftype == in_type(6)) then
        call set_3dfile2calc(massun, mass_ftype, 0, 0, mass_val, mass_cflag, mass_num)
      end if

      if (mass_ftype == in_type(3) .or. mass_ftype == in_type(5)) then
        if (st_mpi%rank == 0) then
          call close_file(massun)
        end if
      else if (mass_ftype == in_type(4) .or. mass_ftype == in_type(6)) then
#ifdef MPI_MSG
        call close_mpi_file(massun)
#else
        call close_file(massun)
#endif
      end if

      neg_num = 0
      !$omp parallel do private(i) reduction(+:neg_num)
      do i = 1, ncalc
        if (mass_cflag(i) == 1 .and. mass_val(i) < 0) then
          mass_cflag(i) = 0 ; neg_num = neg_num + 1
        end if
      end do
      !$omp end parallel do
      mass_num = mass_num - neg_num
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(neg_num, "negative massbalance number", neg_sum)
        neg_num = neg_sum
      end if
#endif
      if (neg_num > 0 .and. st_mpi%rank == 0) then
        write(log_fnum,'(a,i0,a)') "Warning!! ", neg_num, " cells with a negative "//&
                                   "massbalance number are not in any massbalance region."
      end if
    else
      mass_num = ncalc
      !$omp parallel do private(i)
      do i = 1, ncalc
        mass_val(i) = 1 ; mass_cflag(i) = 1
      end do
      !$omp end parallel do
    end if

    allocate(all_mass_type(6))
    all_mass_type(:) = [in_type(1), in_type(3:7)]

    if (any(mass_ftype == all_mass_type(:))) then
      allocate(mass2calc(mass_num), calc_mass(mass_num))
      !$omp parallel do private(i)
      do i = 1, mass_num
        mass2calc(i) = 0 ; calc_mass(i) = 0
      end do
      !$omp end parallel do
      call set_mass2calc(ncalc, mass_cflag, mass_val, mass2calc, calc_mass)
      allocate(int_mass(mass_num))
      !$omp parallel do private(i)
      do i = 1, mass_num
        int_mass(i) = 0
        int_mass(i) = calc_mass(i)
      end do
      !$omp end parallel do
      deallocate(calc_mass, mass_cflag)
#ifdef MPI_MSG
      ! -- Max value for MPI (val)
        call mpimax_val(maxval(int_mass), "massbalance number", msout_tnum)
#else
      msout_tnum = maxval(int_mass)
#endif
    end if

    deallocate(mass_val)
    deallocate(all_mass_type)

  end subroutine assign_massv

  subroutine set_init_elev()
  !*********************************************************************************************
  ! set_init_elev -- Set initial waterlevel from surface elevation
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: get_cals_grid
    use make_cell, only: st_geom
    ! -- inout

    ! -- local
    integer(I4) :: i, j, k, xn, yn, xyzn
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, xn, yn, xyzn)
    do i = 1, ncals
      call get_cals_grid(i, xn, yn)
      do k = 1, st_grid%nz
        xyzn = (st_grid%nx*st_grid%ny)*(k-1) + st_grid%nx*(yn-1) + xn
        j = 0 ; j = gmap_get(st_conn%glo2loc_map, xyzn)
        if (j /= 0 .and. j <= ncalc) then
          st_hydr%read_init(j) = st_geom%surf_elev(i) - st_init%depth
        end if
      end do
    end do
    !$omp end parallel do

  end subroutine set_init_elev

end module assign_calc

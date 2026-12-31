module prep_calculation
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO
  use types_module, only: time_set
  use utility_module, only: st_mpi
  use initial_module, only: in_type, st_in_type, st_in_path, st_sim, st_schm
  use set_cell, only: ncalc
  use set_condition, only: st_hydr, st_bcnd
#ifdef MPI_MSG
  use mpi_utility, only: bcast_file
  use mpi_set, only: cals_r4view, calc_r4view
#endif

  implicit none
  private
  public :: prepare_calc, set_date
  type(time_set), public :: st_time

  ! -- local

  contains

  subroutine prepare_calc()
  !*********************************************************************************************
  ! prepare_calc -- Prepare calculation
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: SZERO
    use initial_module, only: st_grid, st_init
    use read_input, only: read_grid_file, len_scal_inv
    use check_condition, only: check_outf_cond
    use make_cell, only: make_cell_info
#ifdef MPI_MSG
    use mpi_set, only: bcast_calc_ftype, bcast_sim_val
#endif
    ! -- inout

    ! -- local
    real(DP) :: resi_sec
    !-------------------------------------------------------------------------------------------
    if (st_mpi%rank == 0) then
      ! -- Read grid file (grid_file)
        call read_grid_file(st_grid%fnum, st_grid%nx, st_grid%ny, st_grid%nz, st_in_type%grid)
    end if

    ! -- Make cell information (cell_info)
      call make_cell_info()

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Bcast calculation file type (calc_ftype)
        call bcast_calc_ftype()
      ! -- Bcast simulation value (sim_val)
        call bcast_sim_val()
    end if
#endif

    ! -- Set retention information (retn_info)
      call set_retn_info()

    ! -- Set parameter information (parm_info)
      call set_parm_info()

    ! -- Set geography information (geog_info)
      call set_geog_info()

    ! -- Set initial information (init_info)
      call set_init_info()

    ! -- Set massbalance information (mass_info)
      call set_mass_info()

    ! -- Check output file condition (outf_cond)
      call check_outf_cond()

    st_time%current_t = SZERO ; st_time%delt = DZERO ; st_time%delt_inv = DZERO
    st_schm%krlin_head = st_schm%krlin_head*len_scal_inv
    st_schm%rech_dreg_hmin = st_schm%rech_dreg_hmin*len_scal_inv
    st_schm%rech_dreg_hwid = st_schm%rech_dreg_hwid*len_scal_inv
    st_schm%rech_dunn_hwid = st_schm%rech_dunn_hwid*len_scal_inv
    st_schm%rech_geog_hwid = st_schm%rech_geog_hwid*len_scal_inv
    st_time%now_date(:) = st_sim%sta_date(:) ; st_time%out_iter = 0 ; st_time%form_switch = 0
    st_time%conv_flag = .false.
    if (st_sim%res_type >= 1 .and. st_sim%sim_type == 1) then
      ! -- Set date of the restart (date)
        call set_date(anint(st_init%rest_time), st_time%now_date, resi_sec)
    end if

  end subroutine prepare_calc

  subroutine set_date(inttime, ndate, restime)
  !*********************************************************************************************
  ! set_date -- Set next date
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: MINSEC, HOURSEC, DAYSEC
    use utility_module, only: get_days
    ! -- inout
    real(DP), intent(in) :: inttime
    integer(I4), intent(inout) :: ndate(:)
    real(DP), intent(out) :: restime
    ! -- local
    integer(I4) :: i, monday
    integer(I4) :: isec, imin, ihour, iday
    real(DP) :: rsec
    !-------------------------------------------------------------------------------------------
    iday = int(inttime/DAYSEC) ; rsec = inttime - iday*DAYSEC
    ihour = int(rsec/HOURSEC) ; rsec = rsec - ihour*HOURSEC
    imin = int(rsec/MINSEC) ; rsec = rsec - imin*MINSEC
    isec = int(rsec) ; restime = rsec - isec

    ndate(4) = ndate(4) + ihour ; ndate(5) = ndate(5) + imin ; ndate(6) = ndate(6) + isec
    if (ndate(6) >= 60) then
      ndate(5) = ndate(5) + 1 ; ndate(6) = ndate(6) - 60
    end if
    if (ndate(5) >= 60) then
      ndate(4) = ndate(4) + 1 ; ndate(5) = ndate(5) - 60
    end if
    if (ndate(4) >= 24) then
      iday = iday + 1 ; ndate(4) = ndate(4) - 24
    end if

    monday = get_days(ndate(1), ndate(2), st_sim%calen_type)
    do i = 1, iday
      ndate(3) = ndate(3) + 1
      if (ndate(3) > monday) then
        ndate(2) = ndate(2) + 1 ; ndate(3) = 1
        if (ndate(2) > 12) then
          ndate(1) = ndate(1) + 1 ; ndate(2) = 1
        end if
        monday = get_days(ndate(1), ndate(2), st_sim%calen_type)
      end if
    end do

  end subroutine set_date

  subroutine set_retn_info()
  !*********************************************************************************************
  ! set_retn_info -- Set retention information
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_retnf
    use check_condition, only: check_calc_retn
    use assign_calc, only: assign_retnv
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
#ifdef MPI_MSG
    ! -- Open input retention file (in_retnf)
      call open_in_retnf(st_in_type%retn, st_in_path%retn, calc_r4view)
#else
    ! -- Open input retention file (in_retnf)
      call open_in_retnf(st_in_type%retn, st_in_path%retn)
#endif
    ! -- Assign retention value (retnv)
      call assign_retnv(st_in_type%retn)

    ! -- Check calculation retention value (calc_retn)
      call check_calc_retn(ncalc, st_hydr%read_vana, st_hydr%read_vann, st_hydr%read_resi)

  end subroutine set_retn_info

  subroutine set_parm_info()
  !*********************************************************************************************
  ! set_parm_info -- Set parameter information
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_parmf
    use check_condition, only: check_calc_parm
    use assign_calc, only: assign_parmv
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
#ifdef MPI_MSG
    ! -- Open input parameter file (in_parmf)
      call open_in_parmf(st_in_type%parm, st_in_path%parm, calc_r4view)
#else
    ! -- Open input parameter file (in_parmf)
      call open_in_parmf(st_in_type%parm, st_in_path%parm)
#endif
    ! -- Assign parameter value (parav)
      call assign_parmv(st_in_type%parm)

    ! -- Check calculation parameter value (calc_para)
      call check_calc_parm(ncalc, st_hydr%read_hydx, st_hydr%read_hydy, st_hydr%read_hydz,&
                           st_hydr%read_spst, st_hydr%read_pors, st_hydr%read_resi)

  end subroutine set_parm_info

  subroutine set_geog_info()
  !*********************************************************************************************
  ! set_geog_info -- Set geography information
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_geogf
    use set_cell, only: ncals
    use make_cell, only: st_geom
    use assign_calc, only: assign_geogv, geog_num
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    st_bcnd%surf_num = merge(ncalc, ncals, st_schm%geog_flow_type == 1)
    allocate(st_hydr%surf_bott(ncals), st_hydr%surf_top(ncals), st_hydr%surf_reli(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      st_hydr%surf_bott(i) = st_geom%surf_elev(i)
      st_hydr%surf_top(i) = st_geom%surf_elev(i)
      st_hydr%surf_reli(i) = DZERO
    end do
    !$omp end parallel do

    if (st_in_type%geog == in_type(0)) then
#ifdef MPI_MSG
      ! -- Open input geography file (in_geogf)
        call open_in_geogf(st_in_path%geog, cals_r4view)
#else
      ! -- Open input geography file (in_geogf)
        call open_in_geogf(st_in_path%geog)
#endif
      ! -- Assign geography value (geogv)
        call assign_geogv()
    end if

    if (geog_num /= 0) then
      st_schm%rech_geog_type = merge(2, 1, st_sim%sim_type == -1 .or.&
                                     st_schm%geog_flow_type == 1)
      !$omp parallel do private(i)
      do i = 1, ncals
        st_hydr%surf_top(i) = st_hydr%surf_bott(i) + st_hydr%surf_reli(i)
      end do
      !$omp end parallel do
    end if

  end subroutine set_geog_info

  subroutine set_init_info()
  !*********************************************************************************************
  ! set_init_info -- Set initial information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_in_unit
    use open_file, only: open_in_initf
    use check_condition, only: check_calc_init
    use assign_calc, only: assign_initv
#ifdef MPI_MSG
    use mpi_set, only: rest_view
#endif
    ! -- inout

    ! -- local
#ifdef MPI_MSG
    integer(I4) :: init_view
#endif
    !-------------------------------------------------------------------------------------------
    if (st_in_type%init /= in_type(7)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%init, st_in_unit%init, "initial")
      end if

      if (st_in_type%init == in_type(0)) then
        init_view = rest_view
      else
        init_view = 0
      end if

      ! -- Open input initial file (in_initf)
        call open_in_initf(st_in_type%init, st_in_path%init, st_in_unit%init, init_view)
#else
      ! -- Open input initial file (in_initf)
        call open_in_initf(st_in_type%init, st_in_path%init, st_in_unit%init)
#endif

    end if

    ! -- Assign initial value (initv)
      call assign_initv(st_in_type%init, st_in_unit%init)

    ! -- Check calculation initial value (calc_init)
      call check_calc_init(ncalc, st_hydr%read_init)

  end subroutine set_init_info

  subroutine set_mass_info()
  !*********************************************************************************************
  ! set_mass_info -- Set massbalance information
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_massf
    use assign_calc, only: assign_massv
#ifdef MPI_MSG
    use mpi_set, only: calc_i4view
#endif
    ! -- inout

    ! -- local
    integer(I4), allocatable :: all_mass_type(:)
    logical, allocatable :: mass_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_mass_type(6), mass_mask(6))
    all_mass_type(:) = [in_type(1), in_type(3:7)]
    mass_mask(:) = (st_in_type%mass == all_mass_type(:))

    if (any(mass_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%mass, "input massbalance")
      end if

      if (st_in_type%mass == in_type(6)) then
        ! -- Open input massbalance file for output (in_massf)
          call open_in_massf(st_in_type%mass, st_in_path%mass, calc_i4view)
      else
        ! -- Open input massbalance file for output (in_massf)
          call open_in_massf(st_in_type%mass, st_in_path%mass)
      end if
#else
      ! -- Open input massbalance file for output (in_massf)
        call open_in_massf(st_in_type%mass, st_in_path%mass)
#endif
      ! -- Assign massbalance value (massv)
        call assign_massv(st_in_type%mass)
    end if

  end subroutine set_mass_info

end module prep_calculation

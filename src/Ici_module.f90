module ici_module
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: DZERO, DONE, DNOVAL, CHALEN
  use utility_module, only: st_mpi, write_err_stop
  use types_module, only: sol_set
  use initial_module, only: out_type, st_sim, st_grid, st_step_flag, st_out_type, st_init
  use initial_module, only: st_rech, st_riwd, st_schm
  use read_input, only: len_scal, len_scal_inv, z_base
  use set_cell, only: get_calc_grid, get_cals_grid, ncalc, ncals
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use assign_boundary, only: st_forc
  use prep_calculation, only: st_time
  use allocate_output, only: allocate_wtab, wtable
  use calc_output, only: calc_wtable
  use palmtime, only: palm_TimeStart, palm_TimeEnd
  use ici_api, only: ici_put_data, ici_get_num_of_configuration, ici_get_num_of_exchange
  use mpi

  implicit none
  private
  public :: init_ici, set_mapt, put_initv, set_exchet, get_var, alloc_outvar, put_var, fin_ici

  ! -- local
  integer(I4) :: int_mat = huge(0_I4), int_cama = huge(0_I4)
  integer(I4), allocatable :: xy2cals(:)
  real(DP) :: mat_noval, cama_noval, runoff_time = DZERO
  real(DP), allocatable, save :: water_in(:), roff_a(:), roff_b(:), evap_s(:), evap_v(:)
  real(DP), allocatable, save :: runoff_sum(:)
  character(CHALEN) :: my_comp = "", my_grid = "", ici_file = ""
  logical :: coupled_matsiro = .false., coupled_cama = .false., head_put = .false.
  logical :: mat_get = .false., mat_put = .false., cama_get = .false., cama_put = .false.

  contains

  subroutine init_ici(in_stime)
  !*********************************************************************************************
  ! init_ici -- Initialize ici
  !*********************************************************************************************
    ! -- module
    use utility_module, only: write_logf
    use initial_module, only: init_log
    use ici_api, only: ici_init, ici_get_comm_local, ici_get_numpe_local, ici_get_irank_local
    use ici_api, only: ici_is_coupled
    use palmtime, only: palm_TimeInit
    ! -- inout
    integer(I4), intent(in) :: in_stime(:)
    ! -- local
    !-------------------------------------------------------------------------------------------
    ! every process reads the file because the communicator is still that of all components
    ! -- Read ici main file (ici_main)
      call read_ici_main()

    call ici_init(trim(my_comp), trim(ici_file))
    call palm_TimeInit("MSG", comm=ici_get_comm_local())

    call palm_TimeStart('Initialize')

    st_mpi%totn = ici_get_numpe_local()
    st_mpi%rank = ici_get_irank_local()
    st_mpi%comm = ici_get_comm_local()

    if (st_mpi%rank == 0) then
      ! -- Initialize log file (log)
        call init_log(in_stime)
      call write_logf("&set_ils in msg123.main is read for ILS.")
    end if

    coupled_matsiro  = ici_is_coupled('MATSIRO')
    coupled_cama  = ici_is_coupled('CAMA')

    call palm_TimeEnd('Initialize')

  end subroutine init_ici

  subroutine set_mapt()
  !*********************************************************************************************
  ! set_mapt -- Set mapping table
  !*********************************************************************************************
    ! -- module
    use set_cell, only: check_col_part
    use ici_api, only: ici_init_time
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    ! -- Check the column partition (col_part)
      call check_col_part()

    call palm_TimeStart('Setup')

    ! -- Define grid (grid)
      call define_grid()

    call ici_init_time(st_time%now_date)

    ! -- Get exchange interval (exint)
      call get_exint()

    head_put = is_put_data("hyd_head")

    call palm_TimeEnd('Setup')

  end subroutine set_mapt

  subroutine set_exchet()
  !*********************************************************************************************
  ! set_exchet -- Set next exchange time
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    if (coupled_matsiro .and. mat_get .and. st_step_flag%rech == 1) then
      st_rech%etime = st_rech%etime + real(int_mat, kind=DP)
    end if
    if (coupled_cama .and. cama_get .and. st_step_flag%riwd == 1) then
      st_riwd%etime = st_riwd%etime + real(int_cama, kind=DP)
    end if

  end subroutine set_exchet

  subroutine get_var()
  !*********************************************************************************************
  ! get_var -- Get variables
  !*********************************************************************************************
    ! -- module
    use constval_module, only: SZERO
    use initial_module, only: st_in_type
    use calc_boundary, only: conv_rech2calc
    use set_boundary, only: st_rive
    use ici_api, only: ici_set_time, ici_get_data, ici_get_get_fill_value
    ! -- inout

    ! -- local
    integer(I4) :: i
    real(DP) :: sta_time
    real(DP), allocatable :: rive_wd(:)
    logical :: first_flag, mat_flag, cama_flag
    logical :: wain_get, runa_get, runb_get, evas_get, evav_get, rivd_get
    !-------------------------------------------------------------------------------------------
    first_flag = st_time%current_t == DZERO
    mat_flag = coupled_matsiro .and. mat_get .and. (first_flag .or. st_step_flag%rech == 1)
    cama_flag = coupled_cama .and. cama_get .and. (first_flag .or. st_step_flag%riwd == 1)
    if (.not. mat_flag .and. .not. cama_flag) then
      return
    end if

    sta_time = DZERO
    if (st_sim%res_type >= 1) then
      sta_time = st_init%rest_time
    end if
    call ici_set_time(st_time%now_date, min(int_mat, int_cama))

    if (mat_flag) then
      call ici_get_data("water_input", water_in, IS_GET_OK=wain_get)
      call ici_get_data("runoff_all", roff_a, IS_GET_OK=runa_get)
      call ici_get_data("runoff_base", roff_b, IS_GET_OK=runb_get)
      call ici_get_data("evap_soil", evap_s, IS_GET_OK=evas_get)
      call ici_get_data("evap_vegt", evap_v, IS_GET_OK=evav_get)
      if (first_flag) then
        mat_noval = ici_get_get_fill_value('water_input')
        if (st_mpi%rank == 0 .and. st_in_type%rech >= 0) then
          call write_err_stop("Recharge is given by MATSIRO. Remove rech_type from the "//&
                              "time-series list.")
        else if (.not. (wain_get .and. runa_get .and. runb_get .and. evas_get .and.&
                 evav_get)) then
          call write_err_stop("Not get initial variables from MATSIRO.")
        end if
        st_rech%etime = sta_time + real(int_mat, kind=DP)
      end if
      st_bcnd%rech_num = ncals
      allocate(st_forc%read_rech(ncals), st_bcnd%rech_cflag(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_forc%read_rech(i) = SZERO ; st_bcnd%rech_cflag(i) = 1
      end do
      !$omp end parallel do
      call calc_infil(water_in, roff_a, roff_b, evap_s, evap_v, st_forc%read_rech)
      ! -- Convert recharge to calculation (rech2calc)
        call conv_rech2calc(st_bcnd%rech_num)
    end if

    if (cama_flag) then
      if (.not. allocated(st_rive%calc%wd)) then
        allocate(st_rive%calc%wd(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%calc%wd(i) = DZERO
        end do
        !$omp end parallel do
      end if
      if (.not. allocated(st_rive%cflag%wd)) then
        allocate(st_rive%cflag%wd(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%wd(i) = 1
        end do
        !$omp end parallel do
      end if
      allocate(rive_wd(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        rive_wd(i) = DZERO
      end do
      !$omp end parallel do
      call ici_get_data("rive_wdep", rive_wd, IS_GET_OK=rivd_get)
      if (first_flag) then
        cama_noval = ici_get_get_fill_value('rive_wdep')
        if (.not. rivd_get) then
          call write_err_stop("Not get initial variables from CaMa-Flood.")
        end if
        st_riwd%etime = sta_time + real(int_cama, kind=DP)
      end if
      call conv_rive(rive_wd, st_rive%cflag%wd, st_rive%calc%wd, st_rive%num%wd)
      deallocate(rive_wd)
    end if

  end subroutine get_var

  subroutine alloc_outvar()
  !*********************************************************************************************
  ! alloc_outvar -- Allocate output variables
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (coupled_matsiro .and. mat_put .and. st_out_type%wtab /= out_type(2)) then
      ! -- Allocate water table (wtab)
        call allocate_wtab()
    end if

    if (coupled_cama .and. cama_put) then
      allocate(runoff_sum(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        runoff_sum(i) = DZERO
      end do
      !$omp end parallel do
    end if

  end subroutine alloc_outvar

  subroutine put_var(st_sol)
  !*********************************************************************************************
  ! put_var -- Put variables
  !*********************************************************************************************
    ! -- module

    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i
    real(DP), allocatable :: head_ici(:,:), wtab_dep(:)
    !-------------------------------------------------------------------------------------------
    ! the coupler gives every put the same weight, so each variable is put once at its time
    if (head_put .and. (st_step_flag%rech == 1 .or. st_step_flag%riwd == 1)) then
      allocate(head_ici(ncals,st_grid%nz))
      call change_ici_put(st_sol%head_new, head_ici)
      call ici_put_data("hyd_head", head_ici)
      deallocate(head_ici)
    end if

    if (coupled_matsiro .and. mat_put .and. st_step_flag%rech == 1) then
      allocate(wtab_dep(ncals))
      ! -- Calculate water table (wtable)
        call calc_wtable(st_sol%head_new)
      ! -- Calculate water table depth (wtab_depth)
        call calc_wtab_depth(wtable, wtab_dep)

      call ici_put_data("wtab_depth", wtab_dep(:)*len_scal)
      deallocate(wtab_dep)
    end if

    if (coupled_cama .and. cama_put) then
      ! -- Add runoff of the time step (runoff)
        call add_runoff(st_sol)
      if (st_step_flag%riwd == 1) then
        call ici_put_data("runoff_total", runoff_sum(:)/runoff_time*len_scal)
        runoff_time = DZERO
        !$omp parallel do private(i)
        do i = 1, ncals
          runoff_sum(i) = DZERO
        end do
        !$omp end parallel do
      end if
    end if

  end subroutine put_var

  subroutine add_runoff(st_sol)
  !*********************************************************************************************
  ! add_runoff -- Add water that does not stay in the ground in the time step
  !*********************************************************************************************
    ! -- module
    use calc_function, only: func_riveterm, func_laketerm, func_surfterm, func_rechterm
    use calc_function, only: add_wet_column
    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i, s
    real(DP) :: left_rech
    real(DP), allocatable :: rive_flow(:), lake_flow(:), surf_flow(:), rech_flow(:)
    !-------------------------------------------------------------------------------------------
    allocate(rive_flow(ncalc), lake_flow(ncalc), surf_flow(st_bcnd%surf_num), rech_flow(ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      rive_flow(i) = DZERO ; lake_flow(i) = DZERO ; rech_flow(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      surf_flow(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    ! -- Function river term (riveterm)
      call func_riveterm(st_sol%head_new, st_sol%rel_perm, rive_flow)
    ! -- Function lake term (laketerm)
      call func_laketerm(st_sol%head_new, st_sol%rel_perm, lake_flow)
    ! -- Function surface term (surfterm)
      call func_surfterm(st_sol%head_new, st_sol%surf_old, st_sol%rel_perm, surf_flow,&
                         st_sol%surf_rati)
    if (st_schm%geog_flow_type == 1) then
      ! -- Add flow of the deeper cells to the top cell (wet_column)
        call add_wet_column(surf_flow)
    end if
    ! -- Function recharge term (rechterm)
      call func_rechterm(st_sol%head_new, rech_flow)

    !$omp parallel
    !$omp do private(i, s)
    do i = 1, st_bcnd%rive_num
      s = st_bcnd%rive2cals(i)
      runoff_sum(s) = runoff_sum(s) - rive_flow(st_bcnd%rive2calc(i))/st_geom%area_r(s)*&
                                      st_time%delt
    end do
    !$omp end do
    !$omp do private(i, s)
    do i = 1, st_bcnd%lake_num
      s = st_bcnd%lake2cals(i)
      runoff_sum(s) = runoff_sum(s) - lake_flow(st_bcnd%lake2calc(i))/st_geom%area_r(s)*&
                                      st_time%delt
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      runoff_sum(i) = runoff_sum(i) - surf_flow(i)/st_geom%area_r(i)*st_time%delt
    end do
    !$omp end do
    ! recharge on the rivers and the lakes, and positive recharge that does not enter the ground
    !$omp do private(i, s, left_rech)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i)
      left_rech = st_forc%read_rech(i)*(st_geom%area_r(s)-st_hydr%rech_area(s))
      if (st_forc%read_rech(i) > DZERO) then
        left_rech = left_rech + st_forc%read_rech(i)*st_hydr%rech_area(s) - rech_flow(s)
      end if
      runoff_sum(s) = runoff_sum(s) + left_rech/st_geom%area_r(s)*st_time%delt
    end do
    !$omp end do
    !$omp end parallel
    runoff_time = runoff_time + st_time%delt

    deallocate(rive_flow, lake_flow, surf_flow, rech_flow)

  end subroutine add_runoff

  subroutine fin_ici()
  !*********************************************************************************************
  ! fin_ici -- Finalize ici
  !*********************************************************************************************
    ! -- module
    use ici_api, only: ici_finalize
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    call ici_finalize(.true., .false.)

  end subroutine fin_ici

  subroutine read_ici_main()
  !*********************************************************************************************
  ! read_ici_main -- Set ici mail file
  !*********************************************************************************************
    ! -- module
    use utility_module, only: open_new_rtxt, close_file
    use read_input, only: add_nml_name
    ! -- inout

    ! -- local
    integer(I4) :: ierr
    integer(I4) :: main_fnum
    character(:), allocatable :: main_file
    namelist/set_ils/my_comp, my_grid, ici_file, mat_get, mat_put, cama_get, cama_put
    !-------------------------------------------------------------------------------------------
    main_file = 'msg123.main'
    ! -- Add name list group read by this module (nml_name)
      call add_nml_name("set_ils")

    ! -- Open new read text file (new_rtxt)
      call open_new_rtxt(1, 0, main_file, "msg123 main", main_fnum)

    ierr = 0
    read(unit=main_fnum,nml=set_ils,iostat=ierr)
    if (ierr /= 0) then
      call write_err_stop("&set_ils is required for ILS but not read in msg123.main.")
    else if (my_comp == "" .or. my_grid == "" .or. ici_file == "") then
      call write_err_stop("Set my_comp, my_grid and ici_file in &set_ils.")
    end if

    call close_file(main_fnum)

  end subroutine read_ici_main

  subroutine define_grid()
  !*********************************************************************************************
  ! define_grid -- Define grid
  !*********************************************************************************************
    ! -- module
    use ici_api, only: ici_def_grid, ici_end_grid_def
    use set_cell, only: loc2unk_ij
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4), allocatable :: msg_idex(:)
    !-------------------------------------------------------------------------------------------
    allocate(msg_idex(ncals))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncals
      msg_idex(i) = 0
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, ncals
      msg_idex(i) = loc2unk_ij(i)
    end do
    !$omp end do
    !$omp end parallel

    call ici_def_grid(trim(my_grid), ncals, 1, 1, msg_idex)
    call ici_end_grid_def()

    deallocate(msg_idex, loc2unk_ij)

  end subroutine define_grid

  subroutine put_initv()
  !*********************************************************************************************
  ! put_initv -- Put initial variables
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: i
    real(DP), allocatable :: init_val(:,:), wtab_dep(:), dummy_var(:)
    !-------------------------------------------------------------------------------------------
    if (head_put) then
      allocate(init_val(ncals,st_grid%nz))
      call make_ici_put()
      call change_ici_put(st_hydr%read_init, init_val)
      call ici_put_data("hyd_head", init_val)
      deallocate(init_val)
    end if

    if (coupled_matsiro .and. mat_put) then
      allocate(wtab_dep(ncals))
      ! -- Allocate water table (wtab)
        call allocate_wtab()
      ! -- Calculate water table (wtable)
        call calc_wtable(st_hydr%read_init)
      ! -- Calculate water table depth (wtab_depth)
        call calc_wtab_depth(wtable, wtab_dep)

      call ici_put_data("wtab_depth", wtab_dep(:)*len_scal)
      ! the output routines allocate the water table again
      deallocate(wtab_dep, wtable)
    end if

    if (coupled_cama .and. cama_put) then
      allocate(dummy_var(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        dummy_var(i) = DZERO
      end do
      !$omp end parallel do
      call ici_put_data("runoff_total", dummy_var)

      deallocate(dummy_var)
    end if

  end subroutine put_initv

  subroutine get_exint()
  !*********************************************************************************************
  ! get_exint -- Get exchange interval
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (coupled_matsiro .and. mat_get) then
      int_mat = min(get_exch_int("water_input"), get_exch_int("runoff_all"),&
                    get_exch_int("runoff_base"), get_exch_int("evap_soil"),&
                    get_exch_int("evap_vegt"))

      allocate(water_in(ncals), roff_a(ncals), roff_b(ncals))
      allocate(evap_s(ncals), evap_v(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        water_in(i) = DZERO ; roff_a(i) = DZERO ; roff_b(i) = DZERO
        evap_s(i) = DZERO ; evap_v(i) = DZERO
      end do
      !$omp end parallel do
    end if

    if (coupled_cama .and. cama_get) then
      int_cama = get_exch_int("rive_wdep")
    end if

    if (min(int_mat, int_cama) == huge(0_I4)) then
      call write_err_stop("Set mat_get or cama_get to .true. in &set_ils.")
    else if (coupled_matsiro .and. mat_put .and. .not. mat_get) then
      call write_err_stop("mat_put needs mat_get in &set_ils.")
    else if (coupled_cama .and. cama_put .and. .not. cama_get) then
      call write_err_stop("cama_put needs cama_get in &set_ils.")
    end if

  end subroutine get_exint

  subroutine make_ici_put()
  !*********************************************************************************************
  ! make_ici_put -- Make for ici put
  !*********************************************************************************************
    ! -- module

    ! -- inout

    ! -- local
    integer(I4) :: i, xn, yn
    !-------------------------------------------------------------------------------------------
    allocate(xy2cals(st_grid%nx*st_grid%ny))
    !$omp parallel
    !$omp do private(i)
    do i = 1, st_grid%nx*st_grid%ny
      xy2cals(i) = 0
    end do
    !$omp end do
    !$omp do private(i, xn, yn)
    do i = 1, ncals
      call get_cals_grid(i, xn, yn)
      xy2cals(st_grid%nx*(yn-1)+xn) = i
    end do
    !$omp end do
    !$omp end parallel

  end subroutine make_ici_put

  subroutine change_ici_put(in_head, out_head)
  !*********************************************************************************************
  ! change_ici_put -- Change for ici put
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(in) :: in_head(:)
    real(DP), intent(out) :: out_head(:,:)
    ! -- local
    integer(I4) :: i, k, xn, yn, zn
    !-------------------------------------------------------------------------------------------
    ! cells without calculation keep DNOVAL
    !$omp parallel
    !$omp do private(i, k)
    do k = 1, st_grid%nz
      do i = 1, ncals
        out_head(i,k) = DNOVAL
      end do
    end do
    !$omp end do
    !$omp do private(i, xn, yn, zn)
    do i = 1, ncalc
      call get_calc_grid(i, xn, yn, zn)
      out_head(xy2cals(st_grid%nx*(yn-1)+xn),zn) = in_head(i)*len_scal + z_base
    end do
    !$omp end do
    !$omp end parallel

  end subroutine change_ici_put

  subroutine calc_infil(winpt, runofa, runofb, evapso, evapve, infilt)
  !*********************************************************************************************
  ! calc_infil -- Calculation infiltration
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(in) :: winpt(:), runofa(:), runofb(:), evapso(:), evapve(:)
    real(SP), intent(out) :: infilt(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, ncals
      if (winpt(i)/=mat_noval .and. runofa(i)/=mat_noval .and. runofb(i)/=mat_noval .and.&
          evapso(i)/=mat_noval .and. evapve(i)/=mat_noval) then
        infilt(i) = real((winpt(i)+runofa(i)-runofb(i)-evapso(i)-evapve(i))*len_scal_inv,&
                         kind=SP)
      end if
    end do
    !$omp end parallel do

  end subroutine calc_infil

  subroutine conv_rive(inwd, wdflag, outwd, wdnum)
  !*********************************************************************************************
  ! conv_rive -- Convert river
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(in) :: inwd(:)
    integer(I4), intent(inout) :: wdflag(:)
    real(DP), intent(inout) :: outwd(:)
    integer(I4), intent(out) :: wdnum
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, ncals
      if (inwd(i) /= cama_noval) then
        outwd(i) = inwd(i)*len_scal_inv
        wdflag(i) = 1
      end if
    end do
    !$omp end parallel do
    wdnum = sum(wdflag)

  end subroutine conv_rive

  subroutine calc_wtab_depth(wtab, wtab_depth)
  !*********************************************************************************************
  ! calc_wtab_depth -- Calculate water table depth
  !*********************************************************************************************
    ! -- module
    use calc_function, only: calc_wet_head

    ! -- inout
    real(DP), intent(in) :: wtab(:)
    real(DP), intent(out) :: wtab_depth(:)
    ! -- local
    integer(I4) :: i
    real(DP) :: full_dep, wet_dep, dry_dep, full_level
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncals
      wtab_depth(i) = DZERO
    end do
    !$omp end do

    if (allocated(st_hydr%surf_mean)) then
      ! mean height of the dry ground above the water, scaled to the mean elevation
      !$omp do private(i, full_dep, wet_dep, dry_dep, full_level)
      do i = 1, ncals
        wtab_depth(i) = st_hydr%surf_mean(i) - wtab(i)
        if (wtab(i) >= st_hydr%surf_bott(i)) then
          full_level = st_hydr%surf_bott(i) + st_hydr%surf_reli(i)
          ! -- Calculate head over the wet ground (wet_head)
            call calc_wet_head(i, st_hydr%surf_bott(i), full_level, DZERO, full_dep)
            call calc_wet_head(i, st_hydr%surf_bott(i), wtab(i), DZERO, wet_dep)
          dry_dep = st_hydr%surf_reli(i) - full_dep
          wtab_depth(i) = DZERO
          if (wtab(i) < full_level .and. dry_dep > DZERO) then
            wtab_depth(i) = (st_hydr%surf_mean(i)-st_hydr%surf_bott(i))*&
                            (DONE-(wtab(i)-st_hydr%surf_bott(i)-wet_dep)/dry_dep)
          end if
        end if
        wtab_depth(i) = max(wtab_depth(i), DZERO)
      end do
      !$omp end do
    else
      !$omp do private(i)
      do i = 1, ncals
        wtab_depth(i) = st_geom%surf_elev(i) - wtab(i)
        if (wtab_depth(i) < DZERO) then
          wtab_depth(i) = DZERO
        end if
      end do
      !$omp end do
    end if
    !$omp end parallel

  end subroutine calc_wtab_depth

  function get_exch_int(data_name) result(exch_int)
  !*********************************************************************************************
  ! get_exch_int -- Get exchange interval of a variable that msg gets
  !*********************************************************************************************
    ! -- module
    use ici_api, only: ici_get_get_comp_name, ici_get_get_data_name
    use ici_api, only: ici_get_exchange_interval_get
    ! -- inout
    character(*), intent(in) :: data_name
    ! -- local
    integer(I4) :: i, j, exch_int
    !-------------------------------------------------------------------------------------------
    exch_int = huge(0_I4)
    do i = 1, ici_get_num_of_configuration()
      if (ici_get_get_comp_name(i) == my_comp) then
        do j = 1, ici_get_num_of_exchange(i)
          ! the coupler adds the component numbers to the end of the name
          if (index(ici_get_get_data_name(i,j), data_name) == 1) then
            call ici_get_exchange_interval_get(trim(my_comp), trim(ici_get_get_data_name(i,j)),&
                                               exch_int)
          end if
        end do
      end if
    end do

  end function get_exch_int

  function is_put_data(data_name) result(put_flag)
  !*********************************************************************************************
  ! is_put_data -- Check whether msg puts the variable in the coupling file
  !*********************************************************************************************
    ! -- module
    use ici_api, only: ici_get_put_comp_name, ici_get_put_data_name
    ! -- inout
    character(*), intent(in) :: data_name
    ! -- local
    integer(I4) :: i, j
    logical :: put_flag
    !-------------------------------------------------------------------------------------------
    put_flag = .false.
    do i = 1, ici_get_num_of_configuration()
      if (ici_get_put_comp_name(i) == my_comp) then
        do j = 1, ici_get_num_of_exchange(i)
          put_flag = put_flag .or. index(ici_get_put_data_name(i,j), data_name) == 1
        end do
      end if
    end do

  end function is_put_data

end module ici_module

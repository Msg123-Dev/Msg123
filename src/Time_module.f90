module time_module
  ! -- modules
  use kind_module, only: I4, SP, DP
  use types_module, only: sol_set
  use constval_module, only: SZERO, DZERO, DONE, DSMAL
  use utility_module, only: st_mpi, conv_unit, gpu_run, write_logf
  use initial_module, only: st_sim, st_ctrl, st_in_type, st_rivf_type, st_lakf_type, st_seal
  use initial_module, only: st_rech, st_prec, st_evap, st_well, st_riwl, st_riwd, st_ribl
  use initial_module, only: st_ride, st_riwi, st_rile, st_ribk, st_ribt, st_lawl, st_lawd
  use initial_module, only: st_labl, st_laar, st_step_flag, st_schm, st_out_step, st_out_unit
  use initial_module, only: st_labk, st_labt, st_rfra, st_weks, st_weke, st_init
  use initial_module, only: conv_unit_sec, conv_sec_unit
  use open_file, only: st_intre, st_intpr, st_intev
  use check_condition, only: st_out_fnum
  use set_cell, only: ncalc, ncals
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use prep_calculation, only: st_time
  use assign_boundary, only: st_forc
  use set_boundary, only: st_rive, st_lake
  use check_simulation, only: count_step_flag

  implicit none
  private
  public :: enter_gpu_data, update_tstep, check_outstep, get_rest_delt, set_valexc
  integer(I4), public :: cut_num = 0
  real(DP), public :: cut_rate = DZERO

  ! -- local
  integer(I4) :: timestep_num, boundstep
  real(DP) :: next_time, prev_time, time_tol
  real(DP) :: delt_uncut
  real(DP), allocatable :: whead_new(:)

  contains

  subroutine enter_gpu_data()
  !*********************************************************************************************
  ! enter_gpu_data -- Enter arrays on the GPU
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: enter_gpu_calfun
    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
#ifdef _OPENACC
    gpu_run = st_ctrl%precon_type == 0 .and. st_ctrl%dilu_type == 1 .and. st_mpi%totn == 1
    if (gpu_run) then
      call write_logf("The Newton iteration runs on the GPU (OpenACC).")
    else
      call write_logf("The Newton iteration runs on the CPU. The GPU needs precon_type = 0 "//&
                      "and dilu_type = 1.")
    end if
    !$acc update device(st_geom, st_hydr, st_bcnd, st_forc, st_schm) if(gpu_run)
    !$acc enter data copyin(st_time, st_sim, st_ctrl) if(gpu_run)
    !$acc enter data copyin(st_geom%cell_vol, st_geom%surf_elev, st_geom%cell_top,&
    !$acc   st_geom%cell_cent, st_geom%cell_bot, st_geom%cell_down, st_hydr%read_vana,&
    !$acc   st_hydr%read_vann, st_hydr%read_resi, st_hydr%read_spst, st_hydr%read_pors,&
    !$acc   st_hydr%surf_bott, st_hydr%surf_reli, st_hydr%surf_parm, st_hydr%surf_top,&
    !$acc   st_hydr%hydf_surf, st_hydr%abyd_conn, st_hydr%hydf_conn, st_hydr%abyd_seal,&
    !$acc   st_hydr%hydf_seal, st_hydr%krpos_seal, st_bcnd%seal2calc, st_bcnd%seal2seal)&
    !$acc   if(gpu_run)
#endif
    ! -- Enter work arrays for calculate function on the GPU (gpu_calfun)
      call enter_gpu_calfun()

  end subroutine enter_gpu_data

  subroutine update_tstep(st_sol)
  !*********************************************************************************************
  ! update_tstep -- Update time step
  !*********************************************************************************************
    ! -- module
    use utility_module, only: write_err_stop
#ifdef ICI
    use ici_module, only: set_exchet, get_var
#endif
    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i, s
    !-------------------------------------------------------------------------------------------
    !$acc exit data delete(st_forc%calc_rech, st_forc%dunn_rati, st_forc%hort_fcap,&
    !$acc   st_forc%abyd_rive, st_forc%abyd_lake, st_forc%rive_head, st_forc%rive_bott,&
    !$acc   st_forc%rive_hydk, st_forc%rive_bedt, st_forc%lake_head, st_forc%lake_bott,&
    !$acc   st_forc%lake_hydk, st_forc%lake_bedt, st_forc%read_seal, st_forc%read_well,&
    !$acc   st_forc%calc_well, st_forc%well_bott, st_bcnd%rech2cals, st_bcnd%root_num,&
    !$acc   st_bcnd%well_index, st_bcnd%well_conn, st_bcnd%rive2calc, st_bcnd%lake2calc,&
    !$acc   st_hydr%abyd_well, st_hydr%well_rati, st_hydr%deri_well, st_hydr%read_rfra,&
    !$acc   st_hydr%abyd_surf, st_hydr%rech_area, st_hydr%open_top, st_hydr%open_bott,&
    !$acc   st_hydr%wcell_bott) if(gpu_run)
    ! -- Calculate next time step (nextst)
      call calc_nextst(st_sol)

    if (st_time%conv_flag .and. st_sim%sim_type == 1) then
      ! -- Set next end time (nextet)
        call set_nextet()
#ifdef ICI
      ! -- Set next exchange time (exchet)
        call set_exchet()
#endif
      ! -- Set delta time (delt)
        call set_delt()

      if (boundstep >= 1) then
#ifdef ICI
        ! -- Get variables (var)
          call get_var()
#endif
      end if
      ! -- Set next variable (nextvar)
        call set_nextvar()
    else if (st_sim%sim_type == 1) then
      ! -- Set delta time (delt)
        call set_delt()
      ! -- Set next variable (nextvar)
        call set_nextvar()
    else if (st_sim%sim_type == 0) then
      ! -- Set delta time (delt)
        call set_delt()
    end if

    if (st_time%delt < max(DSMAL, spacing(st_time%current_t)) .and. st_sim%sim_type /= -1 .and.&
        st_mpi%rank == 0) then
      call write_err_stop("Time Step is too small.")
    else if (st_sim%sim_type /= -1) then
      prev_time = st_time%current_t
      st_time%current_t = next_time
    else if (st_sim%sim_type == -1) then
      st_time%current_t = DZERO
    end if

    st_time%now_time = conv_sec_unit(st_time%current_t, st_sim%cal_fact)
    st_time%delt_inv = DONE/st_time%delt

    if (st_time%conv_flag .or. timestep_num == 0) then
      if (st_bcnd%well_num /= 0 .and. st_schm%well_head_type == 1) then
        ! -- Set virtual well head (vwell_head)
          call set_vwell_head(st_sol)
      end if
      if (st_bcnd%rech_num /= 0) then
        !$omp parallel do private(i, s)
        do i = 1, st_bcnd%rech_num
          s = st_bcnd%rech2cals(i)
          st_forc%calc_rech(i) = st_forc%read_rech(i)*st_hydr%rech_area(s)
        end do
        !$omp end parallel do
        if (st_schm%rech_geog_type == 1) then
          ! -- Change the recharge volume
            call change_recharge(st_sol)
        end if
        if (st_schm%rech_hort_type == 1 .or. st_schm%rech_dunn_type == 1) then
          ! -- Set recharge rejection at the step start (rech_step)
            call set_rech_step(st_sol)
        end if
      end if
    end if
    !$acc enter data copyin(st_forc%calc_rech, st_forc%dunn_rati, st_forc%hort_fcap,&
    !$acc   st_forc%abyd_rive, st_forc%abyd_lake, st_forc%rive_head, st_forc%rive_bott,&
    !$acc   st_forc%rive_hydk, st_forc%rive_bedt, st_forc%lake_head, st_forc%lake_bott,&
    !$acc   st_forc%lake_hydk, st_forc%lake_bedt, st_forc%read_seal, st_forc%read_well,&
    !$acc   st_forc%calc_well, st_forc%well_bott, st_bcnd%rech2cals, st_bcnd%root_num,&
    !$acc   st_bcnd%well_index, st_bcnd%well_conn, st_bcnd%rive2calc, st_bcnd%lake2calc,&
    !$acc   st_hydr%abyd_well, st_hydr%well_rati, st_hydr%deri_well, st_hydr%read_rfra,&
    !$acc   st_hydr%abyd_surf, st_hydr%rech_area, st_hydr%open_top, st_hydr%open_bott,&
    !$acc   st_hydr%wcell_bott) if(gpu_run)
    !$acc update device(st_time, st_bcnd%rech_num, st_bcnd%well_num, st_bcnd%rive_num,&
    !$acc   st_bcnd%lake_num, st_bcnd%seal_num) if(gpu_run)

  end subroutine update_tstep

  subroutine calc_nextst(st_sol)
  !*********************************************************************************************
  ! calc_nextst -- Calculate next time step
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DNOVAL
    use read_input, only: len_scal, z_base
    use calc_parameter, only: calc_srat_rperm
    use calc_function, only: set_surfw_head
#ifdef MPI_MSG
    use mpi_utility, only: bcast_val
    use mpi_write, only: write_mpi_3dbin
#else
    use write_module, only: write_3dbin, write_header_bin
#endif
    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i
    integer(I4), allocatable :: calc2calc(:)
    real(DP), save :: resi_time
    real(DP), allocatable :: cell_srat(:)
    !-------------------------------------------------------------------------------------------
    if (st_time%current_t == DZERO) then
      timestep_num = 0 ; boundstep = 0 ; delt_uncut = DZERO ; resi_time = DZERO
      time_tol = max(st_sim%min_step, DSMAL, spacing(st_sim%end_time))
      if (st_sim%sim_type == -1) then
        st_time%delt = DNOVAL
      else if (st_sim%res_type == 1 .and. st_init%rest_delt > DZERO) then
        st_time%delt = st_init%rest_delt
      else
        st_time%delt = st_sim%ini_step
      end if

      allocate(cell_srat(ncalc), calc2calc(ncalc))
      !$omp parallel do private(i)
      do i = 1, ncalc
        cell_srat(i) = DZERO
        calc2calc(i) = 0
      end do
      !$omp end parallel do
      ! -- Calculate saturation and relative permeability (srat_rperm)
        call calc_srat_rperm(ncalc, st_forc%read_head, cell_srat, st_sol%rel_perm,&
                             st_sol%stor_old)
      !$omp parallel
      !$omp do private(i)
      do i = 1, ncalc
        st_sol%head_old(i) = st_forc%read_head(i) ; st_sol%head_new(i) = st_forc%read_head(i)
        st_sol%srat_new(i) = cell_srat(i) ; st_sol%stor_new(i) = st_sol%stor_old(i)
        calc2calc(i) = i
      end do
      !$omp end do

      !$omp do private(i)
      do i = 1, ncals
        st_sol%surf_head(i) = st_forc%read_head(i)
      end do
      !$omp end do
      !$omp end parallel

      if (st_sim%res_type >= 1) then
        ! -- Set surface water level from the restart head (surfw_head)
          call set_surfw_head(st_forc%read_head, st_sol%surf_head)
      end if

      deallocate(cell_srat)

      if (st_sim%sim_type /= -1) then
        deallocate(st_forc%read_head)
      end if

      !$omp parallel do private(i)
      do i = 1, ncals
        st_sol%surf_old(i) = st_sol%surf_head(i)
      end do
      !$omp end parallel do

      if (st_sim%res_type >= 1) then
        st_time%current_t = st_init%rest_time
      end if

      st_time%now_time = conv_sec_unit(st_time%current_t, st_sim%cal_fact)

      if (st_sim%res_type >= 1 .and. st_sim%sim_type == 1) then
        ! -- Set step flag of ended input (rest_flag)
          call set_rest_flag()
        ! -- Set next end time (nextet)
          call set_nextet()
      end if

#ifdef MPI_MSG
      ! -- Write MPI 3D binary file (mpi_3dbin)
        call write_mpi_3dbin(st_out_fnum%head, ncalc, calc2calc, len_scal, st_sol%head_new,&
                             real(st_time%now_time, kind=SP), z_base)
#else
      ! -- Write header binary file (header_bin)
        call write_header_bin(st_out_fnum%head, real(st_time%now_time, kind=SP))
      ! -- Write 3D binary file (3dbin)
        call write_3dbin(st_out_fnum%head, ncalc, calc2calc, len_scal, st_sol%head_new, z_base)
#endif
      deallocate(calc2calc)

    else if (st_sim%sim_type >= 0) then
      if (st_time%conv_flag) then
        timestep_num = timestep_num + 1

        if (st_mpi%rank == 0) then
          ! -- Write boundary change information
            call write_bound_change(boundstep)
        end if
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Bcast scalar value (val)
            call bcast_val(boundstep, "boundary change number")
        end if
#endif
        if (boundstep >= 1) then
          st_time%inter_time = st_time%current_t - resi_time
          resi_time = DZERO
          if (st_sim%sim_type == 1) then
            ! -- Set next date (date)
              call set_date(st_time%inter_time, st_time%now_date, resi_time)
          end if
          resi_time = st_time%current_t - resi_time
        end if
        ! -- Get next delta time (next_delt)
          st_time%delt = get_next_delt(boundstep, st_sol%stor_new, st_sol%stor_old)
        delt_uncut = DZERO

        ! -- Set value exchange (valexc)
          call set_valexc(ncalc, st_sol%head_new, st_sol%head_old)
          call set_valexc(ncalc, st_sol%stor_new, st_sol%stor_old)
          call set_valexc(ncals, st_sol%surf_head, st_sol%surf_old)
      else
        st_time%current_t = prev_time ; delt_uncut = DZERO
        st_time%delt = st_time%delt*st_sim%dec_fact
        ! -- Set value exchange (valexc)
          call set_valexc(ncalc, st_sol%head_old, st_sol%head_new)
          call set_valexc(ncalc, st_sol%stor_old, st_sol%stor_new)
          call set_valexc(ncals, st_sol%surf_old, st_sol%surf_head)
        if (st_sim%sim_type == 1) then
          ! -- Reset stepflag (stepf)
            call reset_stepf()
        end if
      end if
    else if (st_sim%sim_type == -1) then
      ! -- Set value exchange (valexc)
        call set_valexc(ncalc, st_sol%head_new, st_sol%head_old)
        call set_valexc(ncalc, st_sol%stor_new, st_sol%stor_old)
    end if

    next_time = st_time%current_t + st_time%delt

  end subroutine calc_nextst

  subroutine set_rest_flag()
  !*********************************************************************************************
  ! set_rest_flag -- Set step flag of input ended by restart time
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    st_step_flag%seal = merge(1, 0, st_seal%etime <= st_init%rest_time)
    st_step_flag%rech = merge(1, 0, st_rech%etime <= st_init%rest_time)
    st_step_flag%well = merge(1, 0, st_well%etime <= st_init%rest_time)
    st_step_flag%prec = merge(1, 0, st_prec%etime <= st_init%rest_time)
    st_step_flag%evap = merge(1, 0, st_evap%etime <= st_init%rest_time)
    st_step_flag%riwl = merge(1, 0, st_riwl%etime <= st_init%rest_time)
    st_step_flag%riwd = merge(1, 0, st_riwd%etime <= st_init%rest_time)
    st_step_flag%ribl = merge(1, 0, st_ribl%etime <= st_init%rest_time)
    st_step_flag%ride = merge(1, 0, st_ride%etime <= st_init%rest_time)
    st_step_flag%riwi = merge(1, 0, st_riwi%etime <= st_init%rest_time)
    st_step_flag%rile = merge(1, 0, st_rile%etime <= st_init%rest_time)
    st_step_flag%ribk = merge(1, 0, st_ribk%etime <= st_init%rest_time)
    st_step_flag%ribt = merge(1, 0, st_ribt%etime <= st_init%rest_time)
    st_step_flag%lawl = merge(1, 0, st_lawl%etime <= st_init%rest_time)
    st_step_flag%lawd = merge(1, 0, st_lawd%etime <= st_init%rest_time)
    st_step_flag%labl = merge(1, 0, st_labl%etime <= st_init%rest_time)
    st_step_flag%laar = merge(1, 0, st_laar%etime <= st_init%rest_time)
    st_step_flag%labk = merge(1, 0, st_labk%etime <= st_init%rest_time)
    st_step_flag%labt = merge(1, 0, st_labt%etime <= st_init%rest_time)
    st_step_flag%rfra = merge(1, 0, st_rfra%etime <= st_init%rest_time)
    st_step_flag%weks = merge(1, 0, st_weks%etime <= st_init%rest_time)
    st_step_flag%weke = merge(1, 0, st_weke%etime <= st_init%rest_time)

  end subroutine set_rest_flag

  subroutine set_nextet()
  !*********************************************************************************************
  ! set_nextet -- Set next end time
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DINFI
    use initial_module, only: in_type
    use read_module, only: read_next, read_intn
    use open_file, only: st_intse, st_intwe
#ifdef MPI_MSG
    use mpi_read, only: set_real4_fview
    use set_boundary, only: bfview, rfview, lfview
#endif
    ! -- inout

    ! -- local
    integer(I4) :: ierr
#ifdef MPI_MSG
    integer(I4) :: type_bin(2)
#endif
    character(:), allocatable :: bound_name, err_mes
    character(32) :: str_time
    !-------------------------------------------------------------------------------------------
    allocate(character(0) :: err_mes, bound_name)
    ierr = 0 ; str_time = "" ; err_mes = "" ; bound_name = ""
#ifdef MPI_MSG
    type_bin(:) = [in_type(4), in_type(6)]
#endif
    if (st_step_flag%seal == 1) then
      bound_name = "sea level"
      if (st_in_type%seal /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%seal, st_seal%fnum, st_seal%multi, bound_name,&
                         st_seal%totn, st_step_flag%seal, st_seal%etime, ierr)
      else if (st_in_type%seal == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_intse%type, st_intse%fnum, st_seal%multi, st_intse%step,&
                         bound_name, st_seal%fnum, st_step_flag%seal, ierr, st_seal%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_intse%type == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_seal%fnum, bfview%seal, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%seal = 0
        st_seal%etime = DINFI
      else
        deallocate(st_forc%read_seal)
      end if
    end if

    if (st_step_flag%rech == 1) then
      bound_name = "recharge"
      if (st_in_type%rech /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%rech, st_rech%fnum, st_rech%multi, bound_name,&
                         st_rech%totn, st_step_flag%rech, st_rech%etime, ierr)
      else if (st_in_type%rech == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_intre%type, st_intre%fnum, st_rech%multi, st_intre%step,&
                         bound_name, st_rech%fnum, st_step_flag%rech, ierr, st_rech%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_intre%type == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_rech%fnum, bfview%rech, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%rech = 0
        st_rech%etime = DINFI
      else
        deallocate(st_forc%read_rech, st_bcnd%rech2cals, st_forc%calc_rech)
      end if
    end if

    if (st_step_flag%well == 1) then
      bound_name = "well"
      if (st_in_type%well /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%well, st_well%fnum, st_well%multi, bound_name,&
                         st_well%totn, st_step_flag%well, st_well%etime, ierr)
      else if (st_in_type%well == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_intwe%type, st_intwe%fnum, st_well%multi, st_intwe%step,&
                         bound_name, st_well%fnum, st_step_flag%well, ierr, st_well%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_intwe%type == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_well%fnum, bfview%well, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%well = 0
        st_well%etime = DINFI
      end if
    end if

    if (st_step_flag%weks == 1) then
      bound_name = "well start layer"
      ! -- Read next time (next)
        call read_next(st_in_type%weks, st_weks%fnum, st_weks%multi, bound_name, st_weks%totn,&
                       st_step_flag%weks, st_weks%etime, ierr)
      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%weks = 0
        st_weks%etime = DINFI
      end if
    end if

    if (st_step_flag%weke == 1) then
      bound_name = "well end layer"
      ! -- Read next time (next)
        call read_next(st_in_type%weke, st_weke%fnum, st_weke%multi, bound_name, st_weke%totn,&
                       st_step_flag%weke, st_weke%etime, ierr)
      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%weke = 0
        st_weke%etime = DINFI
      end if
    end if

    if (max(st_step_flag%well, st_step_flag%weks, st_step_flag%weke) == 1) then
      deallocate(st_forc%read_well, st_forc%calc_well, st_forc%well_top, st_forc%well_bott,&
                 st_bcnd%well_index, st_bcnd%well_conn)
      if (st_bcnd%well_num /= 0) then
        deallocate(st_hydr%abyd_well, st_hydr%well_rati, st_hydr%deri_well, st_hydr%open_top,&
                   st_hydr%open_bott, st_hydr%wcell_bott)
      end if
    end if

    if (st_step_flag%prec == 1) then
      bound_name = "precipitation"
      if (st_in_type%prec /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%prec, st_prec%fnum, st_prec%multi, bound_name,&
                         st_prec%totn, st_step_flag%prec, st_prec%etime, ierr)
      else if (st_in_type%prec == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_intpr%type, st_intpr%fnum, st_prec%multi, st_intpr%step,&
                         bound_name, st_prec%fnum, st_step_flag%prec, ierr, st_prec%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_intpr%type == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_prec%fnum, bfview%prec, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%prec = 0
        st_prec%etime = DINFI
      else
        if (allocated(st_forc%read_prec)) then
          deallocate(st_forc%read_prec)
        end if
      end if
    end if

    if (st_step_flag%evap == 1) then
      bound_name = "evapotranspiration"
      if (st_in_type%evap /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%evap, st_evap%fnum, st_evap%multi, bound_name,&
                         st_evap%totn, st_step_flag%evap, st_evap%etime, ierr)
      else if (st_in_type%evap == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_intev%type, st_intev%fnum, st_evap%multi, st_intev%step,&
                         bound_name, st_evap%fnum, st_step_flag%evap, ierr, st_evap%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_intev%type == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_evap%fnum, bfview%evap, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%evap = 0
        st_evap%etime = DINFI
      else
        if (allocated(st_forc%read_evap)) then
          deallocate(st_forc%read_evap)
        end if
      end if
    end if

    if (st_step_flag%riwl == 1) then
      bound_name = "river water level"
      if (st_rivf_type%wlev /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%wlev, st_riwl%fnum, st_riwl%multi, bound_name,&
                         st_riwl%totn, st_step_flag%riwl, st_riwl%etime, ierr)
      else if (st_rivf_type%wlev == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_riwl%inttype, st_riwl%intfnum, st_riwl%multi, st_riwl%intstep,&
                         bound_name, st_riwl%fnum, st_step_flag%riwl, ierr, st_riwl%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_riwl%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_riwl%fnum, rfview%wl, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%riwl = 0
        st_riwl%etime = DINFI
      else
        deallocate(st_rive%cflag%wl, st_rive%calc%wl)
      end if
    end if

    if (st_step_flag%riwd == 1) then
      bound_name = "river water depth"
      if (st_rivf_type%wdep /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%wdep, st_riwd%fnum, st_riwd%multi, bound_name,&
                         st_riwd%totn, st_step_flag%riwd, st_riwd%etime, ierr)
      else if (st_rivf_type%wdep == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_riwd%inttype, st_riwd%intfnum, st_riwd%multi, st_riwd%intstep,&
                         bound_name, st_riwd%fnum, st_step_flag%riwd, ierr, st_riwd%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_riwd%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_riwd%fnum, rfview%wd, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%riwd = 0
        st_riwd%etime = DINFI
      else
        if (allocated(st_rive%calc%wd)) then
          deallocate(st_rive%cflag%wd, st_rive%calc%wd)
        end if
      end if
    end if

    if (st_step_flag%ribl == 1) then
      bound_name = "river bottom level"
      if (st_rivf_type%blev /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%blev, st_ribl%fnum, st_ribl%multi, bound_name,&
                         st_ribl%totn, st_step_flag%ribl, st_ribl%etime, ierr)
      else if (st_rivf_type%blev == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_ribl%inttype, st_ribl%intfnum, st_ribl%multi, st_ribl%intstep,&
                         bound_name, st_ribl%fnum, st_step_flag%ribl, ierr, st_ribl%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_ribl%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_ribl%fnum, rfview%bl, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%ribl = 0
        st_ribl%etime = DINFI
      else
        deallocate(st_rive%cflag%bl, st_rive%calc%bl)
      end if
    end if

    if (st_step_flag%ride == 1) then
      bound_name = "river depth"
      if (st_rivf_type%dept /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%dept, st_ride%fnum, st_ride%multi, bound_name,&
                         st_ride%totn, st_step_flag%ride, st_ride%etime, ierr)
      else if (st_rivf_type%dept == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_ride%inttype, st_ride%intfnum, st_ride%multi, st_ride%intstep,&
                         bound_name, st_ride%fnum, st_step_flag%ride, ierr, st_ride%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_ride%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_ride%fnum, rfview%de, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%ride = 0
        st_ride%etime = DINFI
      else
        if (allocated(st_rive%calc%de)) then
          deallocate(st_rive%cflag%de, st_rive%calc%de)
        end if
      end if
    end if

    if (st_step_flag%riwi == 1) then
      bound_name = "river width"
      if (st_rivf_type%widt /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%widt, st_riwi%fnum, st_riwi%multi, bound_name,&
                         st_riwi%totn, st_step_flag%riwi, st_riwi%etime, ierr)
      else if (st_rivf_type%widt == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_riwi%inttype, st_riwi%intfnum, st_riwi%multi, st_riwi%intstep,&
                         bound_name, st_riwi%fnum, st_step_flag%riwi, ierr, st_riwi%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_riwi%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_riwi%fnum, rfview%wi, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%riwi = 0
        st_riwi%etime = DINFI
      else
        if (allocated(st_rive%calc%wi)) then
          deallocate(st_rive%cflag%wi, st_rive%calc%wi)
        end if
      end if
    end if

    if (st_step_flag%rile == 1) then
      bound_name = "river length"
      if (st_rivf_type%leng /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%leng, st_rile%fnum, st_rile%multi, bound_name,&
                         st_rile%totn, st_step_flag%rile, st_rile%etime, ierr)
      else if (st_rivf_type%leng == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_rile%inttype, st_rile%intfnum, st_rile%multi, st_rile%intstep,&
                         bound_name, st_rile%fnum, st_step_flag%rile, ierr, st_rile%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_rile%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_rile%fnum, rfview%le, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%rile = 0
        st_rile%etime = DINFI
      else
        if (allocated(st_rive%calc%le)) then
          deallocate(st_rive%cflag%le, st_rive%calc%le)
        end if
      end if
    end if

    if (st_step_flag%ribk == 1) then
      bound_name = "river bed conductivity"
      if (st_rivf_type%bedk /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%bedk, st_ribk%fnum, st_ribk%multi, bound_name,&
                         st_ribk%totn, st_step_flag%ribk, st_ribk%etime, ierr)
      else if (st_rivf_type%bedk == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_ribk%inttype, st_ribk%intfnum, st_ribk%multi, st_ribk%intstep,&
                         bound_name, st_ribk%fnum, st_step_flag%ribk, ierr, st_ribk%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_ribk%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_ribk%fnum, rfview%bk, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%ribk = 0
        st_ribk%etime = DINFI
      else
        if (allocated(st_rive%calc%bk)) then
          deallocate(st_rive%cflag%bk, st_rive%calc%bk)
        end if
      end if
    end if

    if (st_step_flag%ribt == 1) then
      bound_name = "river bed thickness"
      if (st_rivf_type%bedt /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_rivf_type%bedt, st_ribt%fnum, st_ribt%multi, bound_name,&
                         st_ribt%totn, st_step_flag%ribt, st_ribt%etime, ierr)
      else if (st_rivf_type%bedt == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_ribt%inttype, st_ribt%intfnum, st_ribt%multi, st_ribt%intstep,&
                         bound_name, st_ribt%fnum, st_step_flag%ribt, ierr, st_ribt%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_ribt%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_ribt%fnum, rfview%bt, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%ribt = 0
        st_ribt%etime = DINFI
      else
        if (allocated(st_rive%calc%bt)) then
          deallocate(st_rive%cflag%bt, st_rive%calc%bt)
        end if
      end if
    end if

    if (st_step_flag%lawl == 1) then
      bound_name = "lake water level"
      if (st_lakf_type%wlev /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%wlev, st_lawl%fnum, st_lawl%multi, bound_name,&
                         st_lawl%totn, st_step_flag%lawl, st_lawl%etime, ierr)
      else if (st_lakf_type%wlev == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_lawl%inttype, st_lawl%intfnum, st_lawl%multi, st_lawl%intstep,&
                         bound_name, st_lawl%fnum, st_step_flag%lawl, ierr, st_lawl%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_lawl%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_lawl%fnum, lfview%wl, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%lawl = 0
        st_lawl%etime = DINFI
      else
        deallocate(st_lake%cflag%wl, st_lake%calc%wl)
      end if
    end if

    if (st_step_flag%lawd == 1) then
      bound_name = "lake water depth"
      if (st_lakf_type%wdep /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%wdep, st_lawd%fnum, st_lawd%multi, bound_name,&
                         st_lawd%totn, st_step_flag%lawd, st_lawd%etime, ierr)
      else if (st_lakf_type%wdep == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_lawd%inttype, st_lawd%intfnum, st_lawd%multi, st_lawd%intstep,&
                         bound_name, st_lawd%fnum, st_step_flag%lawd, ierr, st_lawd%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_lawd%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_lawd%fnum, lfview%wd, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%lawd = 0
        st_lawd%etime = DINFI
      else
        if (allocated(st_lake%calc%wd)) then
          deallocate(st_lake%cflag%wd, st_lake%calc%wd)
        end if
      end if
    end if

    if (st_step_flag%labl == 1) then
      bound_name = "lake bottom level"
      if (st_lakf_type%blev /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%blev, st_labl%fnum, st_labl%multi, bound_name,&
                         st_labl%totn, st_step_flag%labl, st_labl%etime, ierr)
      else if (st_lakf_type%blev == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_labl%inttype, st_labl%intfnum, st_labl%multi, st_labl%intstep,&
                         bound_name, st_labl%fnum, st_step_flag%labl, ierr, st_labl%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_labl%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_labl%fnum, lfview%bl, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%labl = 0
        st_labl%etime = DINFI
      else
        deallocate(st_lake%cflag%bl, st_lake%calc%bl)
      end if
    end if

    if (st_step_flag%laar == 1) then
      bound_name = "lake area"
      if (st_lakf_type%area /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%area, st_laar%fnum, st_laar%multi, bound_name,&
                         st_laar%totn, st_step_flag%laar, st_laar%etime, ierr)
      else if (st_lakf_type%area == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_laar%inttype, st_laar%intfnum, st_laar%multi, st_laar%intstep,&
                         bound_name, st_laar%fnum, st_step_flag%laar, ierr, st_laar%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_laar%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_laar%fnum, lfview%ar, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%laar = 0
        st_laar%etime = DINFI
      else
        if (allocated(st_lake%calc%ar)) then
          deallocate(st_lake%cflag%ar, st_lake%calc%ar)
        end if
      end if
    end if

    if (st_step_flag%labk == 1) then
      bound_name = "lake bed conductivity"
      if (st_lakf_type%bedk /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%bedk, st_labk%fnum, st_labk%multi, bound_name,&
                         st_labk%totn, st_step_flag%labk, st_labk%etime, ierr)
      else if (st_lakf_type%bedk == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_labk%inttype, st_labk%intfnum, st_labk%multi, st_labk%intstep,&
                         bound_name, st_labk%fnum, st_step_flag%labk, ierr, st_labk%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_labk%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_labk%fnum, lfview%bk, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%labk = 0
        st_labk%etime = DINFI
      else
        if (allocated(st_lake%calc%bk)) then
          deallocate(st_lake%cflag%bk, st_lake%calc%bk)
        end if
      end if
    end if

    if (st_step_flag%labt == 1) then
      bound_name = "lake bed thickness"
      if (st_lakf_type%bedt /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_lakf_type%bedt, st_labt%fnum, st_labt%multi, bound_name,&
                         st_labt%totn, st_step_flag%labt, st_labt%etime, ierr)
      else if (st_lakf_type%bedt == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_labt%inttype, st_labt%intfnum, st_labt%multi, st_labt%intstep,&
                         bound_name, st_labt%fnum, st_step_flag%labt, ierr, st_labt%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_labt%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_labt%fnum, lfview%bt, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%labt = 0
        st_labt%etime = DINFI
      else
        if (allocated(st_lake%calc%bt)) then
          deallocate(st_lake%cflag%bt, st_lake%calc%bt)
        end if
      end if
    end if

    if (st_step_flag%rfra == 1) then
      bound_name = "root fraction"
      if (st_in_type%rfra /= in_type(7)) then
        ! -- Read next time (next)
          call read_next(st_in_type%rfra, st_rfra%fnum, st_rfra%multi, bound_name,&
                         st_rfra%totn, st_step_flag%rfra, st_rfra%etime, ierr)
      else if (st_in_type%rfra == in_type(7)) then
        ! -- Read next time for time interval file (intn)
          call read_intn(st_rfra%inttype, st_rfra%intfnum, st_rfra%multi, st_rfra%intstep,&
                         bound_name, st_rfra%fnum, st_step_flag%rfra, ierr, st_rfra%etime)
#ifdef MPI_MSG
        if (ierr == 0 .and. any(st_rfra%inttype == type_bin(:))) then
          ! -- Set real4 file view (real4_fview)
            call set_real4_fview(st_rfra%fnum, bfview%rfra, bound_name)
        end if
#endif
      end if

      if (ierr /= 0) then
        if (st_mpi%rank == 0) then
          write(str_time,'(f0.3)') st_time%now_time
          err_mes = "Read final time step "//bound_name//" file at "//trim(str_time)//&
                    trim(st_sim%cal_unit)
          call write_logf(err_mes)
        end if
        st_step_flag%rfra = 0
        st_rfra%etime = DINFI
      end if
    end if

    if (allocated(bound_name)) then
      deallocate(bound_name)
    end if

  end subroutine set_nextet

  subroutine set_delt()
  !*********************************************************************************************
  ! set_delt -- Set delta time
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    real(DP) :: min_step, min_outtime
    logical :: endout_flag
    !-------------------------------------------------------------------------------------------
    min_step = min(st_rech%etime, st_well%etime, st_seal%etime, st_prec%etime, st_evap%etime,&
                   st_riwl%etime, st_riwd%etime, st_ribl%etime, st_ride%etime, st_riwi%etime,&
                   st_rile%etime, st_ribk%etime, st_ribt%etime, st_lawl%etime, st_lawd%etime,&
                   st_labl%etime, st_laar%etime, st_labk%etime, st_labt%etime, st_rfra%etime,&
                   st_weks%etime, st_weke%etime)
    endout_flag = min_step /= st_sim%end_time
    if (min_step <= st_time%current_t) then
      min_step = st_sim%end_time
    end if
    min_step = min(min_step, st_sim%end_time)

    min_outtime = st_sim%end_time
    if (st_sim%sim_type == 0 .or. st_ctrl%outstep_type == 1) then
      min_outtime = min(get_nextout(st_out_step%head, st_out_unit%head),&
                        get_nextout(st_out_step%rest, st_out_unit%rest),&
                        get_nextout(st_out_step%srat, st_out_unit%srat),&
                        get_nextout(st_out_step%wtab, st_out_unit%wtab),&
                        get_nextout(st_out_step%mass, st_out_unit%mass),&
                        get_nextout(st_out_step%velc, st_out_unit%velc),&
                        get_nextout(st_out_step%rivr, st_out_unit%rivr),&
                        get_nextout(st_out_step%lakr, st_out_unit%lakr),&
                        get_nextout(st_out_step%sufr, st_out_unit%sufr),&
                        get_nextout(st_out_step%dunr, st_out_unit%dunr),&
                        get_nextout(st_out_step%horr, st_out_unit%horr),&
                        get_nextout(st_out_step%seal, st_out_unit%seal),&
                        get_nextout(st_out_step%well, st_out_unit%well),&
                        get_nextout(st_out_step%rech, st_out_unit%rech))
    end if

    if (st_time%delt > st_sim%max_step) then
      st_time%delt = st_sim%max_step
    end if
    next_time = st_time%current_t + st_time%delt

    if (min_outtime < min_step - time_tol .and. next_time > min_outtime - time_tol) then
      delt_uncut = st_time%delt
      st_time%delt = min_outtime - st_time%current_t
      next_time = min_outtime
    else if (next_time > min_step - time_tol) then
      if (min_step == st_sim%end_time .and. endout_flag) then
        delt_uncut = st_time%delt
      end if
      st_time%delt = min_step - st_time%current_t
      next_time = min_step
    end if

  end subroutine set_delt

  subroutine set_nextvar()
  !*********************************************************************************************
  ! set_nextvar -- Set next variable
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: SNOVAL
    use check_condition, only: check_input_nan
    use set_condition, only: set_srabyd, set_chabyd, check_surfw_area, set_wellconn
    use assign_boundary, only: assign_sealv, assign_surfbv, assign_wellv, assign_rilav
    use assign_boundary, only: assign_rfrav
    use calc_boundary, only: calc_reprev, conv_rech2calc, count_rivecalc, count_lakecalc
    use calc_boundary, only: calc_rivea
    use set_boundary, only: set_rive_bed, update_rive_wblevel, update_lake_wblevel, rech_reprev
    use set_boundary, only: set_lake_bed, set_rech_root
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4) :: prec_stepflag, evap_stepflag, rive_stepflag, lake_stepflag, root_stepflag
    integer(I4) :: rive_aflag
    real(DP), allocatable :: temp_area(:)
    !-------------------------------------------------------------------------------------------
    if (st_step_flag%seal == 1) then
      ! -- Assign sea level value (sealv)
        call assign_sealv(st_in_type%seal)
      if (allocated(st_forc%read_seal)) then
        ! -- Check input nan (input_nan)
          call check_input_nan(st_forc%read_seal, "sea level", st_time%now_time)
      end if

      st_step_flag%seal = 0
    end if

    if (st_seal%etime == next_time) then
      st_step_flag%seal = 1
    end if

    root_stepflag = 0

    if (st_step_flag%rech == 1) then
      if (st_in_type%rech >= 0) then
        allocate(st_bcnd%rech_cflag(ncals), st_forc%read_rech(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_bcnd%rech_cflag(i) = 0
          st_forc%read_rech(i) = SNOVAL
        end do
        !$omp end parallel do
        ! -- Assign recharge value
          call assign_surfbv(st_in_type%rech, st_intre%type, st_rech, st_bcnd%rech_num,&
                             st_bcnd%rech_cflag, st_forc%read_rech)
        ! -- Check input nan (input_nan)
          call check_input_nan(st_forc%read_rech, "recharge", st_time%now_time)

        call conv_rech2calc(st_bcnd%rech_num)
      end if

      st_step_flag%rech = 0 ; root_stepflag = root_stepflag + 1
    end if
    if (st_rech%etime == next_time) then
      st_step_flag%rech = 1
    end if

    if (max(st_step_flag%well, st_step_flag%weks, st_step_flag%weke) == 1) then
      ! -- Assign well value (wellv)
        call assign_wellv(st_in_type%well, st_in_type%weks, st_in_type%weke, st_bcnd%well_num)
      if (allocated(st_forc%read_well)) then
        ! -- Check input nan (input_nan)
          call check_input_nan(st_forc%read_well, "well", st_time%now_time)
      end if

      st_step_flag%well = 0 ; st_step_flag%weks = 0 ; st_step_flag%weke = 0
      if (st_bcnd%well_num /= 0) then
        ! -- Set well connectivity (wellconn)
          call set_wellconn(st_bcnd%well_num, st_hydr%read_hydx, st_hydr%read_hydy)
      end if
    end if

    if (st_well%etime == next_time) then
      st_step_flag%well = 1
    end if
    if (st_weks%etime == next_time) then
      st_step_flag%weks = 1
    end if
    if (st_weke%etime == next_time) then
      st_step_flag%weke = 1
    end if

    prec_stepflag = 0

    if (st_step_flag%prec == 1) then
      allocate(st_bcnd%prec_cflag(ncals), st_forc%read_prec(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_bcnd%prec_cflag(i) = 0
        st_forc%read_prec(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign precipitation value
        call assign_surfbv(st_in_type%prec, st_intpr%type, st_prec, st_bcnd%prec_num,&
                           st_bcnd%prec_cflag, st_forc%read_prec)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_prec, "precipitation", st_time%now_time)
      prec_stepflag = prec_stepflag + 1
      deallocate(st_bcnd%prec_cflag)

      st_step_flag%prec = 0
    end if
    if (st_prec%etime == next_time) then
      st_step_flag%prec = 1
    end if

    evap_stepflag = 0

    if (st_step_flag%evap == 1) then
      allocate(st_bcnd%evap_cflag(ncals), st_forc%read_evap(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_bcnd%evap_cflag(i) = 0
        st_forc%read_evap(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign evapotranspiration value
        call assign_surfbv(st_in_type%evap, st_intev%type, st_evap, st_bcnd%evap_num,&
                           st_bcnd%evap_cflag, st_forc%read_evap)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_evap, "evapotranspiration", st_time%now_time)
      evap_stepflag = evap_stepflag + 1
      deallocate(st_bcnd%evap_cflag)

      st_step_flag%evap = 0
    end if
    if (st_evap%etime == next_time) then
      st_step_flag%evap = 1
    end if

    if (rech_reprev .and. (prec_stepflag /= 0 .or. evap_stepflag /= 0)) then
      deallocate(st_forc%read_rech, st_bcnd%rech2cals, st_forc%calc_rech)
      ! -- Calculate recharge from precipitation and evapotranspiration (reprev)
        call calc_reprev(st_bcnd%rech_num)
      call conv_rech2calc(st_bcnd%rech_num)
      root_stepflag = root_stepflag + 1
    end if

    if (st_step_flag%rfra == 1) then
      ! -- Assign root fraction value (rfrav)
        call assign_rfrav(st_in_type%rfra)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_hydr%read_rfra, "root fraction", st_time%now_time)

      st_step_flag%rfra = 0 ; root_stepflag = root_stepflag + 1
    end if
    if (st_rfra%etime == next_time) then
      st_step_flag%rfra = 1
    end if

    rive_stepflag = 0 ; rive_aflag = 0

    if (st_step_flag%riwl == 1) then
      allocate(st_rive%cflag%wl(ncals), st_rive%calc%wl(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%wl(i) = 0
        st_rive%calc%wl(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river water level value
        call assign_rilav(st_rivf_type%wlev, 2, st_riwl, st_rive%num%wl, st_rive%cflag%wl,&
                          st_rive%calc%wl)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%wl, "river water level", st_time%now_time)

      st_step_flag%riwl = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_riwl%etime == next_time) then
      st_step_flag%riwl = 1
    end if

    if (st_step_flag%ribl == 1) then
      allocate(st_rive%cflag%bl(ncals), st_rive%calc%bl(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%bl(i) = 0
        st_rive%calc%bl(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river bottom level value
        call assign_rilav(st_rivf_type%blev, 2, st_ribl, st_rive%num%bl, st_rive%cflag%bl,&
                          st_rive%calc%bl)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%bl, "river bottom level", st_time%now_time)

      st_step_flag%ribl = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_ribl%etime == next_time) then
      st_step_flag%ribl = 1
    end if

    if (st_step_flag%ride == 1) then
      if (st_rivf_type%dept > 0) then
        allocate(st_rive%cflag%de(ncals), st_rive%calc%de(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%de(i) = 0
          st_rive%calc%de(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river depth value
        call assign_rilav(st_rivf_type%dept, 0, st_ride, st_rive%num%de, st_rive%cflag%de,&
                          st_rive%calc%de)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%de, "river depth", st_time%now_time)

      st_step_flag%ride = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_ride%etime == next_time) then
      st_step_flag%ride = 1
    end if

    if (st_step_flag%riwd == 1) then
      if (st_rivf_type%wdep > 0) then
        allocate(st_rive%cflag%wd(ncals), st_rive%calc%wd(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%wd(i) = 0
          st_rive%calc%wd(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river water depth value
        call assign_rilav(st_rivf_type%wdep, 0, st_riwd, st_rive%num%wd, st_rive%cflag%wd,&
                          st_rive%calc%wd)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%wd, "river water depth", st_time%now_time)

      st_step_flag%riwd = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_riwd%etime == next_time) then
      st_step_flag%riwd = 1
    end if

    if (st_step_flag%riwi == 1) then
      if (st_rivf_type%widt > 0) then
        allocate(st_rive%cflag%wi(ncals), st_rive%calc%wi(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%wi(i) = 0
          st_rive%calc%wi(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river width value
        call assign_rilav(st_rivf_type%widt, 0, st_riwi, st_rive%num%wi, st_rive%cflag%wi,&
                          st_rive%calc%wi)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%wi, "river width", st_time%now_time)

      st_step_flag%riwi = 0 ; rive_aflag = rive_aflag + 1 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_riwi%etime == next_time) then
      st_step_flag%riwi = 1
    end if

    if (st_step_flag%rile == 1) then
      if (st_rivf_type%leng > 0) then
        allocate(st_rive%cflag%le(ncals), st_rive%calc%le(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%le(i) = 0
          st_rive%calc%le(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river length value
        call assign_rilav(st_rivf_type%leng, 0, st_rile, st_rive%num%le, st_rive%cflag%le,&
                          st_rive%calc%le)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%le, "river length", st_time%now_time)

      st_step_flag%rile = 0 ; rive_aflag = rive_aflag + 1 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_rile%etime == next_time) then
      st_step_flag%rile = 1
    end if

    if (st_step_flag%ribk == 1) then
      if (st_rivf_type%bedk > 0) then
        allocate(st_rive%cflag%bk(ncals), st_rive%calc%bk(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%bk(i) = 0
          st_rive%calc%bk(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river bed conductivity value
        call assign_rilav(st_rivf_type%bedk, 0, st_ribk, st_rive%num%bk, st_rive%cflag%bk,&
                          st_rive%calc%bk)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%bk, "river bed conductivity", st_time%now_time)

      st_step_flag%ribk = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_ribk%etime == next_time) then
      st_step_flag%ribk = 1
    end if

    if (st_step_flag%ribt == 1) then
      if (st_rivf_type%bedt > 0) then
        allocate(st_rive%cflag%bt(ncals), st_rive%calc%bt(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_rive%cflag%bt(i) = 0
          st_rive%calc%bt(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign river bed thickness value
        call assign_rilav(st_rivf_type%bedt, 0, st_ribt, st_rive%num%bt, st_rive%cflag%bt,&
                          st_rive%calc%bt)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%bt, "river bed thickness", st_time%now_time)

      st_step_flag%ribt = 0 ; rive_stepflag = rive_stepflag + 1
    end if
    if (st_ribt%etime == next_time) then
      st_step_flag%ribt = 1
    end if

    if (rive_aflag > 0) then
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%ar(i) = 0
        st_rive%calc%ar(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Calculate river area (rivea)
        call calc_rivea(st_rive%cflag%wi, st_rive%cflag%le, st_rive%calc%wi, st_rive%calc%le,&
                        st_rive%cflag%ar, st_rive%calc%ar, st_rive%num%ar)
    end if

    if (rive_stepflag > 0) then
      ! -- Update river water and bottom level (rive_wblevel)
        call update_rive_wblevel()
      if (st_bcnd%rive_num /= 0) then
        allocate(temp_area(st_bcnd%rive_num))
        !$omp parallel do private(i)
        do i = 1, st_bcnd%rive_num
          temp_area(i) = -st_forc%rive_area(i)
        end do
        !$omp end parallel do
        ! -- Set surface&recharge area and area by distance (srabyd)
          call set_srabyd(st_bcnd%rive_num, st_bcnd%rive2cals, st_forc%rive_bott, temp_area,&
                          st_forc%abyd_rive)
        deallocate(st_forc%rive_head, st_forc%rive_bott, st_forc%rive_area, temp_area)
      end if
      if (allocated(st_bcnd%rive2cals)) then
        deallocate(st_bcnd%rive2cals)
      end if
      ! -- Count river calculation (rivecalc)
        call count_rivecalc(st_rive%cflag%wl, st_rive%cflag%bl, st_rive%cflag%ar,&
                            st_rive%calc%wl, st_rive%calc%bl, st_rive%calc%ar, st_bcnd%rive_num)
      ! -- Set river bed conductivity and thickness (rive_bed)
        call set_rive_bed()
      if (st_bcnd%rive_num /= 0) then
        if (allocated(st_forc%abyd_rive)) then
          deallocate(st_forc%abyd_rive)
        end if
        allocate(st_forc%abyd_rive(st_bcnd%rive_num))
        !$omp parallel do private(i)
        do i = 1, st_bcnd%rive_num
          st_forc%abyd_rive(i) = DZERO
        end do
        !$omp end parallel do
        ! -- Set surface&recharge area and area by distance (srabyd)
          call set_srabyd(st_bcnd%rive_num, st_bcnd%rive2cals, st_forc%rive_bott,&
                          st_forc%rive_area, st_forc%abyd_rive, st_forc%rive_bedt)
      end if
    end if

    lake_stepflag = 0

    if (st_step_flag%lawl == 1) then
      allocate(st_lake%cflag%wl(ncals), st_lake%calc%wl(ncals))
      st_lake%cflag%wl(:) = 0 ; st_lake%calc%wl(:) = SNOVAL
      ! -- Assign lake water level value
        call assign_rilav(st_lakf_type%wlev, 2, st_lawl, st_lake%num%wl, st_lake%cflag%wl,&
                          st_lake%calc%wl)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%wl, "lake water level", st_time%now_time)

      st_step_flag%lawl = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_lawl%etime == next_time) then
      st_step_flag%lawl = 1
    end if

    if (st_step_flag%labl == 1) then
      allocate(st_lake%cflag%bl(ncals), st_lake%calc%bl(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_lake%cflag%bl(i) = 0
        st_lake%calc%bl(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign lake bottom level value
        call assign_rilav(st_lakf_type%blev, 2, st_labl, st_lake%num%bl, st_lake%cflag%bl,&
                          st_lake%calc%bl)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%bl, "lake bottom level", st_time%now_time)

      st_step_flag%labl = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_labl%etime == next_time) then
      st_step_flag%labl = 1
    end if

    if (st_step_flag%lawd == 1) then
      if (st_lakf_type%wdep > 0) then
        allocate(st_lake%cflag%wd(ncals), st_lake%calc%wd(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_lake%cflag%wd(i) = 0
          st_lake%calc%wd(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign lake water depth value
        call assign_rilav(st_lakf_type%wdep, 0, st_lawd, st_lake%num%wd, st_lake%cflag%wd,&
                          st_lake%calc%wd)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%wd, "lake water depth", st_time%now_time)

      st_step_flag%lawd = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_lawd%etime == next_time) then
      st_step_flag%lawd = 1
    end if

    if (st_step_flag%laar == 1) then
      if (st_lakf_type%area > 0) then
        allocate(st_lake%cflag%ar(ncals), st_lake%calc%ar(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_lake%cflag%ar(i) = 0
          st_lake%calc%ar(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign lake area value
        call assign_rilav(st_lakf_type%area, 1, st_laar, st_lake%num%ar, st_lake%cflag%ar,&
                          st_lake%calc%ar)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%ar, "lake area", st_time%now_time)

      st_step_flag%laar = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_laar%etime == next_time) then
      st_step_flag%laar = 1
    end if

    if (st_step_flag%labk == 1) then
      if (st_lakf_type%bedk > 0) then
        allocate(st_lake%cflag%bk(ncals), st_lake%calc%bk(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_lake%cflag%bk(i) = 0
          st_lake%calc%bk(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign lake bed conductivity value
        call assign_rilav(st_lakf_type%bedk, 0, st_labk, st_lake%num%bk, st_lake%cflag%bk,&
                          st_lake%calc%bk)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%bk, "lake bed conductivity", st_time%now_time)

      st_step_flag%labk = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_labk%etime == next_time) then
      st_step_flag%labk = 1
    end if

    if (st_step_flag%labt == 1) then
      if (st_lakf_type%bedt > 0) then
        allocate(st_lake%cflag%bt(ncals), st_lake%calc%bt(ncals))
        !$omp parallel do private(i)
        do i = 1, ncals
          st_lake%cflag%bt(i) = 0
          st_lake%calc%bt(i) = SNOVAL
        end do
        !$omp end parallel do
      end if
      ! -- Assign lake bed thickness value
        call assign_rilav(st_lakf_type%bedt, 0, st_labt, st_lake%num%bt, st_lake%cflag%bt,&
                          st_lake%calc%bt)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%bt, "lake bed thickness", st_time%now_time)

      st_step_flag%labt = 0 ; lake_stepflag = lake_stepflag + 1
    end if
    if (st_labt%etime == next_time) then
      st_step_flag%labt = 1
    end if

    if (lake_stepflag > 0) then
      ! -- Update lake water and bottom level (lake_wblevel)
        call update_lake_wblevel()
      if (st_bcnd%lake_num /= 0) then
        allocate(temp_area(st_bcnd%lake_num))
        !$omp parallel do private(i)
        do i = 1, st_bcnd%lake_num
          temp_area(i) = -st_forc%lake_area(i)
        end do
        !$omp end parallel do
        ! -- Set surface&recharge area and area by distance (srabyd)
          call set_srabyd(st_bcnd%lake_num, st_bcnd%lake2cals, st_forc%lake_bott, temp_area,&
                          st_forc%abyd_lake)
        deallocate(st_forc%lake_head, st_forc%lake_bott, st_forc%lake_area, temp_area)
      end if
      if (allocated(st_bcnd%lake2cals)) then
        deallocate(st_bcnd%lake2cals)
      end if
      ! -- Count lake calculation cell (lakecalc)
        call count_lakecalc(st_lake%cflag%wl, st_lake%cflag%bl, st_lake%cflag%ar,&
                            st_lake%calc%wl, st_lake%calc%bl, st_lake%calc%ar, st_bcnd%lake_num)
      ! -- Set lake bed conductivity and thickness (lake_bed)
        call set_lake_bed()
      if (st_bcnd%lake_num /= 0) then
        if (allocated(st_forc%abyd_lake)) then
          deallocate(st_forc%abyd_lake)
        end if
        allocate(st_forc%abyd_lake(st_bcnd%lake_num))
        !$omp parallel do private(i)
        do i = 1, st_bcnd%lake_num
          st_forc%abyd_lake(i) = DZERO
        end do
        !$omp end parallel do
        ! -- Set surface&recharge area and area by distance (srabyd)
          call set_srabyd(st_bcnd%lake_num, st_bcnd%lake2cals, st_forc%lake_bott,&
                        st_forc%lake_area, st_forc%abyd_lake, st_forc%lake_bedt)
      end if
    end if

    if (rive_stepflag > 0 .or. lake_stepflag > 0) then
      ! -- Set charge area by distance (chabyd)
        call set_chabyd()
      ! -- Check river and lake area against cell area (surfw_area)
        call check_surfw_area()
    end if

    if (root_stepflag > 0 .and. st_schm%rech_root_type /= 0) then
      ! -- Set recharge root cells (rech_root)
        call set_rech_root(st_time%now_time)
    end if

  end subroutine set_nextvar

  subroutine set_vwell_head(st_sol)
  !*********************************************************************************************
  ! set_vwell_head -- Set virtual well head
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    ! -- Calculate virtual well head without well pumping (vheadout)
      call calc_vheadout(st_sol)

    !$omp parallel do private(i)
    do i = 1, ncalc
      st_forc%calc_well(i) = DZERO
    end do
    !$omp end parallel do

    ! -- Calculate virtual well head with well puming (vheadin)
      call calc_vheadin(st_sol)

  end subroutine set_vwell_head

  subroutine change_recharge(st_sol)
  !*********************************************************************************************
  ! change_recharge -- Change the recharge volume
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_rech_geog
    ! -- inout

    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, s
    real(DP) :: rech_rati
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, s, rech_rati)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i) ; rech_rati = DONE
      if (st_forc%read_rech(i) >= SZERO) then
        call calc_rech_geog(s, st_sol%head_new(s), rech_rati)
      end if
      st_forc%calc_rech(i) = st_forc%read_rech(i)*st_hydr%rech_area(s)*rech_rati
    end do
    !$omp end parallel do

  end subroutine change_recharge

  subroutine set_rech_step(st_sol)
  !*********************************************************************************************
  ! set_rech_step -- Set recharge rejection at the step start
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_rech_fact, calc_hort_fcap
    ! -- inout
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, s
    !-------------------------------------------------------------------------------------------
    if (allocated(st_forc%dunn_rati)) then
      if (size(st_forc%dunn_rati) /= st_bcnd%rech_num) then
        deallocate(st_forc%dunn_rati, st_forc%hort_fcap)
      end if
    end if
    if (.not. allocated(st_forc%dunn_rati)) then
      allocate(st_forc%dunn_rati(st_bcnd%rech_num), st_forc%hort_fcap(st_bcnd%rech_num))
    end if

    !$omp parallel do private(i, s)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i)
      st_forc%dunn_rati(i) = DONE ; st_forc%hort_fcap(i) = DZERO
      if (st_schm%rech_dunn_type == 1) then
        call calc_rech_fact(st_geom%cell_top(s)-st_sol%head_new(s), DZERO,&
                            st_schm%rech_dunn_hwid, st_forc%dunn_rati(i))
      end if
      if (st_schm%rech_hort_type == 1) then
        call calc_hort_fcap(s, st_sol%head_new(s), st_forc%hort_fcap(i))
      end if
    end do
    !$omp end parallel do

  end subroutine set_rech_step

  subroutine calc_vheadout(st_sol)
  !*********************************************************************************************
  ! calc_vheadout -- Calculate virtual well head without well pumping
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, j, k
    real(DP) :: tot_cond, tot_flux
    !-------------------------------------------------------------------------------------------
    allocate(whead_new(st_bcnd%well_num))
    !$omp parallel
    !$omp do private(i)
    do i = 1, st_bcnd%well_num
      whead_new(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, j, k, tot_cond, tot_flux)
    do i = 1, st_bcnd%well_num
      tot_cond = DZERO ; tot_flux = DZERO
      do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
        j = st_bcnd%well_conn(k)
        tot_cond = tot_cond + st_sol%rel_perm(j)*st_hydr%abyd_well(k)
        tot_flux = tot_flux + st_sol%rel_perm(j)*st_hydr%abyd_well(k)*st_sol%head_new(j)
      end do
      if (tot_cond /= DZERO) then
        whead_new(i) = tot_flux/tot_cond
      end if
    end do
    !$omp end do
    !$omp end parallel

  end subroutine calc_vheadout

  subroutine calc_vheadin(st_sol)
  !*********************************************************************************************
  ! calc_vheadin -- Calculate virtual well head with well pumping
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, j, k
    real(DP) :: tot_cond, w2c_flow, well_flow
    real(DP), allocatable :: temp_whead(:)
    logical :: cut_flag
    !-------------------------------------------------------------------------------------------
    allocate(temp_whead(st_bcnd%well_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%well_num
      temp_whead(i) = whead_new(i)
    end do
    !$omp end parallel do

    cut_num = 0 ; cut_rate = DZERO
    do i = 1, st_bcnd%well_num
      tot_cond = DZERO ; well_flow = DZERO ; cut_flag = .false.
      do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
        j = st_bcnd%well_conn(k)
        tot_cond = tot_cond + st_sol%rel_perm(j)*st_hydr%abyd_well(k)
      end do
      if (tot_cond /= DZERO) then
        whead_new(i) = temp_whead(i) + st_forc%read_well(i)/tot_cond
        if (st_schm%well_bott_type == 1 .and. st_forc%read_well(i) < DZERO .and.&
            whead_new(i) < st_forc%well_bott(i)) then
          cut_flag = .true. ; whead_new(i) = st_forc%well_bott(i)
        end if

        do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          j = st_bcnd%well_conn(k)
          if (st_forc%read_well(i) > DZERO .or. whead_new(i) > st_forc%well_bott(i) .or.&
              st_sol%head_new(j) > st_forc%well_bott(i)) then
            w2c_flow = st_sol%rel_perm(j)*st_hydr%abyd_well(k)*(whead_new(i)-st_sol%head_new(j))
            st_forc%calc_well(j) = st_forc%calc_well(j) + w2c_flow
            well_flow = well_flow + w2c_flow
          else
            cut_flag = .true.
          end if
        end do
      else if (st_bcnd%well_index(i) > st_bcnd%well_index(i-1)) then
        cut_flag = .true.
      end if
      if (cut_flag .and. well_flow > st_forc%read_well(i)) then
        cut_num = cut_num + 1 ; cut_rate = cut_rate + well_flow - st_forc%read_well(i)
      end if
    end do

    deallocate(whead_new, temp_whead)

  end subroutine calc_vheadin

  subroutine set_valexc(excn, exc_inval, exc_outval)
  !*********************************************************************************************
  ! set_valexc -- Set value exchange
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: excn
    real(DP), intent(in) :: exc_inval(:)
    real(DP), intent(out) :: exc_outval(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, excn
      exc_outval(i) = exc_inval(i)
    end do
    !$omp end parallel do

  end subroutine set_valexc

  subroutine write_bound_change(bchange)
  !*********************************************************************************************
  ! write_bound_change -- Write boundary change information
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(out) :: bchange
    ! -- local
    integer(I4) :: conv_fnum
    character(:), allocatable :: cond_format
    !-------------------------------------------------------------------------------------------
    bchange = count_step_flag()

    conv_fnum = st_out_fnum%conv
    cond_format = '(1x,a,es18.11," ('//trim(st_sim%cal_unit)//')")'

    if (st_step_flag%rech == 1) then
      write(conv_fnum,cond_format) "Changed recharge condition at ", st_time%now_time
    end if
    if (st_step_flag%well == 1) then
      write(conv_fnum,cond_format) "Changed well condition at ", st_time%now_time
    end if
    if (st_step_flag%seal == 1) then
      write(conv_fnum,cond_format) "Changed sea condition at ", st_time%now_time
    end if
    if (st_step_flag%prec == 1) then
      write(conv_fnum,cond_format) "Changed precipitation condition at ", st_time%now_time
    end if
    if (st_step_flag%evap == 1) then
      write(conv_fnum,cond_format) "Changed evapotranspiration condition at ", st_time%now_time
    end if
    if (st_step_flag%riwl == 1) then
      write(conv_fnum,cond_format) "Changed river water level at ", st_time%now_time
    end if
    if (st_step_flag%riwd == 1) then
      write(conv_fnum,cond_format) "Changed river water depth at ", st_time%now_time
    end if
    if (st_step_flag%ribl == 1) then
      write(conv_fnum,cond_format) "Changed river bottom level at ", st_time%now_time
    end if
    if (st_step_flag%ride == 1) then
      write(conv_fnum,cond_format) "Changed river depth at ", st_time%now_time
    end if
    if (st_step_flag%riwi == 1) then
      write(conv_fnum,cond_format) "Changed river width at ", st_time%now_time
    end if
    if (st_step_flag%rile == 1) then
      write(conv_fnum,cond_format) "Changed river length at ", st_time%now_time
    end if
    if (st_step_flag%ribk == 1) then
      write(conv_fnum,cond_format) "Changed river bed conductivity at ", st_time%now_time
    end if
    if (st_step_flag%ribt == 1) then
      write(conv_fnum,cond_format) "Changed river bed thickness at ", st_time%now_time
    end if
    if (st_step_flag%lawl == 1) then
      write(conv_fnum,cond_format) "Changed lake water level at ", st_time%now_time
    end if
    if (st_step_flag%lawd == 1) then
      write(conv_fnum,cond_format) "Changed lake water depth at ", st_time%now_time
    end if
    if (st_step_flag%labl == 1) then
      write(conv_fnum,cond_format) "Changed lake bottom level at ", st_time%now_time
    end if
    if (st_step_flag%laar == 1) then
      write(conv_fnum,cond_format) "Changed lake area at ", st_time%now_time
    end if
    if (st_step_flag%labk == 1) then
      write(conv_fnum,cond_format) "Changed lake bed conductivity at ", st_time%now_time
    end if
    if (st_step_flag%labt == 1) then
      write(conv_fnum,cond_format) "Changed lake bed thickness at ", st_time%now_time
    end if
    if (st_step_flag%rfra == 1) then
      write(conv_fnum,cond_format) "Changed root fraction at ", st_time%now_time
    end if
    if (st_step_flag%weks == 1) then
      write(conv_fnum,cond_format) "Changed well start layer at ", st_time%now_time
    end if
    if (st_step_flag%weke == 1) then
      write(conv_fnum,cond_format) "Changed well end layer at ", st_time%now_time
    end if

  end subroutine write_bound_change

  subroutine reset_stepf()
  !*********************************************************************************************
  ! reset_stepf -- Reset stepflag
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    !$omp parallel sections
    !$omp section
    if (st_step_flag%rech == 1) then
      st_step_flag%rech = 0
    end if
    !$omp section
    if (st_step_flag%well == 1) then
      st_step_flag%well = 0
    end if
    !$omp section
    if (st_step_flag%seal == 1) then
      st_step_flag%seal = 0
    end if
    !$omp section
    if (st_step_flag%prec == 1) then
      st_step_flag%prec = 0
    end if
    !$omp section
    if (st_step_flag%evap == 1) then
      st_step_flag%evap = 0
    end if
    !$omp section
    if (st_step_flag%riwl == 1) then
      st_step_flag%riwl = 0
    end if
    !$omp section
    if (st_step_flag%riwd == 1) then
      st_step_flag%riwd = 0
    end if
    !$omp section
    if (st_step_flag%ribl == 1) then
      st_step_flag%ribl = 0
    end if
    !$omp section
    if (st_step_flag%ride == 1) then
      st_step_flag%ride = 0
    end if
    !$omp section
    if (st_step_flag%riwi == 1) then
      st_step_flag%riwi = 0
    end if
    !$omp section
    if (st_step_flag%rile == 1) then
      st_step_flag%rile = 0
    end if
    !$omp section
    if (st_step_flag%ribk == 1) then
      st_step_flag%ribk = 0
    end if
    !$omp section
    if (st_step_flag%ribt == 1) then
      st_step_flag%ribt = 0
    end if
    !$omp section
    if (st_step_flag%lawl == 1) then
      st_step_flag%lawl = 0
    end if
    !$omp section
    if (st_step_flag%lawd == 1) then
      st_step_flag%lawd = 0
    end if
    !$omp section
    if (st_step_flag%labl == 1) then
      st_step_flag%labl = 0
    end if
    !$omp section
    if (st_step_flag%laar == 1) then
      st_step_flag%laar = 0
    end if
    !$omp section
    if (st_step_flag%labk == 1) then
      st_step_flag%labk = 0
    end if
    !$omp section
    if (st_step_flag%labt == 1) then
      st_step_flag%labt = 0
    end if
    !$omp section
    if (st_step_flag%rfra == 1) then
      st_step_flag%rfra = 0
    end if
    !$omp section
    if (st_step_flag%weks == 1) then
      st_step_flag%weks = 0
    end if
    !$omp section
    if (st_step_flag%weke == 1) then
      st_step_flag%weke = 0
    end if
    !$omp end parallel sections

  end subroutine reset_stepf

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

  function get_nextout(step_val, step_unit) result(next_outtime)
  !*********************************************************************************************
  ! get_nextout -- Get next output time
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: step_val
    character(*), intent(in) :: step_unit
    ! -- local
    real(DP) :: next_outtime, outstep_num, unit_fact, step_num
    !-------------------------------------------------------------------------------------------
    next_outtime = st_sim%end_time
    if (step_val > DZERO .and. st_sim%sim_type == 1 .and.&
        (step_unit == "MON" .or. step_unit == "YEA")) then
      ! -- Convert unit (unit)
        call conv_unit(st_mpi%rank, step_unit, "output time", unit_fact)
      step_num = anint(step_val/unit_fact)
      outstep_num = aint(conv_sec_unit(st_time%current_t, unit_fact)/step_num) + DONE
      next_outtime = conv_unit_sec(outstep_num*step_num, unit_fact)
      do while (next_outtime <= st_time%current_t + time_tol)
        outstep_num = outstep_num + DONE
        next_outtime = conv_unit_sec(outstep_num*step_num, unit_fact)
      end do
    else if (step_val > DZERO) then
      outstep_num = aint(st_time%current_t/step_val) + DONE
      next_outtime = outstep_num*step_val
      do while (next_outtime <= st_time%current_t + time_tol)
        outstep_num = outstep_num + DONE
        next_outtime = outstep_num*step_val
      end do
    end if

  end function get_nextout

  function check_outstep(step_val, step_unit) result(out_flag)
  !*********************************************************************************************
  ! check_outstep -- Check output step
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: step_val
    character(*), intent(in) :: step_unit
    ! -- local
    integer(I4) :: step_flag
    real(DP) :: outstep_num, unit_fact, step_num
    logical :: out_flag
    !-------------------------------------------------------------------------------------------
    step_flag = count_step_flag()

    if (step_val < DZERO) then
      out_flag = .false.
    else if (st_sim%sim_type == 1 .and. st_ctrl%outstep_type == 0) then
      out_flag = step_flag > 0
    else if (st_sim%sim_type == 1 .and. (step_unit == "MON" .or. step_unit == "YEA")) then
      ! -- Convert unit (unit)
        call conv_unit(st_mpi%rank, step_unit, "output time", unit_fact)
      step_num = anint(step_val/unit_fact)
      outstep_num = anint(conv_sec_unit(st_time%current_t, unit_fact)/step_num)
      out_flag = abs(st_time%current_t - conv_unit_sec(outstep_num*step_num, unit_fact))&
                 <= time_tol
    else
      out_flag = abs(st_time%current_t - anint(st_time%current_t/step_val)*step_val) <= time_tol
    end if

  end function check_outstep

  function get_next_delt(bchange, stor_new, stor_old) result(next_delt)
  !*********************************************************************************************
  ! get_next_delt -- Get next delta time
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DHALF
#ifdef MPI_MSG
    use mpi_utility, only: mpimax_val
#endif
    ! -- inout
    integer(I4), intent(in) :: bchange
    real(DP), intent(in) :: stor_new(:), stor_old(:)
    ! -- local
    integer(I4) :: i
    real(DP), parameter :: DSTOR_EPS = 1.00E-05_DP
    real(DP) :: next_delt, base_delt, dstor_step, delt_stor
#ifdef MPI_MSG
    real(DP) :: max_val
#endif
    !-------------------------------------------------------------------------------------------
    base_delt = st_time%delt
    if (delt_uncut > DZERO) then
      base_delt = delt_uncut
    end if

    next_delt = base_delt
    if (bchange == 0 .and. st_ctrl%tstep_type == 0) then
      next_delt = base_delt*st_sim%inc_fact
    else if (bchange == 0 .and. st_ctrl%tstep_type == 1) then
      if (st_time%out_iter <= st_ctrl%incr_iter) then
        next_delt = base_delt*st_sim%inc_fact
      else if (st_time%out_iter > st_ctrl%decr_iter) then
        next_delt = base_delt*st_sim%dec_fact
      end if
    end if

    if (st_ctrl%dstor_max > DZERO .and. delt_uncut == DZERO) then
      dstor_step = DZERO
      !$omp parallel do private(i) reduction(max:dstor_step)
      do i = 1, ncalc
        dstor_step = max(dstor_step, abs(stor_new(i) - stor_old(i)))
      end do
      !$omp end parallel do
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Max value for MPI (val)
          call mpimax_val(dstor_step, "storage change", max_val)
        dstor_step = max_val
      end if
#endif
      delt_stor = DHALF*base_delt*(DONE + st_ctrl%dstor_max/(dstor_step + DSTOR_EPS))
      next_delt = min(next_delt, delt_stor)
    end if

  end function get_next_delt

  function get_rest_delt(stor_new, stor_old) result(rest_delt)
  !*********************************************************************************************
  ! get_rest_delt -- Get delta time for restart file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: stor_new(:), stor_old(:)
    ! -- local
    real(DP) :: rest_delt
    !-------------------------------------------------------------------------------------------
    rest_delt = DZERO
    if (st_sim%sim_type /= -1) then
      rest_delt = get_next_delt(count_step_flag(), stor_new, stor_old)/st_sim%cal_fact
    end if

  end function get_rest_delt

end module time_module

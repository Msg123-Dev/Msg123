module write_output
  ! -- modules
  use kind_module, only: I4, SP, DP
  use types_module, only: sol_set, matrix_set
  use constval_module, only: SONE, DZERO, DONE
  use utility_module, only: st_mpi, close_file, gpu_now, gpu_run
  use initial_module, only: st_sim, st_schm
  use read_input, only: len_scal, z_base
  use check_condition, only: st_out_fnum
  use set_cell, only: ncalc, ncals
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use assign_calc, only: msout_tnum
  use prep_calculation, only: st_time
  use assign_boundary, only: st_forc
  use check_simulation, only: lasttime_flag
  use write_module, only: write_2dbin, write_3dbin, write_header_bin
#ifdef MPI_MSG
  use mpi_read, only: close_mpi_file
  use mpi_write, only: write_mpi_2dbin, write_mpi_3dbin
#endif

  implicit none
  private
  public :: write_outf

  ! -- local
  character(:), allocatable :: msformat

  contains

  subroutine write_outf(time_val, st_mat, st_sol)
  !*********************************************************************************************
  ! write_outf -- write output file
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: SZERO
    use initial_module, only: out_type, st_out_type, st_out_step, st_out_unit, st_in_type
    use check_simulation, only: check_outtiming, write_flag
    use allocate_output, only: allocate_outvar, enter_gpu_outvar
    use calc_output, only: calc_cell_mas, calc_rivr_off, calc_lakr_off, calc_sufr_off
    use calc_output, only: calc_dunr_off, calc_horr_off, calc_seal_res, calc_rech_res
    use calc_output, only: calc_well_res
    use time_module, only: check_outstep, get_rest_delt
#ifdef MPI_MSG
    use mpi_write, only: write_mpi_rest, set_senrec_wtab
#endif
    ! -- inout
    real(SP), intent(in) :: time_val
    type(matrix_set), intent(in) :: st_mat
    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: rest_fnum
    integer(I4) :: header_flag = 0, allocate_flag = 0
    real(DP) :: rest_delt
    !-------------------------------------------------------------------------------------------
    ! -- Check output timing (outtiming)
      call check_outtiming()

    if (allocate_flag == 0) then
      allocate_flag = 1
      ! -- Allocate output variable (outvar)
        call allocate_outvar()
      ! -- Enter output variable on the GPU (gpu_outvar)
        call enter_gpu_outvar()
    end if

    if (header_flag == 0 .and. write_flag == 1) then
      header_flag = 1
      if (st_mpi%rank == 0 .and. st_out_type%mass == out_type(1)) then
        ! -- Write massbalance file header (mass_header)
          call write_mass_header()
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. st_out_type%wtab == out_type(2)) then
        ! -- Set send and receive for water table (senrec_wtab)
          call set_senrec_wtab(st_mat)
      end if
#endif
    end if

#ifdef _OPENACC
    gpu_now = gpu_run
    !$acc enter data copyin(st_sol) if(gpu_now)
    !$acc enter data copyin(st_sol%head_new, st_sol%stor_old, st_sol%surf_old, st_sol%srat_new,&
    !$acc   st_sol%rel_perm, st_sol%surf_rati, st_forc%read_rech, st_bcnd%rive2cals,&
    !$acc   st_bcnd%lake2cals) if(gpu_now)
#endif
    if (st_out_type%mass == out_type(1)) then
      ! -- Calculate cell massbalance (cell_mas)
        call calc_cell_mas(st_mat, st_sol)
    end if

    if (st_out_type%rivr == out_type(2)) then
      ! -- Calculate river runoff (rivr_off)
        call calc_rivr_off(st_sol)
    end if

    if (st_out_type%lakr == out_type(2)) then
      ! -- Calculate lake runoff (lakr_off)
        call calc_lakr_off(st_sol)
    end if

    if (st_out_type%sufr == out_type(2)) then
      ! -- Calculate surface runoff (sufr_off)
        call calc_sufr_off(st_sol)
    end if

    if (st_out_type%dunr == out_type(2)) then
      ! -- Calculate dunne runoff (dunr_off)
        call calc_dunr_off(st_sol)
    end if

    if (st_out_type%horr == out_type(2)) then
      ! -- Calculate horton runoff (horr_off)
        call calc_horr_off(st_sol)
    end if

    if (st_out_type%seal == out_type(3)) then
      ! -- Calculate sea results (seal_res)
        call calc_seal_res(st_sol)
    end if

    if (st_out_type%rech == out_type(2)) then
      ! -- Calculate recharge results (rech_res)
        call calc_rech_res(st_sol)
    end if

    if (st_out_type%well == out_type(3)) then
      ! -- Calculate well results (well_res)
        call calc_well_res(st_sol)
    end if
#ifdef _OPENACC
    !$acc exit data copyout(st_sol%srat_new, st_sol%rel_perm, st_sol%surf_rati)&
    !$acc   delete(st_sol%head_new, st_sol%stor_old, st_sol%surf_old, st_forc%read_rech,&
    !$acc   st_bcnd%rive2cals, st_bcnd%lake2cals) if(gpu_now)
    !$acc exit data delete(st_sol) if(gpu_now)
    gpu_now = .false.
#endif

    if (write_flag == 1) then

      if (st_out_step%head == SZERO) then
        ! -- Write output head file (out_headf)
          call write_out_headf(time_val, st_sol)
      else if (check_outstep(st_out_step%head, st_out_unit%head)) then
        ! -- Write output head file (out_headf)
          call write_out_headf(time_val, st_sol)
      else if (lasttime_flag == 1) then
        ! -- Write output head file (out_headf)
          call write_out_headf(time_val, st_sol)
      end if

      if (lasttime_flag == 1) then
        rest_fnum = st_out_fnum%rest
        rest_delt = get_rest_delt(st_sol%stor_new, st_sol%stor_old)
#ifdef MPI_MSG
        ! -- Write mpi restart file (mpi_rest)
          call write_mpi_rest(rest_fnum, st_time%now_time, rest_delt, len_scal, st_sol%head_new)
          call close_mpi_file(rest_fnum)
#else
        ! -- Write restart file (out_restf)
          call write_out_restf(rest_fnum, st_time%now_time, rest_delt, st_sol)
#endif
      end if

      if (st_out_type%srat == out_type(3)) then
        if (st_out_step%srat == SZERO) then
          ! -- Write output saturation file (out_sratf)
            call write_out_sratf(time_val, st_sol)
        else if (check_outstep(st_out_step%srat, st_out_unit%srat)) then
          ! -- Write output saturation file (out_sratf)
            call write_out_sratf(time_val, st_sol)
        else if (lasttime_flag == 1) then
          ! -- Write output saturation file (out_sratf)
            call write_out_sratf(time_val, st_sol)
        end if
      end if

      if (st_out_type%wtab == out_type(2)) then
        if (st_out_step%wtab == SZERO) then
          ! -- Write watertable file (out_wtabf)
            call write_out_wtabf(time_val, st_sol)
        else if (check_outstep(st_out_step%wtab, st_out_unit%wtab)) then
          ! -- Write watertable file (out_wtabf)
            call write_out_wtabf(time_val, st_sol)
        else if (lasttime_flag== 1) then
          ! -- Write watertable file (out_wtabf)
            call write_out_wtabf(time_val, st_sol)
        end if
      end if

      if (st_out_type%mass == out_type(1)) then
        if (st_out_step%mass == SZERO) then
          ! -- Write massbalance file (out_massf)
            call write_out_massf(time_val)
        else if (check_outstep(st_out_step%mass, st_out_unit%mass)) then
          ! -- Write massbalance file (out_massf)
            call write_out_massf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write massbalance file (out_massf)
            call write_out_massf(time_val)
        end if
      end if

      if (st_out_type%velc == out_type(3)) then
        if (st_out_step%velc == SZERO) then
          ! -- Write velocity file (out_velcf)
            call write_out_velcf(time_val, st_sol, st_mat)
        else if (check_outstep(st_out_step%velc, st_out_unit%velc)) then
          ! -- Write velocity file (out_velcf)
            call write_out_velcf(time_val, st_sol, st_mat)
        else if (lasttime_flag== 1) then
          ! -- Write velocity file (out_velcf)
            call write_out_velcf(time_val, st_sol, st_mat)
        end if
      end if

      if (st_out_type%rivr == out_type(2)) then
        if (st_out_step%rivr == SZERO) then
          ! -- Write river runoff file (out_rivrf)
            call write_out_rivrf(time_val)
        else if (check_outstep(st_out_step%rivr, st_out_unit%rivr)) then
          ! -- Write river runoff file (out_rivrf)
            call write_out_rivrf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write river runoff file (out_rivrf)
            call write_out_rivrf(time_val)
        end if
      end if

      if (st_out_type%lakr == out_type(2)) then
        if (st_out_step%lakr == SZERO) then
          ! -- Write lake runoff file (out_lakrf)
            call write_out_lakrf(time_val)
        else if (check_outstep(st_out_step%lakr, st_out_unit%lakr)) then
          ! -- Write lake runoff file (out_lakrf)
            call write_out_lakrf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write lake runoff file (out_lakrf)
            call write_out_lakrf(time_val)
        end if
      end if

      if (st_out_type%sufr == out_type(2)) then
        if (st_out_step%sufr == SZERO) then
          ! -- Write surface runoff file (out_sufrf)
            call write_out_sufrf(time_val)
        else if (check_outstep(st_out_step%sufr, st_out_unit%sufr)) then
          ! -- Write surface runoff file (out_sufrf)
            call write_out_sufrf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write surface runoff file (out_sufrf)
            call write_out_sufrf(time_val)
        end if
      end if

      if (st_out_type%dunr == out_type(2)) then
        if (st_out_step%dunr == SZERO) then
          ! -- Write dunne runoff file (out_dunrf)
            call write_out_dunrf(time_val)
        else if (check_outstep(st_out_step%dunr, st_out_unit%dunr)) then
          ! -- Write dunne runoff file (out_dunrf)
            call write_out_dunrf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write dunne runoff file (out_dunrf)
            call write_out_dunrf(time_val)
        end if
      end if

      if (st_out_type%horr == out_type(2)) then
        if (st_out_step%horr == SZERO) then
          ! -- Write horton runoff file (out_horrf)
            call write_out_horrf(time_val)
        else if (check_outstep(st_out_step%horr, st_out_unit%horr)) then
          ! -- Write horton runoff file (out_horrf)
            call write_out_horrf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write horton runoff file (out_horrf)
            call write_out_horrf(time_val)
        end if
      end if

      if (st_out_type%seal == out_type(3)) then
        if (st_out_step%seal == SZERO) then
          ! -- Write sea results file (out_sealf)
            call write_out_sealf(time_val)
        else if (check_outstep(st_out_step%seal, st_out_unit%seal)) then
          ! -- Write sea results file (out_sealf)
            call write_out_sealf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write sea results file (out_sealf)
            call write_out_sealf(time_val)
        end if
      end if

      if (st_out_type%rech == out_type(2)) then
        if (st_out_step%rech == SZERO) then
          ! -- Write recharge results file (out_rechf)
            call write_out_rechf(time_val)
        else if (check_outstep(st_out_step%rech, st_out_unit%rech)) then
          ! -- Write recharge results file (out_rechf)
            call write_out_rechf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write recharge results file (out_rechf)
            call write_out_rechf(time_val)
        end if
      end if

      if (st_out_type%well == out_type(3)) then
        if (st_out_step%well == SZERO) then
          ! -- Write well pumping results file (out_wellf)
            call write_out_wellf(time_val)
        else if (check_outstep(st_out_step%well, st_out_unit%well)) then
          ! -- Write well pumping results file (out_wellf)
            call write_out_wellf(time_val)
        else if (lasttime_flag== 1) then
          ! -- Write well pumping results file (out_wellf)
            call write_out_wellf(time_val)
        end if
      end if

      if (st_out_type%wrat == out_type(2)) then
        if (st_out_step%wrat == SZERO) then
          ! -- Write wet part of the ground file (out_wratf)
            call write_out_wratf(time_val, st_sol)
        else if (check_outstep(st_out_step%wrat, st_out_unit%wrat)) then
          ! -- Write wet part of the ground file (out_wratf)
            call write_out_wratf(time_val, st_sol)
        else if (lasttime_flag == 1) then
          ! -- Write wet part of the ground file (out_wratf)
            call write_out_wratf(time_val, st_sol)
        end if
      end if

    end if

    if (st_in_type%well >= 0 .and. (st_schm%well_bott_type /= 0 .or.&
        st_schm%well_head_type == 1)) then
      ! -- Write reduced pumping at the well bottom in log file (well_cut)
        call write_well_cut(st_sol)
    end if

  end subroutine write_outf

  subroutine write_well_cut(st_sol)
  !*********************************************************************************************
  ! write_well_cut -- Write reduced pumping at the well bottom in log file
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: log_fnum
    use calc_function, only: calc_well_head, calc_well_lack, calc_well_cond
    use time_module, only: cut_num, cut_rate
#ifdef MPI_MSG
    use mpi_utility, only: mpisum_val
#endif
    ! -- inout
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, j, k, wcon_top, step_num
    integer(I4), save :: max_num = 0
    real(DP) :: well_resi, cond_sum, head_ref, head_mean, cond, head_bott, lack, pump_rati
    real(DP), save :: cut_vol = DZERO
    logical :: bott_flag, lack_flag
#ifdef MPI_MSG
    integer(I4) :: sum_num
    real(DP) :: sum_vol
#endif
    !-------------------------------------------------------------------------------------------
    if (st_schm%well_head_type == 2) then
      cut_num = 0 ; cut_rate = DZERO
      do i = 1, st_bcnd%well_num
        ! -- Calculate rate that a well lacks at the layer bottoms (well_lack)
          call calc_well_lack(i, st_sol%head_new, lack, pump_rati, cond_sum, lack_flag)
        if (lack_flag) then
          if (pump_rati < DONE) then
            cut_num = cut_num + 1 ; cut_rate = cut_rate + lack*(DONE-pump_rati)
          end if
          cycle
        end if
        ! -- Calculate well head (well_head)
          call calc_well_head(i, st_sol%head_new, wcon_top, well_resi, cond_sum, head_ref,&
                              head_mean, bott_flag)
        if (bott_flag) then
          cut_num = cut_num + 1 ; cut_rate = cut_rate - st_forc%read_well(i)
          do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
            j = st_bcnd%well_conn(k)
            call calc_well_cond(i, k, st_sol%head_new(j), cond)
            head_bott = max(st_sol%head_new(j)-st_forc%well_bott(i), DZERO)
            if (k < wcon_top) then
              cut_rate = cut_rate - cond*(head_bott-st_hydr%wcell_bott(k))
            else
              cut_rate = cut_rate - cond*head_bott
            end if
          end do
        end if
      end do
    end if
    cut_vol = cut_vol + cut_rate*merge(st_time%delt, DONE, st_sim%sim_type >= 0)*len_scal**3

    step_num = cut_num
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(cut_num, "reduced well number", sum_num)
      step_num = sum_num
    end if
#endif
    if (step_num > 0 .and. max_num == 0 .and. st_mpi%rank == 0) then
      write(log_fnum,'(a,es12.5,3a,i0,a)') "Warning!! Pumping is reduced from time ",&
                      st_time%now_time, " (", trim(st_sim%cal_unit), ") because the head in ",&
                      step_num, " well(s) reached the well bottom."
    end if
    max_num = max(max_num, step_num)

    if (lasttime_flag == 1 .and. max_num > 0) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(cut_vol, "reduced pumping", sum_vol)
        cut_vol = sum_vol
      end if
#endif
      if (st_mpi%rank == 0 .and. st_sim%sim_type == -1) then
        write(log_fnum,'(a,es12.5,a,i0,a)') "Warning!! The total reduction of pumping is ",&
                                            cut_vol, " (m3/s) in ", max_num, " well(s)."
      else if (st_mpi%rank == 0) then
        write(log_fnum,'(a,es12.5,a,i0,a)') "Warning!! The total reduction of pumping over "//&
              "the run is ", cut_vol, " (m3). The maximum number of reduced wells in one "//&
              "time step is ", max_num, "."
      end if
    end if

  end subroutine write_well_cut

  subroutine write_mass_header()
  !*********************************************************************************************
  ! write_mass_header -- Write massbalance file header
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: OUTFORM
    use utility_module, only: get_ilen, conv_i2s
    use allocate_output, only: ms_head
    ! -- inout

    ! -- local
    integer(I4) :: i, mass_fnum, msout_tnum_format
    character(53), parameter :: MASSCHARA = &
                                "FLOW,STORAGE,RECHARGE,WELL,SURFACE,RIVER,LAKE,SEA,ALL"
    character(:), allocatable :: str_mstnum
    !-------------------------------------------------------------------------------------------
    mass_fnum = st_out_fnum%mass
    write(mass_fnum,'(3a)') trim(adjustl(st_sim%cal_unit)), ",", trim(adjustl(ms_head))

    do i = 1, msout_tnum
      if (i == 1) then
        ms_head = ","//trim(adjustl(MASSCHARA))
      else
        ms_head = trim(adjustl(ms_head))//","//trim(adjustl(MASSCHARA))
      end if
    end do

    write(mass_fnum,'(a)') (trim(adjustl(ms_head)))

    msout_tnum_format = msout_tnum*9

    allocate(character(get_ilen(msout_tnum_format)) :: str_mstnum)
    call conv_i2s(msout_tnum_format, str_mstnum)
    msformat = "("//OUTFORM//","//trim(adjustl(str_mstnum))//"(',',"//OUTFORM//"))"

  end subroutine write_mass_header

  subroutine write_out_headf(time_out, st_sol)
  !*********************************************************************************************
  ! write_out_headf -- Write output head file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(SP), intent(in) :: time_out
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, head_fnum
    integer(I4), allocatable :: calc2calc(:)
    !-------------------------------------------------------------------------------------------
    allocate(calc2calc(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      calc2calc(i) = i
    end do
    !$omp end parallel do

    head_fnum = st_out_fnum%head

#ifdef MPI_MSG
    ! -- Write MPI 3D binary file (mpi_3dbin)
      call write_mpi_3dbin(head_fnum, ncalc, calc2calc, len_scal, st_sol%head_new, time_out, &
                           z_base)
    if (lasttime_flag == 1) then
      call close_mpi_file(head_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(head_fnum, time_out)
    ! -- Write 3D binary file (3dbin)
      call write_3dbin(head_fnum, ncalc, calc2calc, len_scal, st_sol%head_new, z_base)
    if (lasttime_flag == 1) then
      call close_file(head_fnum)
    end if
#endif

    deallocate(calc2calc)

  end subroutine write_out_headf

  subroutine write_out_sratf(time_out, st_sol)
  !*********************************************************************************************
  ! write_out_sratf -- Write output saturation file
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(SP), intent(in) :: time_out
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, srat_fnum
    integer(I4), allocatable :: calc2calc(:)
    !-------------------------------------------------------------------------------------------
    allocate(calc2calc(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      calc2calc(i) = i
    end do
    !$omp end parallel do

    srat_fnum = st_out_fnum%srat

#ifdef MPI_MSG
    ! -- Write MPI 3D binary file (mpi_3dbin)
      call write_mpi_3dbin(srat_fnum, ncalc, calc2calc, SONE, st_sol%srat_new, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(srat_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(srat_fnum, time_out)
    ! -- Write 3D binary file (3dbin)
      call write_3dbin(srat_fnum, ncalc, calc2calc, SONE, st_sol%srat_new)
    if (lasttime_flag == 1) then
      call close_file(srat_fnum)
    end if
#endif

    deallocate(calc2calc)

  end subroutine write_out_sratf

  subroutine write_out_restf(fnum_rest, time_out, delt_out, st_sol)
  !*********************************************************************************************
  ! write_out_restf -- Write restart file
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: fnum_rest
    real(DP), intent(in) :: time_out, delt_out
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    rewind(fnum_rest)
    write(fnum_rest) time_out
    write(fnum_rest) (st_sol%head_new(i)*len_scal + z_base, i = 1, ncalc)
    write(fnum_rest) delt_out
    call close_file(fnum_rest)

  end subroutine write_out_restf

  subroutine write_out_wtabf(time_out, st_sol)
  !*********************************************************************************************
  ! write_out_wtabf -- Write watertable file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: wtable
    use calc_output, only: calc_wtable
#ifdef MPI_MSG
    use mpi_write, only: calc_mpi_wtable
#endif
    ! -- inout
    real(SP), intent(in) :: time_out
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, wtab_fnum
    integer(I4), allocatable :: cals2cals(:)
    !-------------------------------------------------------------------------------------------
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
    ! -- Calculate water table for MPI (mpi_wtable)
      call calc_mpi_wtable(st_sol%head_new)
    else
    ! -- Calculate water table (wtable)
      call calc_wtable(st_sol%head_new)
    end if
#else
    ! -- Calculate water table (wtable)
      call calc_wtable(st_sol%head_new)
#endif

    allocate(cals2cals(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      cals2cals(i) = i
    end do
    !$omp end parallel do

    wtab_fnum = st_out_fnum%wtab

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(wtab_fnum, ncals, cals2cals, len_scal, wtable, time_out, z_base)
    if (lasttime_flag == 1) then
      call close_mpi_file(wtab_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(wtab_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(wtab_fnum, ncals, cals2cals, len_scal, wtable, z_base)
    if (lasttime_flag == 1) then
      call close_file(wtab_fnum)
    end if
#endif

    deallocate(cals2cals)

  end subroutine write_out_wtabf

  subroutine write_out_massf(time_out)
  !*********************************************************************************************
  ! write_out_massf -- Write massbalance file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: st_msloc, st_msglo
    use calc_output, only: calc_out_mass
#ifdef MPI_MSG
    use mpi_write, only: redu_mpi_mass
#endif
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, mass_fnum
    real(SP) :: cubic
    !-------------------------------------------------------------------------------------------
    !$acc update self(st_msloc%sto, st_msloc%con, st_msloc%sea, st_msloc%wel) if(gpu_run)
    !$acc update self(st_msloc%rec, st_msloc%sur, st_msloc%riv, st_msloc%lak)&
    !$acc   if(gpu_run .and. ncals > 0)
    cubic = len_scal**3
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      st_msloc%sto(i) = st_msloc%sto(i)*cubic
      st_msloc%con(i) = st_msloc%con(i)*cubic
      st_msloc%sea(i) = st_msloc%sea(i)*cubic
      st_msloc%wel(i) = st_msloc%wel(i)*cubic
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      st_msloc%rec(i) = st_msloc%rec(i)*cubic
      st_msloc%sur(i) = st_msloc%sur(i)*cubic
      st_msloc%riv(i) = st_msloc%riv(i)*cubic
      st_msloc%lak(i) = st_msloc%lak(i)*cubic
    end do
    !$omp end do
    !$omp end parallel

    ! -- Calculate output massbalance (out_mass)
      call calc_out_mass()
    !$acc update device(st_msloc%sto, st_msloc%con, st_msloc%sea, st_msloc%wel) if(gpu_run)
    !$acc update device(st_msloc%rec, st_msloc%sur, st_msloc%riv, st_msloc%lak)&
    !$acc   if(gpu_run .and. ncals > 0)

#ifdef MPI_MSG
    ! -- Reduce output massbalance for MPI (mpi_mass)
      call redu_mpi_mass(msout_tnum, st_msglo)
#endif

    mass_fnum = st_out_fnum%mass
    if (st_mpi%rank == 0) then
      write(mass_fnum,msformat) time_out, (st_msglo%con(i), st_msglo%sto(i),&
            st_msglo%rec(i), st_msglo%wel(i), st_msglo%sur(i), st_msglo%riv(i),&
            st_msglo%lak(i), st_msglo%sea(i), st_msglo%tot(i), i = 1, msout_tnum)
      flush(mass_fnum)
    end if

  end subroutine write_out_massf

  subroutine write_out_velcf(time_out, st_sol, st_mat)
  !*********************************************************************************************
  ! write_out_velcf -- Write velocity file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: pointv
    use calc_output, only: calc_outvelc
    ! -- inout
    real(SP), intent(in) :: time_out
    type(sol_set), intent(in) :: st_sol
    type(matrix_set), intent(in) :: st_mat
    ! -- local
    integer(I4) :: i, velx_fnum, vely_fnum, velz_fnum
    integer(I4), allocatable :: calc2calc(:)
    real(DP), allocatable :: velcx(:), velcy(:), velcz(:)
    !-------------------------------------------------------------------------------------------
    ! -- Calculate output velocity (outvelc)
      call calc_outvelc(st_sol, st_mat)

    allocate(calc2calc(ncalc))
    allocate(velcx(ncalc), velcy(ncalc), velcz(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      calc2calc(i) = i
      velcx(i) = pointv(i,1)
      velcy(i) = pointv(i,2)
      velcz(i) = pointv(i,3)
    end do
    !$omp end parallel do

    velx_fnum = st_out_fnum%velx
    vely_fnum = st_out_fnum%vely
    velz_fnum = st_out_fnum%velz

#ifdef MPI_MSG
    ! -- Write MPI 3D binary file (mpi_3dbin)
      call write_mpi_3dbin(velx_fnum, ncalc, calc2calc, len_scal, velcx, time_out)
      call write_mpi_3dbin(vely_fnum, ncalc, calc2calc, len_scal, velcy, time_out)
      call write_mpi_3dbin(velz_fnum, ncalc, calc2calc, len_scal, velcz, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(velx_fnum)
      call close_mpi_file(vely_fnum)
      call close_mpi_file(velz_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(velx_fnum, time_out)
    ! -- Write header binary file (header_bin)
      call write_header_bin(vely_fnum, time_out)
    ! -- Write header binary file (header_bin)
      call write_header_bin(velz_fnum, time_out)
    ! -- Write 3D binary file (3dbin)
      call write_3dbin(velx_fnum, ncalc, calc2calc, len_scal, velcx)
      call write_3dbin(vely_fnum, ncalc, calc2calc, len_scal, velcy)
      call write_3dbin(velz_fnum, ncalc, calc2calc, len_scal, velcz)
    if (lasttime_flag == 1) then
      call close_file(velx_fnum)
      call close_file(vely_fnum)
      call close_file(velz_fnum)
    end if
#endif

    deallocate(calc2calc)
    deallocate(velcx, velcy, velcz)

  end subroutine write_out_velcf

  subroutine write_out_rivrf(time_out)
  !*********************************************************************************************
  ! write_out_rivrf -- Write river runoff file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: rive_sumtime, roff_rive
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, s, rivr_fnum
    real(DP), allocatable :: rive_flux(:)
    !-------------------------------------------------------------------------------------------
    !$acc update self(roff_rive) if(gpu_run)
    allocate(rive_flux(st_bcnd%rive_num))
    !$omp parallel do private(i, s)
    do i = 1, st_bcnd%rive_num
      s = st_bcnd%rive2cals(i)
      rive_flux(i) = roff_rive(i)/st_geom%area_r(s)/rive_sumtime
    end do
    !$omp end parallel do

    rivr_fnum = st_out_fnum%rivr

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(rivr_fnum, st_bcnd%rive_num, st_bcnd%rive2cals,&
                           len_scal, rive_flux, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(rivr_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(rivr_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(rivr_fnum, st_bcnd%rive_num, st_bcnd%rive2cals, len_scal, rive_flux)
    if (lasttime_flag == 1) then
      call close_file(rivr_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, st_bcnd%rive_num
      roff_rive(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(roff_rive) if(gpu_run)
    rive_sumtime = DZERO

    deallocate(rive_flux)

  end subroutine write_out_rivrf

  subroutine write_out_lakrf(time_out)
  !*********************************************************************************************
  ! write_out_lakrf -- Write lake runoff file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: lake_sumtime, roff_lake
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, s, lakr_fnum
    real(DP), allocatable :: lake_flux(:)
    !-------------------------------------------------------------------------------------------
    !$acc update self(roff_lake) if(gpu_run)
    allocate(lake_flux(st_bcnd%lake_num))
    !$omp parallel do private(i, s)
    do i = 1, st_bcnd%lake_num
      s = st_bcnd%lake2cals(i)
      lake_flux(i) = roff_lake(i)/st_geom%area_r(s)/lake_sumtime
    end do
    !$omp end parallel do

    lakr_fnum = st_out_fnum%lakr

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(lakr_fnum, st_bcnd%lake_num, st_bcnd%lake2cals,&
                           len_scal, lake_flux, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(lakr_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(lakr_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(lakr_fnum, st_bcnd%lake_num, st_bcnd%lake2cals, len_scal, lake_flux)
    if (lasttime_flag == 1) then
      call close_file(lakr_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, st_bcnd%lake_num
      roff_lake(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(roff_lake) if(gpu_run)
    lake_sumtime = DZERO

    deallocate(lake_flux)

  end subroutine write_out_lakrf

  subroutine write_out_sufrf(time_out)
  !*********************************************************************************************
  ! write_out_sufrf -- Write surface runoff file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: surf_sumtime, roff_surf
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, sufr_fnum
    integer(I4), allocatable :: cals2cals(:)
    real(DP), allocatable :: surf_flux(:)
    !-------------------------------------------------------------------------------------------
    !$acc update self(roff_surf) if(gpu_run)
    allocate(cals2cals(ncals))
    allocate(surf_flux(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      cals2cals(i) = i
      surf_flux(i) = roff_surf(i)/st_geom%area_r(i)/surf_sumtime
    end do
    !$omp end parallel do

    sufr_fnum = st_out_fnum%sufr

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(sufr_fnum, ncals, cals2cals, len_scal, surf_flux, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(sufr_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(sufr_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(sufr_fnum, ncals, cals2cals, len_scal, surf_flux)
    if (lasttime_flag == 1) then
      call close_file(sufr_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, ncals
      roff_surf(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(roff_surf) if(gpu_run)
    surf_sumtime = DZERO

    deallocate(cals2cals)
    deallocate(surf_flux)

  end subroutine write_out_sufrf

  subroutine write_out_dunrf(time_out)
  !*********************************************************************************************
  ! write_out_dunrf -- Write dunne runoff file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: dunn_sumtime, roff_dunn
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, dunr_file
    real(DP), allocatable :: dunn_flux(:)
    !-------------------------------------------------------------------------------------------
    !$acc update self(roff_dunn) if(gpu_run)
    allocate(dunn_flux(st_bcnd%rech_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      dunn_flux(i) = roff_dunn(i)/dunn_sumtime
    end do
    !$omp end parallel do

    dunr_file = st_out_fnum%dunr

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(dunr_file, st_bcnd%rech_num, st_bcnd%rech2cals,&
                           len_scal, dunn_flux, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(dunr_file)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(dunr_file, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(dunr_file, st_bcnd%rech_num, st_bcnd%rech2cals, len_scal, dunn_flux)
    if (lasttime_flag == 1) then
      call close_file(dunr_file)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      roff_dunn(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(roff_dunn) if(gpu_run)
    dunn_sumtime = DZERO

    deallocate(dunn_flux)

  end subroutine write_out_dunrf

  subroutine write_out_horrf(time_out)
  !*********************************************************************************************
  ! write_out_horrf -- Write horton runoff file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: hort_sumtime, roff_hort
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, horr_file
    real(DP), allocatable :: hort_flux(:)
    !-------------------------------------------------------------------------------------------
    !$acc update self(roff_hort) if(gpu_run)
    allocate(hort_flux(st_bcnd%rech_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      hort_flux(i) = roff_hort(i)/hort_sumtime
    end do
    !$omp end parallel do

    horr_file = st_out_fnum%horr

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(horr_file, st_bcnd%rech_num, st_bcnd%rech2cals,&
                           len_scal, hort_flux, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(horr_file)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(horr_file, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(horr_file, st_bcnd%rech_num, st_bcnd%rech2cals, len_scal, hort_flux)
    if (lasttime_flag == 1) then
      call close_file(horr_file)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      roff_hort(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(roff_hort) if(gpu_run)
    hort_sumtime = DZERO

    deallocate(hort_flux)

  end subroutine write_out_horrf

  subroutine write_out_sealf(time_out)
  !*********************************************************************************************
  ! write_out_sealf -- Write sea results file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: res_snum, res_seal
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, seal_fnum
    real(SP) :: cubic
    !-------------------------------------------------------------------------------------------
    seal_fnum = st_out_fnum%seal ; cubic = len_scal**3
    !$acc update self(res_snum, res_seal) if(gpu_run)
#ifdef MPI_MSG
    ! -- Write MPI 3D binary file (mpi_3dbin)
      call write_mpi_3dbin(seal_fnum, ncalc, res_snum, cubic, res_seal, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(seal_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(seal_fnum, time_out)
    ! -- Write 3D binary file (3dbin)
      call write_3dbin(seal_fnum, ncalc, res_snum, cubic, res_seal)
    if (lasttime_flag == 1) then
      call close_file(seal_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, ncalc
      res_snum(i) = 0
      res_seal(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(res_snum, res_seal) if(gpu_run)

  end subroutine write_out_sealf

  subroutine write_out_rechf(time_out)
  !*********************************************************************************************
  ! write_out_rechf -- Write recharge results file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: res_rnum, res_rech
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i
    integer(I4) :: rech_fnum
    real(SP) :: cubic
    !-------------------------------------------------------------------------------------------
    rech_fnum = st_out_fnum%rech ; cubic = len_scal**3
    !$acc update self(res_rnum, res_rech) if(gpu_run)
#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(rech_fnum, ncals, res_rnum, cubic, res_rech, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(rech_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(rech_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(rech_fnum, ncals, res_rnum, cubic, res_rech)
    if (lasttime_flag == 1) then
      call close_file(rech_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, ncals
      res_rnum(i) = 0
      res_rech(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(res_rnum, res_rech) if(gpu_run)

  end subroutine write_out_rechf

  subroutine write_out_wellf(time_out)
  !*********************************************************************************************
  ! write_out_wellf -- Write well pumping results file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: res_wnum, res_well
    ! -- inout
    real(SP), intent(in) :: time_out
    ! -- local
    integer(I4) :: i, well_fnum
    real(SP) :: cubic
    !-------------------------------------------------------------------------------------------
    well_fnum = st_out_fnum%well ; cubic = len_scal**3
    !$acc update self(res_wnum, res_well) if(gpu_run)
#ifdef MPI_MSG
    ! -- Write MPI 3D binary file (mpi_3dbin)
      call write_mpi_3dbin(well_fnum, ncalc, res_wnum, cubic, res_well, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(well_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(well_fnum, time_out)
    ! -- Write 3D binary file (3dbin)
      call write_3dbin(well_fnum, ncalc, res_wnum, cubic, res_well)
    if (lasttime_flag == 1) then
      call close_file(well_fnum)
    end if
#endif

    !$omp parallel do private(i)
    do i = 1, ncalc
      res_wnum(i) = 0
      res_well(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(res_wnum, res_well) if(gpu_run)

  end subroutine write_out_wellf

  subroutine write_out_wratf(time_out, st_sol)
  !*********************************************************************************************
  ! write_out_wratf -- Write wet part of the ground file
  !*********************************************************************************************
    ! -- modules
    use allocate_output, only: wratio
    use calc_output, only: calc_wratio
    ! -- inout
    real(SP), intent(in) :: time_out
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, wrat_fnum
    integer(I4), allocatable :: cals2cals(:)
    !-------------------------------------------------------------------------------------------
    ! -- Calculate wet part of the ground (wratio)
      call calc_wratio(st_sol%head_new)

    allocate(cals2cals(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      cals2cals(i) = i
    end do
    !$omp end parallel do

    wrat_fnum = st_out_fnum%wrat

#ifdef MPI_MSG
    ! -- Write MPI 2D binary file (mpi_2dbin)
      call write_mpi_2dbin(wrat_fnum, ncals, cals2cals, SONE, wratio, time_out)
    if (lasttime_flag == 1) then
      call close_mpi_file(wrat_fnum)
    end if
#else
    ! -- Write header binary file (header_bin)
      call write_header_bin(wrat_fnum, time_out)
    ! -- Write 2D binary file (2dbin)
      call write_2dbin(wrat_fnum, ncals, cals2cals, SONE, wratio)
    if (lasttime_flag == 1) then
      call close_file(wrat_fnum)
    end if
#endif

    deallocate(cals2cals)

  end subroutine write_out_wratf

end module write_output

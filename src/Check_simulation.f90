module check_simulation
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO, UROUND
  use utility_module, only: st_mpi, gpu_now
  use initial_module, only: st_sim, st_ctrl
  use read_input, only: len_scal
  use set_cell, only: ncalc
  use make_cell, only: st_geom
  use prep_calculation, only: st_time
#ifdef MPI_MSG
  use mpi_utility, only: mpimax_val
#endif

  implicit none
  private
  public :: check_insol, check_abserrmax, check_residual, calc_res_weight
  public :: check_outtiming, check_lastts, count_step_flag, write_outstep_note
  integer(I4), public :: write_flag, lasttime_flag

  ! -- local
  real(DP), parameter :: ROUND_FACT = 4.00E+00_DP

  contains

  subroutine check_insol(bsum, rsum)
  !*********************************************************************************************
  ! check_insol -- Check inner solution
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: bsum, rsum
    ! -- local
    real(DP) :: rerr
    !-------------------------------------------------------------------------------------------
    rerr = sqrt(rsum/bsum)

    if (rerr <= st_ctrl%errtol) then
      st_time%conv_flag = .true.
    else
      st_time%conv_flag = .false.
    end if

  end subroutine check_insol

  subroutine check_abserrmax(x_new, x_pre, nunmax, chmax, xmax)
  !*********************************************************************************************
  ! check_abserrmax -- Check absolute error max norm
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: x_new(:), x_pre(:)
    integer(I4), intent(out) :: nunmax
    real(DP), intent(out) :: chmax, xmax
    ! -- local
    integer(I4) :: i, nun, nun_val
    integer(I4) :: nan_flag
    real(DP) :: ach, aval, bch, bval, xdif_abs, x_abs
    real(DP) :: change, absolute
    !-------------------------------------------------------------------------------------------
    nan_flag = 0 ; nun = 0 ; nun_val = 0
    aval = DZERO ; bval = DZERO ; bch = DZERO ; ach = DZERO ; change = DZERO ; absolute = DZERO
    !$omp parallel do private(i, xdif_abs, x_abs) reduction(max:nan_flag, ach, aval)
    !$acc parallel loop gang vector if(gpu_now) default(present) private(xdif_abs, x_abs)&
    !$acc   reduction(max:nan_flag, ach, aval)
    do i = 1, ncalc
      if (x_new(i) /= x_new(i)) then
        nan_flag = 1
      end if
      x_abs = abs(x_new(i))
      xdif_abs = abs(x_new(i) - x_pre(i))
      if (xdif_abs > ach) then
        ach = xdif_abs
      end if
      if (x_abs > aval) then
        aval = x_abs
      end if
    end do
    !$omp end parallel do
    !$omp parallel do private(i) reduction(max:nun, nun_val)
    !$acc parallel loop gang vector if(gpu_now) default(present) reduction(max:nun, nun_val)
    do i = 1, ncalc
      if (abs(x_new(i) - x_pre(i)) == ach) then
        nun = max(nun, i)
      end if
      if (abs(x_new(i)) == aval) then
        nun_val = max(nun_val, i)
      end if
    end do
    !$omp end parallel do

    if (nan_flag == 0) then
      if (nun > 0) then
        !$acc update self(x_new(nun:nun), x_pre(nun:nun)) if(gpu_now)
        bch = x_new(nun) - x_pre(nun)
      end if
      if (nun_val > 0) then
        !$acc update self(x_new(nun_val:nun_val)) if(gpu_now)
        bval = x_new(nun_val)
      end if
      if (ach >= change) then
        chmax = bch
        nunmax = nun
        change = ach
      end if
      if (aval >= absolute) then
        xmax = bval
        absolute = aval
      end if
    else
      chmax = DZERO
      xmax = transfer(-1_8,DZERO)
      nunmax = 0
    end if

  end subroutine check_abserrmax

  subroutine check_residual(offind, offrow, funcv, fscal, res_fact, dmat, lumat, res_flag,&
                            stnew, stold, hnew, floor_l2, rati_max)
  !*********************************************************************************************
  ! check_residual -- Check residual convergence criteria
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: BLOCKLEN
    use utility_module, only: sum_block, add_sum_block
#ifdef MPI_MSG
    use mpi_utility, only: mpisum_val
#endif
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: funcv(:), fscal(:), res_fact
    real(DP), intent(in) :: dmat(:), lumat(:)
    logical, intent(out) :: res_flag
    real(DP), intent(in), optional :: stnew(:), stold(:), hnew(:)
    real(DP), intent(out), optional :: floor_l2, rati_max
    ! -- local
    integer(I4) :: i, k, viol_num, b, block_num
    real(DP) :: vol_scal, res_val, scal_val, abs_tol, rel_tol, round_val, acc_val, floor_sum
    real(DP) :: tol_val, loc_rati
    logical :: abs_flag, rel_flag, round_flag, stor_flag, sum_flag
#ifdef MPI_MSG
    integer(I4) :: sum_viol
    real(DP) :: sum_floor, all_rati
#endif
    !-------------------------------------------------------------------------------------------
    res_flag = .true.
    if (present(floor_l2)) then
      floor_l2 = DZERO
    end if
    if (present(rati_max)) then
      rati_max = DZERO
    end if
    abs_flag = st_ctrl%res_abs_tol > DZERO ; rel_flag = st_ctrl%res_rel_tol > DZERO
    if (.not. abs_flag .and. .not. rel_flag) then
      return
    end if
    round_flag = present(hnew) ; stor_flag = present(stnew) .and. present(stold)
    sum_flag = round_flag .and. present(floor_l2)

    viol_num = 0 ; loc_rati = DZERO
    vol_scal = len_scal**3 ; acc_val = calc_acc_floor(fscal)
    abs_tol = st_ctrl%res_abs_tol*res_fact ; rel_tol = st_ctrl%res_rel_tol*res_fact
    block_num = (ncalc-1)/BLOCKLEN + 1
    !$omp parallel do private(b, i, k, res_val, scal_val, round_val, tol_val, floor_sum) &
    !$omp             reduction(+:viol_num) reduction(max:loc_rati)
    !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(k,&
    !$acc   res_val, scal_val, round_val, tol_val, floor_sum) reduction(+:viol_num)&
    !$acc   reduction(max:loc_rati)
    do b = 1, block_num
      floor_sum = DZERO
#ifdef ACC_ORDERED_SUM
      !$acc loop seq
#else
      !$acc loop vector private(k, res_val, scal_val, round_val, tol_val)&
      !$acc   reduction(+:floor_sum, viol_num) reduction(max:loc_rati)
#endif
      do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
        res_val = abs(funcv(i))*vol_scal
        scal_val = fscal(i)*vol_scal
        round_val = DZERO
        if (round_flag) then
          round_val = abs(dmat(i))*abs(hnew(i))
          if (stor_flag) then
            round_val = max(abs(stnew(i)), abs(stold(i)))*st_geom%cell_vol(i)*st_time%delt_inv&
                        + round_val
          end if
          !$acc loop seq
          do k = offind(i-1)+1, offind(i)
            round_val = round_val + abs(lumat(k))*abs(hnew(offrow(k)))
          end do
        end if
        if (sum_flag) then
          floor_sum = floor_sum + (ROUND_FACT*UROUND*round_val)**2
        end if
        tol_val = ROUND_FACT*UROUND*round_val*vol_scal
        if (abs_flag) then
          tol_val = max(tol_val, abs_tol)
        end if
        if (rel_flag) then
          tol_val = max(tol_val, acc_val, rel_tol*scal_val)
        end if
        if (.not. rel_flag .or. .not. scal_val <= acc_val) then
          if (.not. res_val <= tol_val) then
            viol_num = viol_num + 1
          end if
          if (tol_val > DZERO) then
            loc_rati = max(loc_rati, res_val/tol_val)
          end if
        end if
      end do
      sum_block(b,1) = floor_sum
    end do
    !$omp end parallel do
    !$acc update self(sum_block) if(gpu_now)
    floor_sum = add_sum_block(block_num, 1)

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(viol_num, "residual criteria violation", sum_viol)
      viol_num = sum_viol
      if (sum_flag) then
        ! -- Sum value for MPI (val)
          call mpisum_val(floor_sum, "residual rounding floor", sum_floor)
        floor_sum = sum_floor
      end if
      if (present(rati_max)) then
        ! -- Max value for MPI (val)
          call mpimax_val(loc_rati, "residual ratio maximum", all_rati)
        loc_rati = all_rati
      end if
    end if
#endif
    if (viol_num /= 0) then
      res_flag = .false.
    end if
    if (sum_flag) then
      floor_l2 = floor_sum
    end if
    if (present(rati_max)) then
      rati_max = loc_rati
    end if

  end subroutine check_residual

  subroutine calc_res_weight(offind, offrow, dmat, lumat, fscal, stnew, stold, hnew, res_wgt)
  !*********************************************************************************************
  ! calc_res_weight -- Calculate residual weight from the residual convergence criteria
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: dmat(:), lumat(:)
    real(DP), intent(in) :: fscal(:), stnew(:), stold(:), hnew(:)
    real(DP), intent(out) :: res_wgt(:)
    ! -- local
    integer(I4) :: i, k
    real(DP) :: vol_scal, scal_val, abs_tol, rel_tol, round_val, allow_val, acc_val
    logical :: abs_flag, rel_flag
    !-------------------------------------------------------------------------------------------
    abs_flag = st_ctrl%res_abs_tol > DZERO ; rel_flag = st_ctrl%res_rel_tol > DZERO
    vol_scal = len_scal**3 ; acc_val = calc_acc_floor(fscal)
    abs_tol = st_ctrl%res_abs_tol ; rel_tol = st_ctrl%res_rel_tol
    !$omp parallel do private(i, k, scal_val, round_val, allow_val)
    !$acc parallel loop gang vector if(gpu_now) default(present) private(k, scal_val,&
    !$acc   round_val, allow_val)
    do i = 1, ncalc
      scal_val = fscal(i)*vol_scal
      round_val = max(abs(stnew(i)), abs(stold(i)))*st_geom%cell_vol(i)*st_time%delt_inv&
                  + abs(dmat(i))*abs(hnew(i))
      do k = offind(i-1)+1, offind(i)
        round_val = round_val + abs(lumat(k))*abs(hnew(offrow(k)))
      end do
      allow_val = ROUND_FACT*UROUND*round_val*vol_scal
      if (abs_flag) then
        allow_val = allow_val + abs_tol
      end if
      if (rel_flag) then
        allow_val = allow_val + rel_tol*scal_val
      end if
      if (rel_flag .and. scal_val <= acc_val) then
        res_wgt(i) = DZERO
      else if (allow_val > DZERO) then
        res_wgt(i) = vol_scal/allow_val
      else
        res_wgt(i) = DZERO
      end if
    end do
    !$omp end parallel do

  end subroutine calc_res_weight

  subroutine check_outtiming()
  !*********************************************************************************************
  ! check_outtiming -- check output timing
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: step_flag
    !-------------------------------------------------------------------------------------------
    step_flag = count_step_flag()

    if (step_flag > 0) then
      write_flag = 1
    else if (st_time%current_t >= st_sim%end_time) then
      write_flag = 1
    else if (st_time%conv_flag .and. (st_sim%sim_type /= 1 .or. st_ctrl%outstep_type == 1)) then
      write_flag = 1
    else
      write_flag = 0
    end if

  end subroutine check_outtiming

  subroutine check_lastts()
  !*********************************************************************************************
  ! check_lastts -- Check last time step
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    if (st_time%current_t >= st_sim%end_time) then
      lasttime_flag = 1
    else if (st_time%conv_flag .and. st_sim%sim_type == -1) then
      lasttime_flag = 1
    else
      lasttime_flag = 0
    end if

  end subroutine check_lastts

  subroutine write_outstep_note()
  !*********************************************************************************************
  ! write_outstep_note -- Write a note on output steps in log file
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DONE, TIMELEN
    use utility_module, only: log_fnum
    use initial_module, only: st_grid, st_out_type, st_out_unit, st_out_time, st_out_step
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4) :: outtime_list(15)
    real(DP) :: min_outstep, outrec_num, outbyte_num
    real(DP) :: outstep_list(15), outcell_list(15)
    logical :: outuse_list(15)
    character(4) :: outname_list(15)
    character(TIMELEN) :: outunit_list(15)
    !-------------------------------------------------------------------------------------------
    outname_list = ["head", "rest", "srat", "wtab", "mass", "velc", "rivr", "lakr", "sufr",&
                    "dunr", "horr", "seal", "well", "rech", "wrat"]
    outstep_list = [st_out_step%head, st_out_step%rest, st_out_step%srat, st_out_step%wtab,&
                    st_out_step%mass, st_out_step%velc, st_out_step%rivr, st_out_step%lakr,&
                    st_out_step%sufr, st_out_step%dunr, st_out_step%horr, st_out_step%seal,&
                    st_out_step%well, st_out_step%rech, st_out_step%wrat]
    outtime_list = [st_out_time%head, st_out_time%rest, st_out_time%srat, st_out_time%wtab,&
                    st_out_time%mass, st_out_time%velc, st_out_time%rivr, st_out_time%lakr,&
                    st_out_time%sufr, st_out_time%dunr, st_out_time%horr, st_out_time%seal,&
                    st_out_time%well, st_out_time%rech, st_out_time%wrat]
    outunit_list = [character(TIMELEN) :: st_out_unit%head, st_out_unit%rest, st_out_unit%srat,&
                    st_out_unit%wtab, st_out_unit%mass, st_out_unit%velc, st_out_unit%rivr,&
                    st_out_unit%lakr, st_out_unit%sufr, st_out_unit%dunr, st_out_unit%horr,&
                    st_out_unit%seal, st_out_unit%well, st_out_unit%rech, st_out_unit%wrat]
    outuse_list = [.true., .true., st_out_type%srat /= 0, st_out_type%wtab /= 0,&
                   st_out_type%mass /= 0, st_out_type%velc /= 0, st_out_type%rivr /= 0,&
                   st_out_type%lakr /= 0, st_out_type%sufr /= 0, st_out_type%dunr /= 0,&
                   st_out_type%horr /= 0, st_out_type%seal /= 0, st_out_type%well /= 0,&
                   st_out_type%rech /= 0, st_out_type%wrat /= 0]
    outcell_list(:) = real(st_grid%nx, DP)*real(st_grid%ny, DP)
    outcell_list([1, 3, 12, 13]) = outcell_list([1, 3, 12, 13])*st_grid%nz
    outcell_list(6) = 3.00_DP*outcell_list(6)*st_grid%nz
    outcell_list([2, 5]) = DZERO

    min_outstep = st_sim%end_time - st_time%current_t
    do i = 1, size(outname_list)
      if (outuse_list(i) .and. outstep_list(i) > DZERO) then
        min_outstep = min(min_outstep, outstep_list(i))
      end if
    end do

    if (st_mpi%rank == 0 .and. st_sim%sim_type /= -1) then
      if ((st_sim%sim_type == 0 .or. st_ctrl%outstep_type == 1) .and.&
          min_outstep < st_sim%end_time - st_time%current_t) then
        write(log_fnum,'(a)') "Time steps are cut to land on output times. The shortest "//&
                              "output interval limits the time step."
        outrec_num = aint((st_sim%end_time - st_time%current_t)/min_outstep)
        do i = 1, size(outname_list)
          if (.not. outuse_list(i) .or. outstep_list(i) /= min_outstep) then
            cycle
          end if
          if (outcell_list(i) > DZERO) then
            outbyte_num = outrec_num*4.00_DP*(DONE + outcell_list(i))
            write(log_fnum,'(3a,i0,3a,es8.2,a,es7.1,a)') "Shortest output interval: ",&
              outname_list(i), " every ", outtime_list(i), " ", trim(outunit_list(i)),&
              ", about ", outrec_num, " records and ", outbyte_num, " bytes by the end time."
          else if (outname_list(i) == "rest") then
            write(log_fnum,'(3a,i0,3a,es8.2,a)') "Shortest output interval: ", outname_list(i),&
              " every ", outtime_list(i), " ", trim(outunit_list(i)), ", about ", outrec_num,&
              " records (the file is overwritten each time)."
          else
            write(log_fnum,'(3a,i0,3a,es8.2,a)') "Shortest output interval: ", outname_list(i),&
              " every ", outtime_list(i), " ", trim(outunit_list(i)), ", about ", outrec_num,&
              " records."
          end if
        end do
      end if
      if (st_sim%sim_type == 1 .and. st_ctrl%outstep_type == 0 .and.&
          any(outuse_list .and. outstep_list > DZERO)) then
        write(log_fnum,'(a,*(a,:,", "))',advance='no') "Written at the input changes and "//&
          "the end, as outstep_type = 0 does not use a positive *_time: ",&
          pack(outname_list, outuse_list .and. outstep_list > DZERO)
        write(log_fnum,'(a)') "."
      end if
      if (any(outuse_list .and. outstep_list < DZERO)) then
        write(log_fnum,'(a,*(a,:,", "))',advance='no') "Written only at the end (the time "//&
          "step is not cut): ", pack(outname_list, outuse_list .and. outstep_list < DZERO)
        write(log_fnum,'(a)') "."
      end if
    end if

  end subroutine write_outstep_note

  function calc_acc_floor(fscal) result(acc_val)
  !*********************************************************************************************
  ! calc_acc_floor -- Calculate the floor of the residual scale relative to the largest cell
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: fscal(:)
    ! -- local
    integer(I4) :: i
    real(DP), parameter :: ACC_REL = 1.00E-09_DP
    real(DP) :: smax
    real(DP) :: acc_val
#ifdef MPI_MSG
    real(DP) :: all_max
#endif
    !-------------------------------------------------------------------------------------------
    smax = DZERO
    !$omp parallel do private(i) reduction(max:smax)
    !$acc parallel loop gang vector if(gpu_now) default(present) reduction(max:smax)
    do i = 1, ncalc
      smax = max(smax, fscal(i))
    end do
    !$omp end parallel do
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Max value for MPI (val)
        call mpimax_val(smax, "residual scale maximum", all_max)
      smax = all_max
    end if
#endif
    acc_val = ACC_REL*smax*len_scal**3

  end function calc_acc_floor

  function count_step_flag() result(flag_num)
  !*********************************************************************************************
  ! count_step_flag -- Count step flags
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_step_flag
    ! -- inout

    ! -- local
    integer(I4) :: flag_num
    !-------------------------------------------------------------------------------------------
    flag_num = st_step_flag%rech + st_step_flag%well + st_step_flag%seal + st_step_flag%prec +&
               st_step_flag%evap + st_step_flag%riwl + st_step_flag%riwd + st_step_flag%ribl +&
               st_step_flag%ride + st_step_flag%riwi + st_step_flag%rile + st_step_flag%ribk +&
               st_step_flag%ribt + st_step_flag%lawl + st_step_flag%lawd + st_step_flag%labl +&
               st_step_flag%laar + st_step_flag%labk + st_step_flag%labt + st_step_flag%rfra +&
               st_step_flag%weks + st_step_flag%weke

  end function count_step_flag

end module check_simulation

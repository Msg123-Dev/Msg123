module nonlinear_solution
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: BLOCKLEN, DZERO, DONE, DHALF, DTWO, DSMAL
  use types_module, only: sol_set, matrix_set
  use utility_module, only: log_fnum, sum_block, st_mpi, add_sum_block, gpu_now, gpu_run
  use initial_module, only: st_sim, st_ctrl, st_schm
  use read_input, only: len_scal, len_scal_inv, z_base
  use check_condition, only: st_out_fnum
  use set_cell, only: ncalc, ncals
  use make_cell, only: st_geom
  use prep_calculation, only: st_time
  use calc_function, only: calc_func
  use calc_simulation, only: calc_l2norm2
  use calc_column, only: set_column_bound, solve_column
#ifdef MPI_MSG
  use mpi_utility, only: mpisum_val
  use mpi_solve, only: senrec_rvectv
#endif

  implicit none
  private
  public :: allocate_nonlin, calc_numsol
  integer(I4), public :: noconv_num = 0

  ! -- local
  integer(I4), parameter :: MAXSTEP_RUN_MAX = 5, STAGN_RUN_MAX = 10, CYCLE_RUN_MAX = 100
  integer(I4), parameter :: WPASS_RUN_MAX = 1, ROLL_RUN_MAX = 2, MAXCOL_PASS = 10
  real(DP), parameter :: VARMAX = 1.00E+03_DP, XMAX = 1.00E+04_DP
  real(DP), parameter :: STAGN_FLOOR = 1.00E-04_DP, CYCLE_RTOL = 1.00E-03_DP
  real(DP), parameter :: XMAX_INV = 1.00E-04_DP
  real(DP), parameter :: RES_FIRST = 1.00E-02_DP, RES_SAFE = 1.00E-01_DP, ETA_MAX = 0.9_DP
  real(DP), allocatable :: new_func(:), jacvec(:), func_scal(:), res_wgt(:)
  real(DP) :: qext_sum = DZERO

  contains

  subroutine allocate_nonlin()
  !*********************************************************************************************
  ! allocate_nonlin -- Allocate for nonlinear solution work arrays
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(new_func(ncalc), jacvec(ncalc), func_scal(ncalc), res_wgt(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      new_func(i) = DZERO ; jacvec(i) = DZERO ; func_scal(i) = DZERO ; res_wgt(i) = DZERO
    end do
    !$omp end parallel do

  end subroutine allocate_nonlin

  subroutine calc_numsol(st_kryl, st_amgt, st_coef, st_sol, st_mat)
  !*********************************************************************************************
  ! calc_numsol -- Calculate numerical solution
  !*********************************************************************************************
    ! -- modules
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use constval_module, only: VARLEN
    use types_module, only: kryl_set, amgt_set, coef_set
    use utility_module, only: write_err_stop
    use initial_module, only: st_out_step, st_out_unit
    use set_boundary, only: surfonly_reg
    use make_linearsystem, only: make_matvec
    use check_simulation, only: check_abserrmax, check_residual
    use linear_solution, only: solve_linalg, in_iter
    use time_module, only: check_outstep, set_valexc
#ifdef MPI_MSG
    use mpi_solve, only: check_mpimaxerr, bcast_convinfo
#endif
    ! -- inout
    type(kryl_set), intent(inout) :: st_kryl
    type(amgt_set), intent(inout) :: st_amgt
    type(coef_set), intent(inout) :: st_coef
    type(sol_set), intent(inout) :: st_sol
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i, b, block_num
    integer(I4) :: out_iter
    integer(I4) :: max_num, conv_fnum
    integer(I4) :: back_iter, beta_iter, maxstep_run, stagn_run, cycle_run, wpass_run, beta_run
    integer(I4) :: roll_run
    character(VARLEN) :: cxyzn
    real(DP) :: max_var, max_unk, check_val
    real(DP) :: conv_dmat, conv_rhs, conv_head, conv_var, mass_error_pre, mass_error_min
    real(DP) :: l2norm_new, l2norm_pre, l2norm_jac, lambda, eater, gradient, max_step
    real(DP) :: l2_line
    real(DP) :: res_l1, qext_l1, mass_error
    real(DP) :: res_fact, step_pnorm, step_lmax, step_change, res_floor2, res_rati
    logical :: back_flag, res_flag, maxs_flag, stagn_flag, cycle_flag
    logical :: head_change_flag, wpass_flag, beta_flag, pic_retry_flag, floor_step_flag
    logical :: head_pass_flag, column_flag, column_done, deep_flag
#ifdef MPI_MSG
    real(DP) :: sum_l2
    real(DP) :: var_max, unk_max, var_abs_max
#endif
    ! -- format
    10 format(//1x,"CURRENT TIME : ",es18.11,1x,"(",a,")",20x,"TIME STEP : ",&
              es18.11,1x,"(SEC)",/,1x,95("-"),/,1x,&
              " OUTER INNER BACK BETA    MAXIMUM           MAXIMUM   DIAGONAL RIGHT HAND    &
              &UNKNOWN       MASS",/,1x,&
              "                           CHANGE              CELL     MATRIX     VECTOR      &
              &VALUE      ERROR",/,1x,95("-"))
    11 format(1X,2(i6),2(i5),es11.3,a18,4(es11.3))
    12 format(1X,"Didn't converge due to maximum value or change")
    13 format(1X,"Stop due to maximum value or change in backtracking")
    14 format(1X,"Stop due to maximum number of nonlinear iteration")
    15 format(1X,"Didn't converge in steady state calculation")
    16 format(1X,"SUM OF |MASS BALANCE RESIDUAL| = ",es11.3," (m3/s)")
    17 format(1X,"Stop due to stagnation of mass balance error")
    18 format(1X,"Accept the non-converged step (noconv_type = 1)")
    19 format(1X,"Stop due to cycling of mass balance error")
    20 format(1X,"Line search passed with the residual-weighted merit.")
    21 format(1X,"Stop due to maximum number of beta condition failures")
    22 format(1X,"Stop due to repeated full rollback in backtracking")
    !-------------------------------------------------------------------------------------------
#ifdef _OPENACC
    gpu_now = gpu_run
    !$acc enter data copyin(st_sol, st_coef) if(gpu_now)
    !$acc enter data copyin(st_sol%head_new, st_sol%stor_old, st_sol%stor_new, st_sol%srat_new,&
    !$acc   st_sol%rel_perm, st_sol%surf_head, st_sol%surf_rati) if(gpu_now)
    !$acc enter data create(st_sol%head_pre, st_sol%head_change, st_coef%temp_rhs,&
    !$acc   st_coef%dstor_dpsi, st_coef%rivd, st_coef%lakd, st_coef%stod, st_coef%sead,&
    !$acc   st_coef%dmats, st_coef%recd, st_coef%dkr_dpsi, st_coef%cond, st_coef%surd,&
    !$acc   st_coef%over_riv, st_coef%deri_r, st_coef%deri_ks_riv, st_coef%delh_r,&
    !$acc   st_coef%rel_riv, st_coef%tran_riv, st_coef%dkr_riv, st_coef%over_lak,&
    !$acc   st_coef%deri_l, st_coef%deri_ks_lak, st_coef%delh_l, st_coef%rel_lak,&
    !$acc   st_coef%tran_lak, st_coef%dkr_lak, st_coef%over_sur, st_coef%deri_s,&
    !$acc   st_coef%deri_ks_sur, st_coef%delh_s, st_coef%tran_sur, st_coef%deri_sea,&
    !$acc   st_coef%deri_ks_sea, st_coef%delh_sea, st_coef%rel_sea, st_coef%tran_sea,&
    !$acc   st_coef%weld, st_coef%deri_wrat, new_func, jacvec, func_scal, res_wgt) if(gpu_now)
#endif
    conv_fnum = st_out_fnum%conv ; eater = DHALF ; maxstep_run = 0
    head_change_flag = .false. ; floor_step_flag = .false. ; head_pass_flag = .false.
    stagn_run = 0 ; mass_error_pre = DZERO ; stagn_flag = .false.
    cycle_run = 0 ; mass_error_min = DZERO ; cycle_flag = .false. ; wpass_run = 0
    beta_run = 0 ; beta_flag = .false. ; roll_run = 0 ; pic_retry_flag = .false.
    res_l1 = DZERO ; qext_l1 = DZERO ; mass_error = DZERO ; check_val = huge(1.00_DP)
    column_done = .false.
    column_flag = st_ctrl%column_type == 1 .and. st_ctrl%picard_iter >= 0 .and.&
                  st_sim%sim_type /= -1
    ! -- Set for backtracking (backtr)
      call set_backtr(st_sol, st_mat, max_step)

    outer_loop : do out_iter = 1, st_ctrl%maxout_iter
      st_time%out_iter = out_iter

      if (st_time%out_iter == 1) then
        if (st_mpi%rank == 0) then
          write(conv_fnum,10) st_time%now_time, trim(st_sim%cal_unit), st_time%delt
        end if
        !$omp parallel do private(i)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do i = 1, ncalc
          new_func(i) = DZERO
        end do
        !$omp end parallel do
      else
        l2norm_pre = l2norm_new
      end if

      if (st_ctrl%picard_iter < 0) then
        st_time%form_switch = 0
      else if (st_time%out_iter > st_ctrl%picard_iter) then
        st_time%form_switch = 1
      else
        st_time%form_switch = 0
      end if
      if (st_sim%sim_type == -1 .and. roll_run == ROLL_RUN_MAX) then
        st_time%form_switch = 0 ; roll_run = 0 ; pic_retry_flag = .true.
      end if

      back_iter = 0 ; beta_iter = 0 ; res_floor2 = DZERO
      back_flag = .false. ; wpass_flag = .false.

      if (st_time%out_iter == 1 .and. column_flag) then
        ! -- Solve columns at the start of a time step (column_start)
          call run_column_start(st_mat, st_sol)
      end if

      ! -- Reset coefficients matrix and constant vector (matvec)
        call reset_matvec(st_mat)

      if (st_sim%sim_type == -1) then
        ! -- Calculate surface water level (surfw)
          call calc_surfw(st_sol)
      end if

      ! leave out the slopes to the deeper cells after a full rollback
      deep_flag = st_time%form_switch == 1 .and. roll_run == 0
      ! -- Make coefficients matrix and constant vector (matvec)
        call make_matvec(new_func, deep_flag, func_scal, qext_sum, st_coef, st_sol, st_mat)

      if (st_sim%sim_type == -1 .and. st_ctrl%conv_type == 1) then
        if (st_time%out_iter == 1) then
          res_fact = RES_FIRST
        else
          res_fact = DONE
        end if
        ! -- Check residual convergence (residual)
          call check_residual(st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                              st_mat%array_var(1)%rhs, func_scal, res_fact,&
                              st_mat%array_var(1)%dmat, st_mat%array_var(1)%lumat, res_flag,&
                              hnew=st_sol%head_new, floor_l2=res_floor2)
        if (st_time%out_iter > 1) then
          res_flag = res_flag .and. head_change_flag
        end if
        if (res_flag) then
          st_time%conv_flag = .true.
          ! -- Calculate surface water level (surfw)
            call calc_surfw(st_sol)
          if (st_out_step%rest == DZERO) then
            ! -- Write restart file (rest)
              call write_rest(st_sol)
          else if (check_outstep(st_out_step%rest, st_out_unit%rest)) then
            ! -- Write restart file (rest)
              call write_rest(st_sol)
          end if
          exit outer_loop
        end if
      end if

      if (st_time%out_iter == 1) then
        ! -- Calculate l2 norm square (resl2norm2)
          call calc_l2norm2(st_mat%crs_index(1)%unknow, st_mat%array_var(1)%rhs, l2norm_new)
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Sum value for MPI (val)
            call mpisum_val(l2norm_new, "initial function l2-norm", sum_l2)
          l2norm_new = sum_l2
        end if
#endif
        l2norm_pre = l2norm_new
      end if

      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, st_mat%nreg_num
        st_sol%head_pre(i) = st_sol%head_new(i)
        st_sol%head_change(i) = DZERO
      end do
      !$omp end parallel do

      st_time%conv_flag = .false. ; head_change_flag = .false.
      if (st_sim%sim_type /= -1) then
        st_ctrl%errtol = eater
      else
        st_ctrl%errtol = XMAX_INV**3
      end if
      if (ieee_is_nan(l2norm_pre) .and. st_sim%sim_type /= -1) then
        if (st_mpi%rank == 0) then
          write(log_fnum,'(a)') "Nan detected."
        end if
        exit outer_loop
      else if (ieee_is_nan(l2norm_pre)) then
        if (st_mpi%rank == 0) then
          write(conv_fnum,15)
        end if
        if (len(surfonly_reg) == 0) then
          call write_err_stop("Nan detected in the steady state calculation.")
        else if (st_sim%reg_neib == 0) then
          call write_err_stop("Nan detected in the steady state calculation. Regions "//&
                              "whose only outlet is the ground surface: "//surfonly_reg)
        else
          call write_err_stop("Nan detected in the steady state calculation. The only "//&
                              "outlet of the calculation domain is the ground surface.")
        end if
      end if
      if (l2norm_pre > DZERO) then
      ! -- Solve linear algebra (linalg)
        call solve_linalg(l2norm_pre, st_sol%head_change, st_kryl, st_amgt, st_mat, l2norm_jac)
      else
        l2norm_jac = DZERO ; st_time%conv_flag = .true.
      end if

      ! -- Limit the step length (limit_step)
        call limit_step(roll_run, max_step, st_coef%stod, st_mat, st_sol, step_pnorm, step_lmax)

      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, st_mat%nreg_num
        st_sol%head_new(i) = st_sol%head_pre(i) + st_sol%head_change(i)
      end do
      !$omp end parallel do

      ! -- Check absolute error max norm
        call check_abserrmax(st_sol%head_new, st_sol%head_pre, max_num, max_var, max_unk)

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Check mpi max error (mpimaxerr)
          max_unk = max_unk*len_scal + z_base
          call check_mpimaxerr(max_var, max_unk, var_abs_max, unk_max, var_max)
        check_val = var_abs_max*len_scal ; max_unk = unk_max
      else
        check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
        var_max = max_var
      end if
#else
      check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
#endif
      if (st_time%conv_flag .and. .not. ieee_is_nan(max_unk)) then
          st_time%conv_flag = .false.
        if (check_val <= st_ctrl%criteria .and. max_unk < XMAX) then
          st_time%conv_flag = .true. ; head_change_flag = .true.
        end if
      else if (ieee_is_nan(max_unk) .and. st_sim%sim_type /= -1) then
        if (st_mpi%rank == 0) then
          write(log_fnum,'(a)') "Nan detected."
        end if
        st_time%conv_flag = .false.
        exit outer_loop
      else if (ieee_is_nan(max_unk) .and. st_sim%sim_type == -1) then
        if (st_mpi%rank == 0) then
          write(conv_fnum,15)
        end if
        if (len(surfonly_reg) == 0) then
          call write_err_stop("Nan detected in the steady state calculation.")
        else if (st_sim%reg_neib == 0) then
          call write_err_stop("Nan detected in the steady state calculation. Regions "//&
                              "whose only outlet is the ground surface: "//surfonly_reg)
        else
          call write_err_stop("Nan detected in the steady state calculation. The only "//&
                              "outlet of the calculation domain is the ground surface.")
        end if
      end if

      if (st_time%form_switch == 0 .and. st_ctrl%picard_btr > 0 .and.&
          .not. st_time%conv_flag) then
        ! -- Run backtracking for the picard iteration (picbtr)
          call run_picbtr(check_val, l2norm_pre, st_mat, back_iter, l2norm_new, new_func,&
                          st_sol)
        ! -- Check absolute error max norm
          call check_abserrmax(st_sol%head_new, st_sol%head_pre, max_num, max_var, max_unk)
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Check mpi max error (mpimaxerr)
            max_unk = max_unk*len_scal + z_base
            call check_mpimaxerr(max_var, max_unk, var_abs_max, unk_max, var_max)
          check_val = var_abs_max*len_scal ; max_unk = unk_max
        else
          check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
          var_max = max_var
        end if
#else
        check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
#endif
      end if

      if (st_time%form_switch == 1 .and.&
          (.not. st_time%conv_flag .or. st_ctrl%conv_type == 1)) then
        step_change = check_val
        if (st_time%conv_flag .and. .not. floor_step_flag .and. res_floor2 > DZERO .and.&
            l2norm_pre <= res_floor2) then
          maxs_flag = .false. ; gradient = DZERO ; floor_step_flag = .true.
        else
          ! -- Run backtracking (backtr)
            call run_backtr(wpass_run, l2norm_pre, max_step, step_pnorm, step_lmax,&
                            st_coef%temp_rhs, column_flag, st_mat, back_iter, beta_iter,&
                            l2norm_new, l2norm_jac, lambda, new_func, back_flag, st_sol,&
                            gradient, maxs_flag, wpass_flag, column_done)
        end if
        beta_run = beta_run + beta_iter
        if (wpass_flag) then
          wpass_run = wpass_run + 1
        end if
        if (back_flag) then
          roll_run = roll_run + 1
        else
          roll_run = 0 ; pic_retry_flag = .false.
        end if
        if (maxs_flag) then
          maxstep_run = maxstep_run + 1
        else
          maxstep_run = 0
        end if
        if (maxstep_run == MAXSTEP_RUN_MAX) then
          back_flag = .true.
        end if
        ! -- Check absolute error max norm
          call check_abserrmax(st_sol%head_new, st_sol%head_pre, max_num, max_var, max_unk)
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Check mpi max error (mpimaxerr)
            max_unk = max_unk*len_scal + z_base
            call check_mpimaxerr(max_var, max_unk, var_abs_max, unk_max, var_max)
          check_val = var_abs_max*len_scal ; max_unk = unk_max
        else
          check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
          var_max = max_var
        end if
#else
        check_val = abs(max_var)*len_scal ; max_unk = abs(max_unk*len_scal + z_base)
#endif
        if ((check_val >= VARMAX .or. max_unk >= XMAX) .and. st_sim%sim_type /= -1) then
          back_flag = .true.
        else if (check_val <= st_ctrl%criteria .and. max_unk < XMAX .and.&
                 .not. (back_flag .and. (st_sim%sim_type /= -1 .or. st_ctrl%conv_type == 0 .or.&
                                         step_change > st_ctrl%criteria))) then
          st_time%conv_flag = .true. ; head_change_flag = .true.
        else if (st_sim%sim_type == -1) then
          back_flag = .false.
        end if
        if (.not. back_flag) then
          ! -- Set Eisenstat-Walker forcing term (eise_walk)
            call set_eise_walk(l2norm_new, l2norm_pre, l2norm_jac, gradient,&
                               head_change_flag, eater)
        end if
      end if

      if (back_iter == 0) then
        ! -- Calculate function value (func)
          call calc_func(st_sol%stor_old, st_sol%surf_head, st_mat, st_sol%stor_new,&
                         st_sol%head_new, st_sol%srat_new, st_sol%rel_perm, st_sol%surf_rati,&
                         new_func, func_scal, qext_sum)
        ! -- Calculate l2 norm square (resl2norm2)
          call calc_l2norm2(st_mat%crs_index(1)%unknow, new_func, l2norm_new)
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Sum value for MPI (val)
            call mpisum_val(l2norm_new, "new function l2-norm", sum_l2)
          l2norm_new = sum_l2
        end if
#endif
      end if
      cxyzn = "" ; conv_dmat = DZERO ; conv_rhs = DZERO ; conv_head = DZERO
#ifdef MPI_MSG
      if (max_var == var_max .and. max_num > 0) then
#else
      if (max_num > 0) then
#endif
        !$acc update self(st_mat%array_var(1)%dmat(max_num:max_num),&
        !$acc   st_mat%array_var(1)%rhs(max_num:max_num), st_sol%head_new(max_num:max_num))&
        !$acc   if(gpu_now)
        cxyzn = get_cnum(max_num)
        conv_dmat = st_mat%array_var(1)%dmat(max_num)*len_scal**2
        conv_rhs = st_mat%array_var(1)%rhs(max_num)*len_scal**3
        conv_head = st_sol%head_new(max_num)*len_scal + z_base
      end if
#ifdef MPI_MSG
      ! -- Bcast converge information (convinfo)
        call bcast_convinfo(conv_dmat, conv_rhs, conv_head, max_var, cxyzn)
#endif
      conv_var = max_var*len_scal
      block_num = (ncalc-1)/BLOCKLEN + 1
      !$omp parallel do private(b, i, res_l1)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(res_l1)
      do b = 1, block_num
        res_l1 = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:res_l1)
#endif
        do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
          res_l1 = res_l1 + abs(new_func(i))
        end do
        sum_block(b,1) = res_l1
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      res_l1 = add_sum_block(block_num, 1)
      qext_l1 = qext_sum
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(res_l1, "residual l1-norm", sum_l2)
        res_l1 = sum_l2
        ! -- Sum value for MPI (val)
          call mpisum_val(qext_l1, "external flux l1-norm", sum_l2)
        qext_l1 = sum_l2
      end if
#endif
      res_l1 = res_l1*len_scal**3 ; qext_l1 = qext_l1*len_scal**3
      if (qext_l1 > DZERO) then
        mass_error = res_l1/qext_l1
      else
        mass_error = DZERO
      end if
      if (st_mpi%rank == 0) then
        write(conv_fnum,11) st_time%out_iter, in_iter, back_iter, beta_iter, conv_var,&
                            trim(adjustl(cxyzn)), conv_dmat, conv_rhs, conv_head, mass_error
        if (wpass_flag) then
          write(conv_fnum,20)
        end if
      end if

      head_pass_flag = head_pass_flag .or. head_change_flag
      if (head_pass_flag .and. st_ctrl%conv_type == 1 .and. st_sim%sim_type /= -1) then
        ! -- Check residual convergence (residual)
          call check_residual(st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow, new_func,&
                              func_scal, DONE, st_mat%array_var(1)%dmat,&
                              st_mat%array_var(1)%lumat, res_flag, st_sol%stor_new,&
                              st_sol%stor_old, st_sol%head_new, rati_max=res_rati)
        st_time%conv_flag = st_time%conv_flag .and. res_flag
        if (st_time%form_switch == 1 .and. .not. back_flag .and. res_rati > DZERO) then
          eater = max(eater, min(ETA_MAX, RES_SAFE/res_rati))
        end if
      end if
      if (.not. st_time%conv_flag) then
        if (mass_error > STAGN_FLOOR .and. mass_error >= mass_error_pre) then
          stagn_run = stagn_run + 1
        else
          stagn_run = 0
        end if
        mass_error_pre = mass_error
        if (st_time%form_switch == 1) then
          if (mass_error > DZERO .and. mass_error >= mass_error_min*(DONE - CYCLE_RTOL)) then
            cycle_run = cycle_run + 1
          else
            cycle_run = 0 ; wpass_run = 0
          end if
          if (mass_error_min <= DZERO .or. mass_error < mass_error_min) then
            mass_error_min = mass_error
          end if
        end if
        if (stagn_run == STAGN_RUN_MAX .and. .not. back_flag) then
          back_flag = .true. ; stagn_flag = .true.
        else if (cycle_run == CYCLE_RUN_MAX .and. .not. back_flag) then
          back_flag = .true. ; cycle_flag = .true.
        else if (st_ctrl%maxbeta_iter > 0 .and. beta_run > st_ctrl%maxbeta_iter .and.&
                 .not. back_flag) then
          back_flag = .true. ; beta_flag = .true.
        end if
      end if

      ! check outer_loop
      if (st_time%conv_flag .and. (st_sim%sim_type /= -1 .or. st_ctrl%conv_type == 0)) then
        ! -- Calculate surface water level (surfw)
          call calc_surfw(st_sol)
        if (st_out_step%rest == DZERO) then
          ! -- Write restart file (rest)
            call write_rest(st_sol)
        else if (check_outstep(st_out_step%rest, st_out_unit%rest)) then
          ! -- Write restart file (rest)
            call write_rest(st_sol)
        end if
        exit outer_loop
      else if (back_flag .and. st_sim%sim_type /= -1) then
        if (st_mpi%rank == 0) then
          if (stagn_flag) then
            write(conv_fnum,17)
          else if (cycle_flag) then
            write(conv_fnum,19)
          else if (beta_flag) then
            write(conv_fnum,21)
          else
            write(conv_fnum,13)
          end if
        end if
        exit outer_loop
      else if (st_sim%sim_type == -1 .and. (st_time%out_iter == st_ctrl%maxout_iter .or.&
               (roll_run == ROLL_RUN_MAX .and. pic_retry_flag))) then
        if (st_mpi%rank == 0) then
          if (roll_run == ROLL_RUN_MAX .and. pic_retry_flag) then
            write(conv_fnum,22)
          end if
          write(conv_fnum,15)
        end if
        st_time%conv_flag = .false.
        exit outer_loop
      else if (st_time%out_iter == st_ctrl%maxout_iter) then
        if (st_mpi%rank == 0) then
          write(conv_fnum,14)
        end if
        exit outer_loop
      else if ((abs(conv_var) >= VARMAX .or. max_unk >= XMAX) .and. st_sim%sim_type /= -1) then
        if (st_mpi%rank == 0) then
          write(conv_fnum,12)
        end if
        exit outer_loop
      end if

      if (column_flag .and. st_time%form_switch == 1 .and. back_iter > 0 .and.&
          .not. column_done) then
        l2_line = l2norm_new
        ! -- Solve columns that the linear solution missed (column)
          call run_column(lambda, st_coef%temp_rhs, st_mat, new_func, l2norm_new, st_sol)
        if (.not. l2norm_new <= l2_line) then
          ! -- Go back to the heads of the line search (func2norm)
            call calc_funcl2norm(lambda, st_mat, back_iter, new_func, st_sol, l2norm_new)
        end if
      end if

    end do outer_loop

    if (.not. st_time%conv_flag .and. (st_sim%sim_type == -1 .or. st_time%delt*st_sim%dec_fact&
        < max(st_sim%min_step, DSMAL, spacing(st_time%current_t)))) then
      if (st_ctrl%noconv_type == 1 .and. .not. ieee_is_nan(max_unk) .and.&
          .not. ieee_is_nan(l2norm_pre) .and. check_val < VARMAX .and. max_unk < XMAX) then
        st_time%conv_flag = .true. ; noconv_num = noconv_num + 1
        if (st_mpi%rank == 0) then
          write(conv_fnum,18)
          write(log_fnum,'(a,es12.5)') "Warning!! Non-converged step accepted at time ",&
                                       st_time%now_time
        end if
        ! -- Calculate surface water level (surfw)
          call calc_surfw(st_sol)
        if (st_out_step%rest == DZERO) then
          ! -- Write restart file (rest)
            call write_rest(st_sol)
        else if (check_outstep(st_out_step%rest, st_out_unit%rest)) then
          ! -- Write restart file (rest)
            call write_rest(st_sol)
        end if
      else if (st_sim%sim_type == -1) then
        call write_err_stop("Steady state calculation didn't converge.")
      end if
    end if

    if (st_mpi%rank == 0) then
      write(conv_fnum,16) res_l1
      flush(conv_fnum) ; flush(log_fnum)
    end if

    if (.not. st_time%conv_flag .and. st_sim%sim_type /= -1 .and.&
        st_time%delt*st_sim%dec_fact < st_sim%min_step) then
      call write_err_stop("Time Step is too small.")
    end if
#ifdef _OPENACC
    !$acc exit data copyout(st_sol%head_new, st_sol%stor_new, st_sol%srat_new, st_sol%rel_perm,&
    !$acc   st_sol%surf_head, st_sol%surf_rati) delete(st_sol%stor_old, st_sol%head_pre,&
    !$acc   st_sol%head_change, st_coef%temp_rhs, st_coef%dstor_dpsi, st_coef%rivd,&
    !$acc   st_coef%lakd, st_coef%stod, st_coef%sead, st_coef%dmats, st_coef%recd,&
    !$acc   st_coef%dkr_dpsi, st_coef%cond, st_coef%surd, st_coef%over_riv, st_coef%deri_r,&
    !$acc   st_coef%deri_ks_riv, st_coef%delh_r, st_coef%rel_riv, st_coef%tran_riv,&
    !$acc   st_coef%dkr_riv, st_coef%over_lak, st_coef%deri_l, st_coef%deri_ks_lak,&
    !$acc   st_coef%delh_l, st_coef%rel_lak, st_coef%tran_lak, st_coef%dkr_lak,&
    !$acc   st_coef%over_sur, st_coef%deri_s, st_coef%deri_ks_sur, st_coef%delh_s,&
    !$acc   st_coef%tran_sur, st_coef%deri_sea, st_coef%deri_ks_sea, st_coef%delh_sea,&
    !$acc   st_coef%rel_sea, st_coef%tran_sea, new_func, jacvec, func_scal, st_coef%weld,&
    !$acc   st_coef%deri_wrat, res_wgt) if(gpu_now)
    !$acc exit data delete(st_sol, st_coef) if(gpu_now)
    gpu_now = .false.
#endif

    if (st_sim%sim_type == -1) then
      ! -- Set value exchange (valexc)
        call set_valexc(ncals, st_sol%surf_head, st_sol%surf_old)
    end if

  end subroutine calc_numsol

  subroutine run_column_start(st_mat, st_sol)
  !*********************************************************************************************
  ! run_column_start -- Solve all columns at the start of a time step
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_srat_rperm
    ! -- inout
    type(matrix_set), intent(in) :: st_mat
    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: solve_num
    !-------------------------------------------------------------------------------------------
    ! -- Set boundary conditions of the columns (column_bound)
      call set_column_bound()
    ! -- Calculate saturation and relative permeability (srat_rperm)
      call calc_srat_rperm(ncalc, st_sol%head_new, rperm=st_sol%rel_perm)
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(st_sol%head_new)
        call senrec_rvectv(st_sol%rel_perm)
    end if
#endif
    ! -- Solve columns (column)
      call solve_column(DZERO, jacvec, jacvec, st_mat%array_var(1)%dmat,&
                        st_mat%array_var(1)%lumat, .true., st_mat, new_func, st_sol, solve_num)

  end subroutine run_column_start

  subroutine run_column(step, func_pre, st_mat, func_col, l2_func, st_sol)
  !*********************************************************************************************
  ! run_column -- Solve the columns that the linear solution missed and update function value
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: step, func_pre(:)
    type(matrix_set), intent(in) :: st_mat
    real(DP), intent(inout) :: func_col(:), l2_func
    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: solve_num
#ifdef MPI_MSG
    integer(I4) :: sum_solve
    real(DP) :: sum_l2
#endif
    !-------------------------------------------------------------------------------------------
    ! -- Solve columns (column)
      call solve_column(step, func_pre, jacvec, st_mat%array_var(1)%dmat,&
                        st_mat%array_var(1)%lumat, .false., st_mat, func_col, st_sol, solve_num)
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(solve_num, "solved columns", sum_solve)
      solve_num = sum_solve
    end if
#endif
    if (solve_num > 0) then
      ! -- Calculate function value (func)
        call calc_func(st_sol%stor_old, st_sol%surf_head, st_mat, st_sol%stor_new,&
                       st_sol%head_new, st_sol%srat_new, st_sol%rel_perm, st_sol%surf_rati,&
                       func_col, func_scal, qext_sum)
      ! -- Calculate l2 norm square (resl2norm2)
        call calc_l2norm2(st_mat%crs_index(1)%unknow, func_col, l2_func)
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(l2_func, "new function l2-norm", sum_l2)
        l2_func = sum_l2
      end if
#endif
    end if

  end subroutine run_column

  subroutine reset_matvec(st_mat)
  !*********************************************************************************************
  ! reset_matvec -- Reset coefficients matrix and constant vector
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: amg_setflag
    ! -- inout
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. size(st_mat%array_var(1)%lumat) > 0)&
    !$acc   default(present)
    do i = 1, size(st_mat%array_var(1)%lumat)
      st_mat%array_var(1)%lumat(i) = DZERO
    end do
    !$omp end parallel do
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, st_mat%nreg_num
      st_mat%array_var(1)%dmat(i) = DZERO ; st_mat%array_var(1)%rhs(i) = DZERO
    end do
    !$omp end parallel do

    if (st_ctrl%precon_type == 1 .and. amg_setflag == 1) then
      do i = 2, st_ctrl%nlevel
        deallocate(st_mat%array_var(i)%dmat, st_mat%array_var(i)%rhs,&
                   st_mat%array_var(i)%lumat, st_mat%array_var(i)%x)
        deallocate(st_mat%crs_index(i)%offrow, st_mat%crs_index(i)%offind)
        deallocate(st_mat%pro_var(i)%pindex, st_mat%pro_var(i)%poffrow, st_mat%pro_var(i)%pval)
        deallocate(st_mat%res_var(i)%rindex, st_mat%res_var(i)%roffrow, st_mat%res_var(i)%rval)
      end do
    end if

  end subroutine reset_matvec

  subroutine calc_surfw(st_sol)
  !*********************************************************************************************
  ! calc_surfw -- Calculate surface water level
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: set_surfw_head
    ! -- inout
    type(sol_set), intent(inout) :: st_sol
    ! -- local

    !-------------------------------------------------------------------------------------------
    ! -- Set surface water level from the current head (surfw_head)
      call set_surfw_head(st_sol%head_new, st_sol%surf_head)

  end subroutine calc_surfw

  subroutine limit_step(roll_num, maxstep, stod, st_mat, st_sol, pnorm, lam_maxi)
  !*********************************************************************************************
  ! limit_step -- Limit the step length by the maximum step and the saturation change
  !*********************************************************************************************
    ! -- modules
#ifdef MPI_MSG
    use mpi_utility, only: mpimin_val
#endif
    ! -- inout
    integer(I4), intent(in) :: roll_num
    real(DP), intent(in) :: maxstep, stod(:)
    type(matrix_set), intent(in) :: st_mat
    type(sol_set), intent(inout) :: st_sol
    real(DP), intent(out) :: pnorm, lam_maxi
    ! -- local
    integer(I4) :: i
    real(DP) :: l2_pnorm, l2_pnorm_s, maxpnorm, dsat_scale, dsat_cell, head_low
    real(DP), parameter :: DSAT_STEP_FRAC = 0.9_DP
#ifdef MPI_MSG
    real(DP) :: sum_l2, min_val
#endif
    !-------------------------------------------------------------------------------------------
    maxpnorm = DONE ; head_low = -(XMAX + z_base)*len_scal_inv
    if (roll_num == 0) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        if (st_sol%head_pre(i) + st_sol%head_change(i) < head_low) then
          st_sol%head_change(i) = head_low - st_sol%head_pre(i)
        end if
      end do
      !$omp end parallel do
    end if
    ! -- Calculate l2 norm square (l2norm2)
      call calc_l2norm2(st_mat%crs_index(1)%unknow, st_sol%head_change, l2_pnorm)

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(l2_pnorm, "change function l2-norm", sum_l2)
      l2_pnorm = sum_l2
    end if
#endif

    l2_pnorm_s = sqrt(l2_pnorm)

    lam_maxi = DONE
    if (st_ctrl%expd_type == 1 .and. l2_pnorm_s > DZERO) then
      lam_maxi = maxstep/l2_pnorm_s
    end if

    if (l2_pnorm_s > maxstep) then
      maxpnorm = maxstep/l2_pnorm_s
    end if

    if (st_ctrl%dsat_max > DZERO) then
      dsat_scale = DONE
      !$omp parallel do private(i, dsat_cell) reduction(min:dsat_scale)
      !$acc parallel loop gang vector if(gpu_now) default(present) private(dsat_cell)&
      !$acc   reduction(min:dsat_scale)
      do i = 1, ncalc
        dsat_cell = abs(stod(i))*st_time%delt/st_geom%cell_vol(i)*abs(st_sol%head_change(i))
        if (dsat_cell > st_ctrl%dsat_max) then
          dsat_scale = min(dsat_scale, DSAT_STEP_FRAC*st_ctrl%dsat_max/dsat_cell)
        end if
      end do
      !$omp end parallel do
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- MIN value for MPI (val)
          call mpimin_val(dsat_scale, "saturation limit ratio", min_val)
        dsat_scale = min_val
      end if
#endif
      if (dsat_scale < DONE) then
        maxpnorm = min(maxpnorm, dsat_scale)
      end if
    end if

    if (maxpnorm < DONE) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        st_sol%head_change(i) = st_sol%head_change(i)*maxpnorm
      end do
      !$omp end parallel do
      l2_pnorm_s = l2_pnorm_s*maxpnorm
      lam_maxi = DONE
    end if
    pnorm = l2_pnorm_s

  end subroutine limit_step

  subroutine set_backtr(st_sol, st_mat, maxstep)
  !*********************************************************************************************
  ! set_backtr -- Set for backtracking
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    type(sol_set), intent(in) :: st_sol
    type(matrix_set), intent(in) :: st_mat
    real(DP), intent(out) :: maxstep
    ! -- local
    real(DP) :: l2_xnew
#ifdef MPI_MSG
    real(DP) :: sum_l2
#endif
    !-------------------------------------------------------------------------------------------
    ! -- Calculate l2 norm square (resl2norm2)
      call calc_l2norm2(st_mat%crs_index(1)%unknow, st_sol%head_new, l2_xnew)
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(l2_xnew, "previous function l2-norm", sum_l2)
      l2_xnew = sum_l2
    end if
#endif

    maxstep = sqrt(l2_xnew)*VARMAX
    if (maxstep < len_scal_inv) then
      maxstep = len_scal_inv
    end if

  end subroutine set_backtr

  subroutine set_eise_walk(l2_new, l2_pre, l2_jac, grad, small_flag, eta)
  !*********************************************************************************************
  ! set_eise_walk -- Set Eisenstat-Walker forcing term
  !*********************************************************************************************
    ! -- modules
    use kind_module, only: SP
    ! -- inout
    real(DP), intent(in) :: l2_new, l2_pre, l2_jac, grad
    logical, intent(in) :: small_flag
    real(DP), intent(inout) :: eta
    ! -- local
    real(DP), parameter :: ETA_MIN = 1.0E-4_DP
    real(DP), parameter :: ETA_ALPHA = (1.0_DP+sqrt(5.0_DP))*DHALF
    real(DP), parameter :: DESCENT_TOL = epsilon(1.00_SP)
    real(DP) :: eta_safe, l2_line, lin_l2norm
    !-------------------------------------------------------------------------------------------
    eta_safe = eta**ETA_ALPHA
    l2_line = l2_pre + DTWO*grad + l2_jac
    if (l2_line < -DESCENT_TOL*l2_pre) then
      if (st_mpi%rank == 0) then
        write(log_fnum,'(a)') "Warning!! Negative linear model norm in the forcing term."
      end if
    end if
    lin_l2norm = sqrt(max(DZERO, l2_line))
    if (l2_pre > DZERO) then
      eta = abs(sqrt(l2_new) - lin_l2norm)/sqrt(l2_pre)
    end if

    if (eta_safe < 0.1_DP .or. small_flag) then
      eta_safe = DZERO
    end if

    eta = max(eta, eta_safe)
    eta = max(eta, ETA_MIN)
    eta = min(eta, ETA_MAX)

  end subroutine set_eise_walk

  subroutine run_picbtr(maxchg, l2_pre, st_mat, backi, l2_new, new_f, st_sol)
  !*********************************************************************************************
  ! run_picbtr -- Run backtracking for the picard iteration
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: maxchg, l2_pre
    type(matrix_set), intent(in) :: st_mat
    integer(I4), intent(inout) :: backi
    real(DP), intent(inout) :: l2_new
    real(DP), intent(inout) :: new_f(:)
    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: btr_iter
    real(DP) :: lam, l2_tol
    !-------------------------------------------------------------------------------------------
    lam = DONE
    l2_tol = l2_pre*st_ctrl%picard_btol*st_ctrl%picard_btol
    ! -- Calculate function and l2norm2 (funcl2norm)
      call calc_funcl2norm(lam, st_mat, backi, new_f, st_sol, l2_new)
    if (l2_new <= l2_tol) then
      return
    end if

    btr_loop : do btr_iter = 1, st_ctrl%picard_btr
      if (st_ctrl%picard_bfact*lam*maxchg < st_ctrl%criteria) then
        exit btr_loop
      end if
      lam = lam*st_ctrl%picard_bfact
      ! -- Calculate function and l2norm2 (funcl2norm)
        call calc_funcl2norm(lam, st_mat, backi, new_f, st_sol, l2_new)
      if (l2_new <= l2_tol) then
        exit btr_loop
      end if
      if (st_ctrl%picard_blim > DZERO .and.&
          sqrt(l2_new)*len_scal**3 <= st_ctrl%picard_blim) then
        exit btr_loop
      end if
    end do btr_loop

  end subroutine run_picbtr

  subroutine run_backtr(wpass_num, l2_pre, maxstep, pnorm, lam_maxi, pre_f, col_flag, st_mat,&
                        backi, betai, l2_new, l2_jac, lam, new_f, backf, st_sol, grad, maxsf,&
                        wpass_flag, col_done)
  !*********************************************************************************************
  ! run_backtr -- Run backtracking
  !*********************************************************************************************
    ! -- modules
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use linear_solution, only: calc_matvec, add_wellflow
    use check_simulation, only: calc_res_weight
#ifdef MPI_MSG
    use mpi_utility, only: mpimax_val
#endif
    ! -- inout
    integer(I4), intent(in) :: wpass_num
    real(DP), intent(in) :: l2_pre, maxstep, pnorm, lam_maxi, pre_f(:)
    logical, intent(in) :: col_flag
    type(matrix_set), intent(in) :: st_mat
    integer(I4), intent(inout) :: backi, betai
    real(DP), intent(inout) :: l2_new, l2_jac, lam
    real(DP), intent(inout) :: new_f(:)
    logical, intent(inout) :: backf
    type(sol_set), intent(inout) :: st_sol
    real(DP), intent(out) :: grad
    logical, intent(out) :: maxsf, wpass_flag, col_done
    ! -- local
    integer(I4) :: i, b, block_num
    real(DP) :: l2_new2, slope, av, bv, rhs1, rhs2, root, step_len
    real(DP) :: f1_pre, f1_new, l2_col, l2_last
    real(DP) :: lam2, temp_lam, lam_inv, lam2_inv, del_lam, lam_max, lam_min
    real(DP) :: lam_length, lam_base, lam_diff, lam_incr
    real(DP) :: alpha_cond, beta_cond
    logical :: wmode
    real(DP), parameter :: BACK_ALPHA = 1.00E-4_DP, BACK_BETA = 0.9_DP, MAXSTEP_RATIO = 0.99_DP
    real(DP), parameter :: DIVERGE_LIMIT = huge(1.00_DP)*0.1_DP
    real(DP), parameter :: STEP_TOL = 1.00E-07_DP, LAM_FLOOR_MAX = 1.00E-01_DP
#ifdef MPI_MSG
    real(DP) :: sum_l2, max_val
#endif
    !-------------------------------------------------------------------------------------------
    l2_new2 = l2_new ; lam = DONE ; lam2 = DZERO ; lam_length = DZERO
    maxsf = .false. ; wpass_flag = .false. ; wmode = .false. ; col_done = .false.
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(st_sol%head_change)
    end if
#endif
    ! -- Calculate matrix-vector multiplication (matvec)
      call calc_matvec(ncalc, st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                       st_sol%head_change, st_mat%array_var(1)%dmat,&
                       st_mat%array_var(1)%lumat, jacvec)
    if (st_schm%well_head_type == 2) then
      ! -- Add well flow between separate layers (wellflow)
        call add_wellflow(DONE, st_sol%head_change, jacvec)
    end if

    step_len = pnorm

    block_num = (ncalc-1)/BLOCKLEN + 1
    !$omp parallel
    !$omp do private(b, i, slope, l2_jac)
    !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(slope,&
    !$acc   l2_jac)
    do b = 1, block_num
      slope = DZERO ; l2_jac = DZERO
#ifdef ACC_ORDERED_SUM
      !$acc loop seq
#else
      !$acc loop vector reduction(+:slope, l2_jac)
#endif
      do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
        slope = slope - st_mat%array_var(1)%rhs(i)*jacvec(i)
        l2_jac = l2_jac + jacvec(i)*jacvec(i)
      end do
      sum_block(b,1) = slope ; sum_block(b,2) = l2_jac
    end do
    !$omp end do

    !$omp do private(i, temp_lam) reduction(max:lam_length)
    !$acc parallel loop gang vector if(gpu_now) default(present) private(temp_lam)&
    !$acc   reduction(max:lam_length)
    do i = 1, ncalc
      temp_lam = abs(st_sol%head_change(i))/(len_scal_inv + abs(st_sol%head_pre(i)))
      if (temp_lam > lam_length) then
        lam_length = temp_lam
      end if
    end do
    !$omp end do
    !$omp end parallel
    !$acc update self(sum_block) if(gpu_now)
    slope = add_sum_block(block_num, 1) ; l2_jac = add_sum_block(block_num, 2)

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(slope, "slope function l2-norm", sum_l2)
      slope = sum_l2
      ! -- Sum value for MPI (val)
        call mpisum_val(l2_jac, "jacobi vector l2-norm", sum_l2)
      l2_jac = sum_l2
      ! -- MAX value for MPI (val)
        call mpimax_val(lam_length, "lambda length", max_val)
      lam_length = max_val
    end if
#endif
    if (lam_length > DZERO) then
      lam_min = min(STEP_TOL/lam_length, LAM_FLOOR_MAX)
    else
      lam_min = DZERO
    end if
    if (slope >= DZERO) then
      if (slope > DZERO) then
        slope = -slope
      end if
    end if
    f1_pre = DHALF*l2_pre
    grad = slope
    back_aloop: do
      ! -- Calculate function and l2norm2 (func2norm)
        call calc_funcl2norm(lam, st_mat, backi, new_f, st_sol, l2_new)
      if (.not. ieee_is_finite(l2_new) .or. l2_new > DIVERGE_LIMIT) then
        if (lam < lam_min .or. lam_min == DZERO) then
          ! -- Calculate function and l2norm2 (func2norm)
            call calc_funcl2norm(DZERO, st_mat, backi, new_f, st_sol, l2_new)
          backf = .true.
          return
        end if
        lam = DHALF*lam
        cycle back_aloop
      end if
      f1_new = calc_merit(l2_new, new_f, wmode)
      alpha_cond = f1_pre + BACK_ALPHA*lam*slope
      if (f1_new <= alpha_cond) then
        wpass_flag = wmode
        exit back_aloop
      end if
      if (col_flag .and. lam == DONE .and. .not. wmode) then
        l2_col = l2_new
        pass_loop: do b = 1, MAXCOL_PASS
          l2_last = l2_col
          ! -- Solve columns that spoil the full step (column)
            call run_column(lam, pre_f, st_mat, new_f, l2_col, st_sol)
          if (DHALF*l2_col <= alpha_cond .or. .not. l2_col < 0.95_DP*l2_last) then
            exit pass_loop
          end if
        end do pass_loop
        if (DHALF*l2_col <= alpha_cond) then
          l2_new = l2_col ; f1_new = DHALF*l2_col ; col_done = .true.
          exit back_aloop
        end if
      end if
      if (lam < lam_min) then
        if (.not. wmode .and. wpass_num < WPASS_RUN_MAX .and. st_ctrl%conv_type == 1 .and.&
            st_sim%sim_type /= -1) then
          ! -- Calculate function and l2norm2 (func2norm)
            call calc_funcl2norm(DZERO, st_mat, backi, new_f, st_sol, l2_new)
          ! -- Calculate residual weight (res_weight)
            call calc_res_weight(st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                                 st_mat%array_var(1)%dmat, st_mat%array_var(1)%lumat,&
                                 func_scal, st_sol%stor_new, st_sol%stor_old, st_sol%head_pre,&
                                 res_wgt)
          wmode = .true.
          !$omp parallel do private(b, i, slope)
          !$acc parallel loop gang vector_length(128) if(gpu_now) default(present)&
          !$acc   private(slope)
          do b = 1, block_num
            slope = DZERO
#ifdef ACC_ORDERED_SUM
            !$acc loop seq
#else
            !$acc loop vector reduction(+:slope)
#endif
            do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
              slope = slope - res_wgt(i)*res_wgt(i)*st_mat%array_var(1)%rhs(i)*jacvec(i)
            end do
            sum_block(b,1) = slope
          end do
          !$omp end parallel do
          !$acc update self(sum_block) if(gpu_now)
          slope = add_sum_block(block_num, 1)
#ifdef MPI_MSG
          if (st_mpi%totn /= 1) then
            ! -- Sum value for MPI (val)
              call mpisum_val(slope, "weighted slope", sum_l2)
            slope = sum_l2
          end if
#endif
          if (slope > DZERO) then
            slope = -slope
          end if
          f1_pre = calc_merit(l2_pre, pre_f, wmode)
          lam = DONE ; lam2 = DZERO
          cycle back_aloop
        end if
        ! -- Calculate function and l2norm2 (func2norm)
          call calc_funcl2norm(DZERO, st_mat, backi, new_f, st_sol, l2_new)
        backf = .true.
        return
      end if

      if (lam == DONE) then
        temp_lam = -slope/(DTWO*(f1_new-f1_pre-slope))
      else
        rhs1 = f1_new - f1_pre - lam*slope
        rhs2 = l2_new2 - f1_pre - lam2*slope
        lam_inv = DONE/(lam**2) ; lam2_inv = DONE/(lam2**2)
        del_lam = DONE/(lam - lam2)
        av = (rhs1*lam_inv - rhs2*lam2_inv)*del_lam
        bv = (-lam2*rhs1*lam_inv + lam*rhs2*lam2_inv)*del_lam
        if (av == 0) then
          temp_lam = -slope/(DTWO*bv)
        else
          root = bv*bv - 3.0_DP*av*slope
          if (root < DZERO) then
            temp_lam = DHALF*lam
          else if (bv <= DZERO) then
            temp_lam = (-bv + sqrt(root))/(3.0_DP*av)
          else
            temp_lam = -slope/(bv + sqrt(root))
          end if
          if (temp_lam > DHALF*lam) then
            temp_lam = DHALF*lam
          end if
        end if
      end if
      lam2 = lam
      l2_new2 = f1_new
      lam = max(temp_lam, 0.1_DP*lam)
    end do back_aloop

    alpha_cond = f1_pre + BACK_ALPHA*lam*slope
    beta_cond = f1_pre + BACK_BETA*lam*slope
    if (f1_new < beta_cond .and. .not. col_done) then
      if (lam == DONE .and. lam_maxi > DONE) then
        lam_max = lam_maxi
        b1_loop: do
          if (f1_new > alpha_cond .or. f1_new >= beta_cond .or. lam >= lam_max) then
            exit b1_loop
          end if
          lam2 = lam ; l2_new2 = f1_new ; lam = min(DTWO*lam, lam_max)
          ! -- Calculate function and l2norm2 (func2norm)
            call calc_funcl2norm(lam, st_mat, backi, new_f, st_sol, l2_new)
          f1_new = calc_merit(l2_new, new_f, wmode)
          alpha_cond = f1_pre + BACK_ALPHA*lam*slope
          beta_cond = f1_pre + BACK_BETA*lam*slope
        end do b1_loop
      end if

      if (lam < DONE .or. (lam > DONE .and. f1_new > alpha_cond)) then
        lam_base = min(lam, lam2) ; lam_diff = abs(lam2 - lam)
        b2_loop: do
          if (f1_new <= alpha_cond .and. (f1_new >= beta_cond .or. lam_diff <= lam_min)) then
            exit b2_loop
          end if
          lam_incr = DHALF*lam_diff ; lam = lam_base + lam_incr
          ! -- Calculate function and l2norm2 (func2norm)
            call calc_funcl2norm(lam, st_mat, backi, new_f, st_sol, l2_new)
          f1_new = calc_merit(l2_new, new_f, wmode)
          alpha_cond = f1_pre + BACK_ALPHA*lam*slope
          beta_cond = f1_pre + BACK_BETA*lam*slope

          if (f1_new > alpha_cond) then
            lam_diff = lam_incr
          else if (f1_new < beta_cond) then
            lam_base = lam ; lam_diff = lam_diff - lam_incr
          end if
          if (lam_diff == DZERO) then
            exit b2_loop
          end if
        end do b2_loop

        if (f1_new < beta_cond .or. (lam_diff < lam_min .and. f1_new > alpha_cond)) then
          ! -- Calculate function and l2norm2 (func2norm)
            call calc_funcl2norm(lam_base, st_mat, backi, new_f, st_sol, l2_new)
          lam = lam_base ; betai = betai + 1
        end if
      end if
    end if

    if (lam*pnorm > MAXSTEP_RATIO*maxstep) then
      maxsf = .true.
    end if

    grad = grad*lam
    l2_jac = l2_jac*lam*lam

  end subroutine run_backtr

  subroutine calc_funcl2norm(in_lam, st_mat, backi, new_f, st_sol, l2_new)
  !*********************************************************************************************
  ! calc_funcl2norm -- Calculate function and l2norm2
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: in_lam
    type(matrix_set), intent(in) :: st_mat
    integer(I4), intent(inout) :: backi
    real(DP), intent(inout) :: new_f(:)
    type(sol_set), intent(inout) :: st_sol
    real(DP), intent(out) :: l2_new
    ! -- local
    integer(I4) :: i
#ifdef MPI_MSG
    real(DP) :: sum_l2
#endif
    !-------------------------------------------------------------------------------------------
    backi = backi + 1

    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, st_mat%nreg_num
      st_sol%head_new(i) = st_sol%head_pre(i) + in_lam*st_sol%head_change(i)
    end do
    !$omp end parallel do

    ! -- Calculate function value (func)
      call calc_func(st_sol%stor_old, st_sol%surf_head, st_mat, st_sol%stor_new,&
                     st_sol%head_new, st_sol%srat_new, st_sol%rel_perm, st_sol%surf_rati,&
                     new_f, func_scal, qext_sum)
    ! -- Calculate l2 norm square (resl2norm2)
      call calc_l2norm2(st_mat%crs_index(1)%unknow, new_f, l2_new)

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(l2_new, "backtracking new function l2-norm", sum_l2)
      l2_new = sum_l2
    end if
#endif

  end subroutine calc_funcl2norm

  subroutine write_rest(st_sol)
  !*********************************************************************************************
  ! write_rest -- Write restart file
  !*********************************************************************************************
    ! -- modules
    use time_module, only: get_rest_delt
#ifdef MPI_MSG
    use mpi_write, only: write_mpi_rest
#endif
    ! -- inout
    type(sol_set), intent(in) :: st_sol
    ! -- local
    integer(I4) :: i, rest_fnum
    real(DP) :: rest_delt
    !-------------------------------------------------------------------------------------------
    !$acc update self(st_sol%head_new, st_sol%stor_new) if(gpu_now)
    rest_fnum = st_out_fnum%rest
    rest_delt = get_rest_delt(st_sol%stor_new, st_sol%stor_old)
#ifdef MPI_MSG
    i = 0
    ! -- Write mpi restart value (mpi_rest)
      call write_mpi_rest(rest_fnum, st_time%now_time, rest_delt, len_scal, st_sol%head_new)
#else
    rewind(rest_fnum)
    write(rest_fnum) real(st_time%now_time, kind=DP)
    write(rest_fnum) (st_sol%head_new(i)*len_scal + z_base, i = 1, ncalc)
    write(rest_fnum) rest_delt
#endif

  end subroutine write_rest

  function calc_merit(l2_val, func_val, wmode) result(merit)
  !*********************************************************************************************
  ! calc_merit -- Calculate merit function of backtracking
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: l2_val, func_val(:)
    logical, intent(in) :: wmode
    ! -- local
    integer(I4) :: i, b, block_num
    real(DP) :: merit
#ifdef MPI_MSG
    real(DP) :: sum_l2
#endif
    !-------------------------------------------------------------------------------------------
    if (.not. wmode) then
      merit = DHALF*l2_val
      return
    end if

    block_num = (ncalc-1)/BLOCKLEN + 1
    !$omp parallel do private(b, i, merit)
    !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(merit)
    do b = 1, block_num
      merit = DZERO
#ifdef ACC_ORDERED_SUM
      !$acc loop seq
#else
      !$acc loop vector reduction(+:merit)
#endif
      do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
        merit = merit + (res_wgt(i)*func_val(i))**2
      end do
      sum_block(b,1) = merit
    end do
    !$omp end parallel do
    !$acc update self(sum_block) if(gpu_now)
    merit = add_sum_block(block_num, 1)
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(merit, "weighted function l2-norm", sum_l2)
      merit = sum_l2
    end if
#endif
    merit = DHALF*merit

  end function calc_merit

  function get_cnum(calc_num) result(char_cell)
  !*********************************************************************************************
  ! get_cnum -- Get cell number
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: get_ilen, conv_i2s
    use set_cell, only: get_calc_grid
    ! -- inout
    integer(I4), intent(in) :: calc_num
    ! -- local
    integer(I4) :: i_num, j_num, k_num
    character(:), allocatable :: cx_num, cy_num, cz_num
    character(:), allocatable :: char_cell
    !-------------------------------------------------------------------------------------------
    ! -- Get calculation number from grid number (calc_grid)
      call get_calc_grid(calc_num, i_num, j_num, k_num)

    allocate(character(get_ilen(i_num)) :: cx_num)
    allocate(character(get_ilen(j_num)) :: cy_num)
    allocate(character(get_ilen(k_num)) :: cz_num)

    call conv_i2s(i_num, cx_num) ; call conv_i2s(j_num, cy_num) ; call conv_i2s(k_num, cz_num)

    char_cell = "("//cx_num//","//cy_num//","//cz_num//")"

  end function get_cnum

end module nonlinear_solution

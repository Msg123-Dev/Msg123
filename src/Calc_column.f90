module calc_column
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO, DONE, DHALF
  use types_module, only: sol_set, matrix_set
  use utility_module, only: gpu_now, gpu_run
  use initial_module, only: st_ctrl, st_schm
  use read_input, only: len_scal_inv
  use set_cell, only: ncalc, ncals
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use prep_calculation, only: st_time
  use assign_boundary, only: st_forc

  implicit none
  private
  public :: allocate_column, set_column_bound, solve_column

  ! -- local
  integer(I4), parameter :: MAXCOL_ITER = 10, MAXCOL_BACK = 12
  integer(I4) :: col_num = 0
  integer(I4), allocatable :: col_sta(:), col_cell(:), upp_ind(:), low_ind(:)
  integer(I4), allocatable :: rech_ind(:), rive_ind(:), lake_ind(:), seal_ind(:)
  integer(I4), allocatable :: well_first(:), well_next(:), effect_sta(:)
  real(DP), allocatable :: col_kr(:), col_dkr(:), col_head(:), col_change(:), head_fix(:)
  real(DP), allocatable :: col_dia(:), col_low(:), col_upp(:), col_piv(:)
  real(DP), allocatable :: well_effect(:), level_div(:)
  !$acc declare create(col_sta, col_cell, upp_ind, low_ind, rech_ind, rive_ind, lake_ind,&
  !$acc   seal_ind, well_first, well_next, effect_sta, col_kr, col_dkr, col_head, col_change,&
  !$acc   head_fix, col_dia, col_low, col_upp, col_piv, well_effect, level_div)

  contains

  subroutine allocate_column(st_mat)
  !*********************************************************************************************
  ! allocate_column -- Allocate and set the cells of each column from the top down
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_grid
    use set_cell, only: st_conn
    ! -- inout
    type(matrix_set), intent(in) :: st_mat
    ! -- local
    integer(I4) :: i, k, n, c
    integer(I4), allocatable :: next_cell(:), top_cell(:)
    !-------------------------------------------------------------------------------------------
    allocate(upp_ind(ncalc), low_ind(ncalc), col_cell(ncalc))
    allocate(rech_ind(ncals), rive_ind(ncalc), lake_ind(ncalc), seal_ind(ncalc))
    allocate(col_kr(ncalc), col_dkr(ncalc), col_head(ncalc), col_change(ncalc))
    allocate(col_dia(ncalc), col_low(ncalc), col_upp(ncalc), col_piv(ncalc))
    allocate(head_fix(st_mat%nreg_num))
    !$omp parallel do private(i, k)
    do i = 1, ncalc
      upp_ind(i) = 0 ; low_ind(i) = 0 ; col_cell(i) = 0
      rive_ind(i) = 0 ; lake_ind(i) = 0 ; seal_ind(i) = 0
      col_kr(i) = DZERO ; col_dkr(i) = DZERO ; col_head(i) = DZERO
      col_change(i) = DZERO ; col_dia(i) = DZERO ; col_low(i) = DZERO ; col_upp(i) = DZERO
      col_piv(i) = DZERO
      do k = st_mat%crs_index(1)%offind(i-1)+1, st_mat%crs_index(1)%offind(i)
        if (st_mat%dir_conn(k) == 1) then
          upp_ind(i) = k
        else if (st_mat%dir_conn(k) == 6) then
          low_ind(i) = k
        end if
      end do
    end do
    !$omp end parallel do

    ! -- Link the cells of each column from the top down, also over cells out of calculation
    allocate(next_cell(ncalc), top_cell(st_grid%nx*st_grid%ny))
    top_cell(:) = 0 ; col_num = 0
    do i = 1, ncalc
      next_cell(i) = st_geom%cell_down(i)
    end do
    do i = 1, ncalc
      if (upp_ind(i) == 0) then
        n = mod(st_conn%loc2glo_ijk(i)-1, st_grid%nx*st_grid%ny) + 1
        if (top_cell(n) == 0) then
          top_cell(n) = i ; col_num = col_num + 1
        else
          c = top_cell(n)
          do while (next_cell(c) > 0)
            c = next_cell(c)
          end do
          next_cell(c) = i
        end if
      end if
    end do
    allocate(col_sta(col_num+1), well_first(col_num))
    k = 0 ; col_num = 0
    do i = 1, ncalc
      if (upp_ind(i) == 0) then
        if (top_cell(mod(st_conn%loc2glo_ijk(i)-1, st_grid%nx*st_grid%ny)+1) == i) then
          col_num = col_num + 1 ; col_sta(col_num) = k + 1 ; c = i
          do while (c > 0)
            k = k + 1 ; col_cell(k) = c ; c = next_cell(c)
          end do
        end if
      end if
    end do
    col_sta(col_num+1) = k + 1
    deallocate(next_cell, top_cell)

    do i = st_bcnd%seal_num, 1, -1
      seal_ind(st_bcnd%seal2calc(i)) = i
    end do
    !$acc update device(col_sta, col_cell, upp_ind, low_ind, seal_ind) if(gpu_run)

  end subroutine allocate_column

  subroutine set_column_bound()
  !*********************************************************************************************
  ! set_column_bound -- Set boundary conditions of the cells in each column
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i, n, num, effect_num
    integer(I4), allocatable :: cell2col(:)
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      rive_ind(i) = 0 ; lake_ind(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      rech_ind(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, col_num
      well_first(i) = 0
    end do
    !$omp end do
    !$omp end parallel
    do i = 1, st_bcnd%rech_num
      rech_ind(st_bcnd%rech2cals(i)) = i
    end do
    do i = 1, st_bcnd%rive_num
      rive_ind(st_bcnd%rive2calc(i)) = i
    end do
    do i = 1, st_bcnd%lake_num
      lake_ind(st_bcnd%lake2calc(i)) = i
    end do

    ! -- Wells of each column and their places in the work array for the change of a column
    if (allocated(well_next)) then
      deallocate(well_next, effect_sta, level_div, well_effect)
    end if
    num = st_bcnd%well_num ; effect_num = 0
    ! an array of length 0 stays in the table of the GPU after deallocate
    allocate(well_next(max(num,1)), effect_sta(max(num,1)), level_div(max(num,1)))
    if (num > 0) then
      allocate(cell2col(ncalc))
      !$omp parallel do private(n, i)
      do n = 1, col_num
        do i = col_sta(n), col_sta(n+1)-1
          cell2col(col_cell(i)) = n
        end do
      end do
      !$omp end parallel do
      do i = num, 1, -1
        effect_sta(i) = effect_num ; level_div(i) = DZERO ; well_next(i) = 0
        if (st_bcnd%well_index(i) > st_bcnd%well_index(i-1)) then
          n = cell2col(st_bcnd%well_conn(st_bcnd%well_index(i)))
          well_next(i) = well_first(n) ; well_first(n) = i
          effect_num = effect_num + col_sta(n+1) - col_sta(n)
        end if
      end do
      deallocate(cell2col)
    end if
    allocate(well_effect(max(effect_num,1)))
    !$omp parallel do private(i)
    do i = 1, effect_num
      well_effect(i) = DZERO
    end do
    !$omp end parallel do
    !$acc update device(rech_ind, rive_ind, lake_ind, well_first, well_next, effect_sta)&
    !$acc   if(gpu_run)

  end subroutine set_column_bound

  subroutine solve_column(step_len, f_pre, jac_f, diamat, lumat, all_flag, st_mat, func,&
                          st_sol, num_solve)
  !*********************************************************************************************
  ! solve_column -- Solve the columns far from balance with the heads of other columns held
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: step_len, f_pre(:), jac_f(:), diamat(:), lumat(:)
    logical, intent(in) :: all_flag
    type(matrix_set), intent(in) :: st_mat
    real(DP), intent(inout) :: func(:)
    type(sol_set), intent(inout) :: st_sol
    integer(I4), intent(out) :: num_solve
    ! -- local
    integer(I4) :: i, k, n, flag
    real(DP) :: head_tol, dt_inv, max_change
    !-------------------------------------------------------------------------------------------
    head_tol = st_ctrl%criteria*len_scal_inv ; dt_inv = st_time%delt_inv ; num_solve = 0
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, st_mat%nreg_num
      head_fix(i) = st_sol%head_new(i)
    end do
    !$omp end parallel do

    !$omp parallel do schedule(dynamic,16) private(n, i, k, flag, max_change)&
    !$omp    reduction(+:num_solve)
    !$acc parallel loop gang vector if(gpu_now) default(present)&
    !$acc   private(i, k, flag, max_change) reduction(+:num_solve)
    do n = 1, col_num
      flag = 1
      if (.not. all_flag) then
        ! -- Head change of a column by the residual that the linear solution missed
        !$acc loop seq
        do k = col_sta(n), col_sta(n+1)-1
          i = col_cell(k) ; col_dia(k) = diamat(i)
          col_low(k) = DZERO ; col_upp(k) = DZERO
          if (upp_ind(i) > 0) then
            col_low(k) = lumat(upp_ind(i))
          end if
          if (low_ind(i) > 0) then
            col_upp(k) = lumat(low_ind(i))
          end if
          col_change(k) = f_pre(i) + step_len*jac_f(i) - func(i)
        end do
        ! -- Calculate head change of a column (column_change)
          call calc_column_change(n, .false., max_change)
        flag = merge(1, 0, max_change > head_tol .and. max_change < huge(DONE))
      end if
      if (flag == 1) then
        ! -- Solve a column (one_column)
          call solve_one_column(n, st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                                head_tol, dt_inv, st_sol%stor_old, st_sol%surf_head,&
                                st_sol%rel_perm, st_sol%head_new, func)
      end if
      num_solve = num_solve + flag
    end do
    !$omp end parallel do

  end subroutine solve_column

  subroutine solve_one_column(col, offind, offrow, tol, delt_inv, stold, surfh, rperm, head,&
                              funcv)
  !*********************************************************************************************
  ! solve_one_column -- Solve a column with the heads of the other columns held
  !*********************************************************************************************
    ! -- modules

    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: col
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: tol, delt_inv
    real(DP), intent(in) :: stold(:), surfh(:), rperm(:)
    real(DP), intent(inout) :: head(:), funcv(:)
    ! -- local
    integer(I4) :: k, iter, back
    real(DP) :: max_change, norm_pre, norm_new, step
    !-------------------------------------------------------------------------------------------
    ! -- Calculate function value and matrix of a column (column_func)
      call calc_column_func(col, offind, offrow, delt_inv, stold, surfh, rperm, head, funcv,&
                            norm_pre)
    iter_loop: do iter = 1, MAXCOL_ITER
      do k = col_sta(col), col_sta(col+1)-1
        col_head(k) = head(col_cell(k)) ; col_change(k) = -funcv(col_cell(k))
      end do
      ! -- Calculate head change of a column (column_change)
        call calc_column_change(col, .true., max_change)
      if (.not. max_change < huge(DONE)) then
        exit iter_loop
      end if
      step = DONE
      back_loop: do back = 1, MAXCOL_BACK
        do k = col_sta(col), col_sta(col+1)-1
          head(col_cell(k)) = col_head(k) + step*col_change(k)
        end do
        if (max_change <= tol) then
          exit iter_loop
        end if
        ! -- Calculate function value and matrix of a column (column_func)
          call calc_column_func(col, offind, offrow, delt_inv, stold, surfh, rperm, head,&
                                funcv, norm_new)
        if (norm_new <= norm_pre*(DONE-1.00E-04_DP*step)) then
          exit back_loop
        end if
        step = DHALF*step
      end do back_loop
      if (.not. norm_new <= norm_pre) then
        do k = col_sta(col), col_sta(col+1)-1
          head(col_cell(k)) = col_head(k)
        end do
        exit iter_loop
      end if
      norm_pre = norm_new
    end do iter_loop

  end subroutine solve_one_column

  subroutine calc_column_change(cnum, well_flag, change_max)
  !*********************************************************************************************
  ! calc_column_change -- Calculate head change of a column from its residual
  !*********************************************************************************************
    ! -- modules

    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    logical, intent(in) :: well_flag
    real(DP), intent(out) :: change_max
    ! -- local
    integer(I4) :: i, j, k, w, s, cell_sta, cell_end
    real(DP) :: rati, level_change
    !-------------------------------------------------------------------------------------------
    cell_sta = col_sta(cnum) ; cell_end = col_sta(cnum+1) - 1
    col_piv(cell_sta) = col_dia(cell_sta)
    do k = cell_sta+1, cell_end
      rati = col_low(k)/col_piv(k-1) ; col_piv(k) = col_dia(k) - rati*col_upp(k-1)
      col_change(k) = col_change(k) - rati*col_change(k-1)
    end do
    col_change(cell_end) = col_change(cell_end)/col_piv(cell_end)
    do k = cell_end-1, cell_sta, -1
      col_change(k) = (col_change(k)-col_upp(k)*col_change(k+1))/col_piv(k)
    end do

    if (well_flag) then
      ! -- Add the effect of each well level on its layers (Sherman-Morrison)
      w = well_first(cnum)
      do while (w > 0)
        ! -- Calculate response of a column to a well level (well_effect)
          call calc_well_effect(w, cell_sta, cell_end)
        s = well_first(cnum)
        do while (s /= w)
          level_change = calc_level_change(s, cell_sta, effect_sta(w), well_effect)/level_div(s)
          do k = 1, cell_end-cell_sta+1
            i = effect_sta(w) + k ; j = effect_sta(s) + k
            well_effect(i) = well_effect(i) - level_change*well_effect(j)
          end do
          s = well_next(s)
        end do
        level_div(w) = DONE + calc_level_change(w, cell_sta, effect_sta(w), well_effect)
        level_change = calc_level_change(w, cell_sta, cell_sta-1, col_change)/level_div(w)
        do k = cell_sta, cell_end
          col_change(k) = col_change(k) - level_change*well_effect(effect_sta(w)+k-cell_sta+1)
        end do
        w = well_next(w)
      end do
    end if

    change_max = DZERO
    do k = cell_sta, cell_end
      change_max = max(change_max, abs(col_change(k)))
    end do

  end subroutine calc_column_change

  subroutine calc_well_effect(wnum, sta_pos, end_pos)
  !*********************************************************************************************
  ! calc_well_effect -- Calculate response of a column to the level of a well
  !*********************************************************************************************
    ! -- modules

    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: wnum, sta_pos, end_pos
    ! -- local
    integer(I4) :: k, m, off
    !-------------------------------------------------------------------------------------------
    off = effect_sta(wnum) - sta_pos + 1 ; m = sta_pos
    do k = sta_pos, end_pos
      well_effect(off+k) = DZERO
    end do
    do k = st_bcnd%well_index(wnum-1)+1, st_bcnd%well_index(wnum)
      do while (col_cell(m) /= st_bcnd%well_conn(k))
        m = m + 1
      end do
      well_effect(off+m) = st_hydr%well_rati(k)
    end do
    do k = sta_pos+1, end_pos
      well_effect(off+k) = well_effect(off+k) - col_low(k)/col_piv(k-1)*well_effect(off+k-1)
    end do
    well_effect(off+end_pos) = well_effect(off+end_pos)/col_piv(end_pos)
    do k = end_pos-1, sta_pos, -1
      well_effect(off+k) = (well_effect(off+k)-col_upp(k)*well_effect(off+k+1))/col_piv(k)
    end do

  end subroutine calc_well_effect

  subroutine calc_column_func(cnum, conn_ind, conn_cell, inv_dt, stor_pre, surf_level, rel_kr,&
                              head_val, func_val, norm)
  !*********************************************************************************************
  ! calc_column_func -- Calculate function value and vertical matrix of a column
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_kr_cell, calc_cell_stor, calc_hyd_upwind
    use calc_function, only: calc_wet_ground
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    integer(I4), intent(in) :: conn_ind(0:), conn_cell(:)
    real(DP), intent(in) :: inv_dt
    real(DP), intent(in) :: stor_pre(:), surf_level(:), rel_kr(:), head_val(:)
    real(DP), intent(inout) :: func_val(:)
    real(DP), intent(out) :: norm
    ! -- local
    integer(I4) :: i, j, k, m, w, ind, cell_sta, cell_end
    real(DP) :: vol_dt, stor, dstor, head_dif, kr_adj, dkr_adj, relat, cond, flow, dflow
    real(DP) :: wet_rati, wet_head, next_rati, next_head, dhead_next, perm, dperm
    !-------------------------------------------------------------------------------------------
    cell_sta = col_sta(cnum) ; cell_end = col_sta(cnum+1) - 1
    do k = cell_sta, cell_end
      i = col_cell(k) ; vol_dt = inv_dt*st_geom%cell_vol(i)
      ! -- Calculate storage of a cell and its slope (cell_stor)
        call calc_cell_stor(i, head_val(i), stor, dstor)
      func_val(i) = -(stor-stor_pre(i))*vol_dt ; col_dia(k) = -dstor*vol_dt
      col_low(k) = DZERO ; col_upp(k) = DZERO
      if (st_schm%krpos_type == 1) then
        call calc_kr_cell(i, head_val(i)-st_geom%cell_cent(i), col_kr(k), col_dkr(k))
      else
        call calc_kr_cell(i, head_val(i)-st_geom%cell_top(i), col_kr(k), col_dkr(k))
      end if
    end do

    ! -- Flow from the adjacent cells
    do k = cell_sta, cell_end
      i = col_cell(k)
      do ind = conn_ind(i-1)+1, conn_ind(i)
        j = conn_cell(ind) ; cond = st_hydr%hydf_conn(ind)*st_hydr%abyd_conn(ind)
        if (ind == upp_ind(i)) then
          head_dif = head_val(j) - head_val(i) ; kr_adj = col_kr(k-1) ; dkr_adj = col_dkr(k-1)
        else if (ind == low_ind(i)) then
          head_dif = head_val(j) - head_val(i) ; kr_adj = col_kr(k+1) ; dkr_adj = col_dkr(k+1)
        else
          head_dif = head_fix(j) - head_val(i) ; kr_adj = rel_kr(j) ; dkr_adj = DZERO
        end if
        call calc_hyd_upwind(-head_dif, col_kr(k), kr_adj, relat)
        func_val(i) = func_val(i) + cond*relat*head_dif ; col_dia(k) = col_dia(k) - cond*relat
        if (head_dif <= DZERO) then
          col_dia(k) = col_dia(k) + cond*col_dkr(k)*head_dif ; dkr_adj = DZERO
        end if
        if (ind == upp_ind(i)) then
          col_low(k) = cond*(relat+dkr_adj*head_dif)
        else if (ind == low_ind(i)) then
          col_upp(k) = cond*(relat+dkr_adj*head_dif)
        end if
      end do
    end do

    ! -- Surface water, recharge and wells
    i = col_cell(cell_sta)
    if (i <= size(surf_level)) then
      if (st_schm%geog_flow_type == 1) then
        m = 0 ; cond = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)
        next_rati = DZERO ; next_head = DZERO
        do k = cell_sta, cell_end
          j = col_cell(k) ; flow = next_head ; dflow = next_rati
          call calc_wet_ground(i, j, m, head_val, wet_rati, wet_head, next_rati, next_head,&
                               dhead_next)
          flow = flow + wet_head ; dflow = dflow + wet_rati ; m = j
          perm = col_kr(k) ; dperm = col_dkr(k)
          if (k == cell_sta .and. st_geom%cell_down(j) > 0) then
            perm = DONE ; dperm = DZERO
          end if
          func_val(j) = func_val(j) - cond*perm*flow
          col_dia(k) = col_dia(k) - cond*(perm*dflow+dperm*flow)
          if (k < cell_end) then
            col_upp(k) = col_upp(k) - cond*perm*dhead_next
          end if
        end do
      else
        call calc_surf_flow(i, head_val, col_kr(cell_sta), col_dkr(cell_sta), surf_level(i),&
                            flow, dflow, next_rati)
        func_val(i) = func_val(i) + flow ; col_dia(cell_sta) = col_dia(cell_sta) + dflow
        col_upp(cell_sta) = col_upp(cell_sta) + next_rati
      end if
      if (rech_ind(i) > 0) then
        call add_rech_flow(rech_ind(i), i, cell_sta, head_val, func_val)
      end if
    end if
    w = well_first(cnum)
    do while (w > 0)
      call add_well_flow(w, cell_sta, head_val, func_val)
      w = well_next(w)
    end do

    ! -- River, lake and sea
    do k = cell_sta, cell_end
      i = col_cell(k) ; m = rive_ind(i)
      if (m > 0) then
        call calc_bed_flow(st_forc%rive_head(m), st_forc%rive_bott(m), st_forc%rive_bedt(m),&
                           st_forc%rive_hydk(m)*st_forc%abyd_rive(m), head_val(i), col_kr(k),&
                           col_dkr(k), flow, dflow)
        func_val(i) = func_val(i) + flow ; col_dia(k) = col_dia(k) + dflow
      end if
      m = lake_ind(i)
      if (m > 0) then
        call calc_bed_flow(st_forc%lake_head(m), st_forc%lake_bott(m), st_forc%lake_bedt(m),&
                           st_forc%lake_hydk(m)*st_forc%abyd_lake(m), head_val(i), col_kr(k),&
                           col_dkr(k), flow, dflow)
        func_val(i) = func_val(i) + flow ; col_dia(k) = col_dia(k) + dflow
      end if
      m = seal_ind(i)
      do while (m > 0)
        cond = st_hydr%hydf_seal(m)*st_hydr%abyd_seal(m)
        head_dif = st_forc%read_seal(st_bcnd%seal2seal(m)) - head_val(i)
        if (head_dif > DZERO) then
          call calc_kr_cell(i, st_forc%read_seal(st_bcnd%seal2seal(m))-st_hydr%krpos_seal(m),&
                            relat)
          col_dia(k) = col_dia(k) - cond*relat
        else
          relat = col_kr(k) ; col_dia(k) = col_dia(k) + cond*(col_dkr(k)*head_dif-relat)
        end if
        func_val(i) = func_val(i) + cond*relat*head_dif ; m = m + 1
        if (m > st_bcnd%seal_num) then
          exit
        else if (st_bcnd%seal2calc(m) /= i) then
          exit
        end if
      end do
    end do

    norm = DZERO
    do k = cell_sta, cell_end
      norm = norm + func_val(col_cell(k))*func_val(col_cell(k))
    end do

  end subroutine calc_column_func

  subroutine calc_surf_flow(cnum, cell_head, kr, dkr, surfh, qval, dqval, dqnext)
  !*********************************************************************************************
  ! calc_surf_flow -- Calculate flow between surface water and a surface cell with its slope
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_topcell_wrat
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    real(DP), intent(in) :: cell_head(:)
    real(DP), intent(in) :: kr, dkr, surfh
    real(DP), intent(out) :: qval, dqval, dqnext
    ! -- local
    real(DP) :: cond, bott, top_head, head_dif, rati, drati, drati_next
    !-------------------------------------------------------------------------------------------
    cond = st_hydr%hydf_surf(cnum)*st_hydr%abyd_surf(cnum) ; bott = st_hydr%surf_bott(cnum)
    qval = DZERO ; dqval = DZERO ; dqnext = DZERO ; rati = DONE ; drati = DZERO
    top_head = cell_head(cnum)
    if (top_head >= bott) then
      head_dif = max(surfh, bott) - top_head
      if (head_dif < DZERO .and. st_hydr%surf_reli(cnum) /= DZERO .and.&
          st_geom%cell_down(cnum) > 0) then
        ! -- Calculate wet part of the ground beside the top cell (topcell_wrat)
          call calc_topcell_wrat(cnum, cell_head, st_schm%rech_geog_hwid, rati, drati,&
                                 drati_next)
        dqnext = cond*head_dif*kr*drati_next
      else if (top_head < st_hydr%surf_top(cnum) .and. st_hydr%surf_reli(cnum) /= DZERO) then
        rati = min((top_head-bott)/st_hydr%surf_reli(cnum), DONE)**st_hydr%surf_parm(cnum)
        if (top_head > bott) then
          drati = st_hydr%surf_parm(cnum)*rati/(top_head-bott)
        end if
      end if
      qval = cond*head_dif*kr*rati ; dqval = cond*(head_dif*(dkr*rati+kr*drati)-kr*rati)
    else if (surfh > bott) then
      head_dif = surfh - bott
      if (st_hydr%surf_reli(cnum) /= DZERO) then
        rati = min(head_dif/st_hydr%surf_reli(cnum), DONE)**st_hydr%surf_parm(cnum)
      end if
      qval = cond*head_dif*kr*rati ; dqval = cond*head_dif*dkr*rati
    end if

  end subroutine calc_surf_flow

  subroutine calc_bed_flow(level, bott, bedt, cond, head, kr, dkr, qval, dqval)
  !*********************************************************************************************
  ! calc_bed_flow -- Calculate flow between a river or a lake and a cell with its slope
  !*********************************************************************************************
    ! -- modules

    !$acc routine seq
    ! -- inout
    real(DP), intent(in) :: level, bott, bedt, cond, head, kr, dkr
    real(DP), intent(out) :: qval, dqval
    ! -- local
    real(DP) :: head_dif, bott_eff, relat, drelat
    !-------------------------------------------------------------------------------------------
    bott_eff = merge(bott-bedt, bott, level > bott)
    relat = merge(DONE, kr, bedt > DZERO) ; drelat = merge(DZERO, dkr, bedt > DZERO)
    head_dif = max(level, bott) - max(head, bott_eff)
    qval = cond*relat*head_dif ; dqval = cond*drelat*head_dif
    if (head >= bott_eff) then
      dqval = dqval - cond*relat
    end if

  end subroutine calc_bed_flow

  subroutine add_rech_flow(rech_num, surf_num, top_pos, head, func)
  !*********************************************************************************************
  ! add_rech_flow -- Add recharge of a column and its slope
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_rech_fact, calc_rech_rej
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: rech_num, surf_num, top_pos
    real(DP), intent(in) :: head(:)
    real(DP), intent(inout) :: func(:)
    ! -- local
    integer(I4) :: c, k, p, root_num
    real(DP) :: rech, flow, dflow, rech_fact, drech_fact, sum_rfra, dist_rech, rest_rech
    real(DP) :: up_dist, up_drech, dflow_next
    !-------------------------------------------------------------------------------------------
    rech = st_forc%calc_rech(rech_num)
    if (rech > DZERO .and. (st_schm%rech_hort_type /= 0 .or. st_schm%rech_dunn_type /= 0 .or.&
                            st_schm%rech_geog_type /= 0)) then
      call calc_rech_rej(rech_num, surf_num, head, flow, dqval=dflow, dqnext=dflow_next)
      func(surf_num) = func(surf_num) + flow ; col_dia(top_pos) = col_dia(top_pos) + dflow
      col_upp(top_pos) = col_upp(top_pos) + dflow_next
    else if (rech < DZERO .and. st_schm%rech_root_type+st_schm%rech_dreg_type /= 0) then
      root_num = 1 ; sum_rfra = DONE
      if (st_schm%rech_root_type /= 0) then
        root_num = st_bcnd%root_num(surf_num) ; sum_rfra = DZERO ; c = surf_num
        do k = 1, root_num
          sum_rfra = sum_rfra + st_hydr%read_rfra(c) ; c = st_geom%cell_down(c)
        end do
      end if
      c = surf_num ; rest_rech = DZERO ; up_dist = DZERO ; up_drech = DZERO
      do k = 1, root_num
        if (st_schm%rech_root_type == 0 .or. st_schm%rech_root_type == 2) then
          dist_rech = merge(DONE, rest_rech, k == 1)
        else
          dist_rech = st_hydr%read_rfra(c)/sum_rfra + rest_rech
        end if
        rech_fact = DONE ; drech_fact = DZERO
        if (st_schm%rech_dreg_type == 1) then
          call calc_rech_fact(head(c)-st_geom%cell_top(c), st_schm%rech_dreg_hmin,&
                              st_schm%rech_dreg_hwid, rech_fact, drech_fact)
        end if
        func(c) = func(c) + rech*dist_rech*rech_fact
        p = top_pos + k - 1 ; col_dia(p) = col_dia(p) + rech*dist_rech*drech_fact
        if (k > 1 .and. st_schm%rech_root_type /= 1) then
          col_low(p) = col_low(p) - rech*rech_fact*up_dist*up_drech
        end if
        up_dist = dist_rech ; up_drech = drech_fact
        if (st_schm%rech_root_type /= 1) then
          rest_rech = dist_rech*(DONE-rech_fact)
        end if
        c = st_geom%cell_down(c)
      end do
    else
      func(surf_num) = func(surf_num) + rech
    end if

  end subroutine add_rech_flow

  subroutine add_well_flow(well_ind, top_pos, head, func)
  !*********************************************************************************************
  ! add_well_flow -- Add well flow to the layers of a well and its slope at a fixed well level
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_well_head, calc_well_lack, calc_well_cond
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: well_ind, top_pos
    real(DP), intent(in) :: head(:)
    real(DP), intent(inout) :: func(:)
    ! -- local
    integer(I4) :: j, k, m, wcon_top
    real(DP) :: well_resi, cond_sum, head_ref, head_mean, cond, dcond, head_bott, delh
    real(DP) :: lack, pump_rati, dpump, diag
    logical :: bott_flag, dry_flag, lack_flag
    !-------------------------------------------------------------------------------------------
    if (st_schm%well_head_type == 1) then
      do k = st_bcnd%well_index(well_ind-1)+1, st_bcnd%well_index(well_ind)
        j = st_bcnd%well_conn(k) ; func(j) = func(j) + st_forc%calc_well(j)
        st_hydr%well_rati(k) = DZERO ; st_hydr%deri_well(k) = DZERO
      end do
      return
    end if
    ! -- Calculate rate that a well lacks at the layer bottoms (well_lack)
      call calc_well_lack(well_ind, head, lack, pump_rati, cond_sum, lack_flag, dpump)
    if (.not. lack_flag) then
      ! -- Calculate well head (well_head)
        call calc_well_head(well_ind, head, wcon_top, well_resi, cond_sum, head_ref, head_mean,&
                            bott_flag)
    end if
    m = top_pos
    do k = st_bcnd%well_index(well_ind-1)+1, st_bcnd%well_index(well_ind)
      st_hydr%well_rati(k) = DZERO ; st_hydr%deri_well(k) = DZERO
      if (lack_flag) then
        j = st_bcnd%well_conn(k)
        call calc_well_cond(well_ind, k, head(j), cond, dcond)
        if (cond > DZERO) then
          delh = head(j) - st_forc%well_bott(well_ind) - max(st_hydr%wcell_bott(k), DZERO)
          st_hydr%well_rati(k) = cond/cond_sum
          func(j) = func(j) - cond*delh - lack*pump_rati*st_hydr%well_rati(k)
          diag = cond + dcond*(delh+lack*pump_rati/cond_sum)
          do while (col_cell(m) /= j)
            m = m + 1
          end do
          col_dia(m) = col_dia(m) - diag
          st_hydr%deri_well(k) = diag - (DONE-pump_rati)*(cond+dcond*delh) - lack*dpump*dcond
        end if
      else if (cond_sum > DZERO .or. bott_flag) then
        j = st_bcnd%well_conn(k)
        call calc_well_cond(well_ind, k, head(j), cond, dcond)
        head_bott = head(j) - st_forc%well_bott(well_ind)
        dry_flag = st_schm%well_bott_type == 1 .and. head_bott <= DZERO
        if (dry_flag) then
          head_bott = DZERO
        end if
        if (k < wcon_top) then
          delh = st_hydr%wcell_bott(k) - head_bott
        else if (bott_flag) then
          delh = -head_bott
        else
          delh = well_resi/cond_sum + (head_mean-(head_bott-head_ref))
          st_hydr%well_rati(k) = cond/cond_sum
        end if
        func(j) = func(j) + cond*delh
        dcond = merge(dcond*delh, DZERO, delh < DZERO) ; cond = merge(DZERO, cond, dry_flag)
        do while (col_cell(m) /= j)
          m = m + 1
        end do
        col_dia(m) = col_dia(m) + (dcond-cond)
        if (.not. bott_flag) then
          st_hydr%deri_well(k) = cond - dcond
        end if
      end if
    end do

  end subroutine add_well_flow

  function calc_level_change(wnum, sta_pos, off, change) result(level_change)
  !*********************************************************************************************
  ! calc_level_change -- Calculate change of a well level by head changes in its layers
  !*********************************************************************************************
    ! -- modules

    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: wnum, sta_pos, off
    real(DP), intent(in) :: change(:)
    ! -- local
    integer(I4) :: k, m
    real(DP) :: level_change
    !-------------------------------------------------------------------------------------------
    level_change = DZERO ; m = sta_pos
    do k = st_bcnd%well_index(wnum-1)+1, st_bcnd%well_index(wnum)
      do while (col_cell(m) /= st_bcnd%well_conn(k))
        m = m + 1
      end do
      level_change = level_change + st_hydr%deri_well(k)*change(off+m-sta_pos+1)
    end do

  end function calc_level_change

end module calc_column

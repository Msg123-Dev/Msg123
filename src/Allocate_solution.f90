module allocate_solution
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO
  use types_module, only: sol_set, matrix_set
  use set_cell, only: ncalc
  use set_condition, only: st_bcnd

  implicit none
  private
  public :: allocate_solvar

  ! -- local

  contains

  subroutine allocate_solvar(st_sol, st_mat)
  !*********************************************************************************************
  ! allocate_solvar -- Allocate solution variable for time step
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    type(matrix_set), intent(inout) :: st_mat
    ! -- local

    !-------------------------------------------------------------------------------------------
    ! -- Allocate timeupdate (timeup)
      call allocate_timeup(st_sol)

    ! -- Allocate matrix and vector (matvec)
      call allocate_matvec(st_sol, st_mat)

  end subroutine allocate_solvar

  subroutine allocate_timeup(st_sol)
  !*********************************************************************************************
  ! allocate_timeup -- Allocate timeupdate
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: ncals
    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_sol%head_old(ncalc), st_sol%stor_old(ncalc))
    allocate(st_sol%surf_head(ncals), st_sol%surf_old(ncals))
    allocate(st_sol%surf_rati(st_bcnd%surf_num))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      st_sol%head_old(i) = DZERO
      st_sol%stor_old(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      st_sol%surf_head(i) = DZERO
      st_sol%surf_old(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, st_bcnd%surf_num
      st_sol%surf_rati(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

  end subroutine allocate_timeup

  subroutine allocate_matvec(st_sol, st_mat)
  !*********************************************************************************************
  ! allocate_matvec -- Allocate matrix and vector
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: BLOCKLEN
    use utility_module, only: sum_block, write_err_stop
    use initial_module, only: st_ctrl, st_out_type
    use set_cell, only: neib_ncalc
    use set_condition, only: tconn_num, off_row, off_index, conn_dir, sea_dir, left_off, st_hydr
    use set_condition, only: right_off
    ! -- inout

    type(sol_set), intent(inout) :: st_sol
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i, k
    !-------------------------------------------------------------------------------------------
    st_mat%nreg_num = ncalc + neib_ncalc

    allocate(st_sol%head_new(st_mat%nreg_num), st_sol%head_pre(st_mat%nreg_num),&
             st_sol%head_change(st_mat%nreg_num))
    allocate(st_sol%srat_new(st_mat%nreg_num), st_sol%rel_perm(st_mat%nreg_num))
    allocate(st_sol%stor_new(st_mat%nreg_num))
    allocate(st_hydr%abyd_conn(tconn_num), st_hydr%hydf_conn(tconn_num))
    allocate(st_hydr%abyd_seal(st_bcnd%seal_num), st_hydr%hydf_seal(st_bcnd%seal_num))
    allocate(st_hydr%krpos_seal(st_bcnd%seal_num))
    allocate(st_bcnd%seal2calc(st_bcnd%seal_num), st_bcnd%seal2seal(st_bcnd%seal_num))
    allocate(sum_block((ncalc-1)/BLOCKLEN+1, 3))
    allocate(st_mat%dir_conn(tconn_num))
    !$omp parallel
    !$omp do private(i)
    do i = 1, st_mat%nreg_num
      st_sol%head_new(i) = DZERO ; st_sol%head_pre(i) = DZERO ; st_sol%head_change(i) = DZERO
      st_sol%srat_new(i) = DZERO ; st_sol%rel_perm(i) = DZERO ; st_sol%stor_new(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, tconn_num
      st_hydr%abyd_conn(i) = DZERO ; st_hydr%hydf_conn(i) = DZERO ; st_mat%dir_conn(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, st_bcnd%seal_num
      st_hydr%abyd_seal(i) = DZERO ; st_hydr%hydf_seal(i) = DZERO
      st_hydr%krpos_seal(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, k)
    do i = 1, st_mat%nreg_num
      do k = off_index(i-1)+1, off_index(i)
        st_hydr%abyd_conn(k) = st_hydr%area_dis(k) ; st_hydr%hydf_conn(k) = st_hydr%sat_hydf(k)
        st_mat%dir_conn(k) = conn_dir(k)
      end do
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, st_bcnd%seal_num
      st_hydr%abyd_seal(i) = st_hydr%sea_abyd(i) ; st_hydr%hydf_seal(i) = st_hydr%sea_hydf(i)
      st_hydr%krpos_seal(i) = st_hydr%sea_krpos(i)
      st_bcnd%seal2calc(i) = st_bcnd%sea2cal(i) ; st_bcnd%seal2seal(i) = st_bcnd%sea2sea(i)
    end do
    !$omp end do
    !$omp end parallel

    do i = 2, st_bcnd%seal_num
      if (st_bcnd%seal2calc(i) < st_bcnd%seal2calc(i-1)) then
        call write_err_stop("The sea faces are not in the order of the cells.")
      end if
    end do

    deallocate(st_hydr%area_dis, st_hydr%sat_hydf, conn_dir)
    deallocate(st_hydr%sea_abyd, st_hydr%sea_hydf, st_hydr%sea_krpos)
    deallocate(st_bcnd%sea2cal, st_bcnd%sea2sea)

    if (st_out_type%velc > 0) then
      allocate(st_hydr%inv_dis(tconn_num))
      allocate(st_hydr%dis_seal(st_bcnd%seal_num), st_mat%dir_seal(st_bcnd%seal_num))
      !$omp parallel
      !$omp do private(i, k)
      do i = 1, ncalc
        do k = off_index(i-1)+1, off_index(i)
          st_hydr%inv_dis(k) = st_hydr%conn_dis(k)
        end do
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, st_bcnd%seal_num
        st_hydr%dis_seal(i) = st_hydr%sea_dis(i) ; st_mat%dir_seal(i) = sea_dir(i)
      end do
      !$omp end do
      !$omp end parallel
      deallocate(st_hydr%conn_dis)
      deallocate(st_hydr%sea_dis, sea_dir)
    end if

    allocate(st_mat%crs_index(st_ctrl%amg_nlevel), st_mat%array_var(st_ctrl%amg_nlevel))
    allocate(st_mat%crs_index(1)%offrow(tconn_num))
    allocate(st_mat%crs_index(1)%offind(0:st_mat%nreg_num))
    allocate(st_mat%left_offr(tconn_num), st_mat%right_offr(tconn_num))
    allocate(st_mat%array_var(1)%dmat(st_mat%nreg_num), st_mat%array_var(1)%lumat(tconn_num))
    allocate(st_mat%array_var(1)%rhs(st_mat%nreg_num))
    !$omp parallel
    !$omp do private(i)
    do i = 1, tconn_num
      st_mat%crs_index(1)%offrow(i) = 0
      st_mat%crs_index(1)%offrow(i) = off_row(i)
      st_mat%left_offr(i) = 0
      st_mat%left_offr(i) = left_off(i)
      st_mat%right_offr(i) = 0
      st_mat%right_offr(i) = right_off(i)
      st_mat%array_var(1)%lumat(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, st_mat%nreg_num
      st_mat%crs_index(1)%offind(i) = 0
      st_mat%crs_index(1)%offind(i) = off_index(i)
      st_mat%array_var(1)%dmat(i) = DZERO
      st_mat%array_var(1)%rhs(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel
    st_mat%crs_index(1)%unknow = ncalc ; st_mat%crs_index(1)%lunum = tconn_num
    st_mat%crs_index(1)%offind(0) = off_index(0)

    if (st_ctrl%precon_type == 1) then
      allocate(st_mat%pro_var(st_ctrl%amg_nlevel), st_mat%res_var(st_ctrl%amg_nlevel))
      allocate(st_mat%array_var(1)%x(st_mat%nreg_num))
      !$omp parallel do private(i)
      do i = 1, st_mat%nreg_num
        st_mat%array_var(1)%x(i) = DZERO
      end do
      !$omp end parallel do
    end if

    deallocate(off_row, off_index, left_off, right_off)

  end subroutine allocate_matvec

end module allocate_solution

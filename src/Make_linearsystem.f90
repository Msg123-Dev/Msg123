module make_linearsystem
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO, DONE
  use types_module, only: coef_set, sol_set, matrix_set
  use utility_module, only: gpu_now
  use initial_module, only: st_ctrl, st_schm
  use set_cell, only: ncalc, ncals
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use prep_calculation, only: st_time
  use assign_boundary, only: st_forc
  use calc_function, only: calc_rech_rej
#ifdef MPI_MSG
  use utility_module, only: st_mpi
  use mpi_solve, only: senrec_rvectv
#endif

  implicit none
  private
  public :: allocate_matvec, make_matvec

  ! -- local

  contains

  subroutine allocate_matvec(st_mat, st_coef)
  !*********************************************************************************************
  ! allocate_matvec -- Allocate for matrix and vector
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    type(matrix_set), intent(in) :: st_mat
    type(coef_set), intent(inout) :: st_coef
    ! -- local

    !-------------------------------------------------------------------------------------------
    allocate(st_coef%temp_rhs(st_mat%nreg_num), st_coef%dkr_dpsi(st_mat%nreg_num))
    allocate(st_coef%dstor_dpsi(ncalc))
    allocate(st_coef%stod(ncalc), st_coef%cond(st_mat%nreg_num), st_coef%sead(ncalc))
    allocate(st_coef%dmats(ncalc))
    allocate(st_coef%rivd(ncalc), st_coef%lakd(ncalc), st_coef%recd(ncalc))
    allocate(st_coef%surd(st_bcnd%surf_num))
    allocate(st_coef%weld(ncalc), st_coef%deri_wrat(ncalc))
    allocate(st_coef%over_riv(st_bcnd%rive_num), st_coef%deri_r(st_bcnd%rive_num))
    allocate(st_coef%deri_ks_riv(st_bcnd%rive_num), st_coef%delh_r(st_bcnd%rive_num))
    allocate(st_coef%rel_riv(st_bcnd%rive_num), st_coef%dkr_riv(st_bcnd%rive_num))
    allocate(st_coef%tran_riv(st_bcnd%rive_num))
    allocate(st_coef%over_lak(st_bcnd%lake_num), st_coef%deri_l(st_bcnd%lake_num))
    allocate(st_coef%deri_ks_lak(st_bcnd%lake_num), st_coef%delh_l(st_bcnd%lake_num))
    allocate(st_coef%rel_lak(st_bcnd%lake_num), st_coef%dkr_lak(st_bcnd%lake_num))
    allocate(st_coef%tran_lak(st_bcnd%lake_num))
    allocate(st_coef%over_sur(ncals), st_coef%deri_s(ncals), st_coef%deri_ks_sur(ncals))
    allocate(st_coef%delh_s(ncals), st_coef%tran_sur(ncals))
    allocate(st_coef%deri_sea(st_bcnd%seal_num), st_coef%deri_ks_sea(st_bcnd%seal_num))
    allocate(st_coef%delh_sea(st_bcnd%seal_num), st_coef%rel_sea(st_bcnd%seal_num))
    allocate(st_coef%tran_sea(st_bcnd%seal_num))

  end subroutine allocate_matvec

  subroutine make_matvec(prev_func, d_flag, fscal, qext, st_coef, st_sol, st_mat)
  !*********************************************************************************************
  ! make_matvec -- Make matrix and vector
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_func
    use make_amg_matrix, only: make_amgmat
    ! -- inout
    real(DP), intent(in) :: prev_func(:)
    logical, intent(in) :: d_flag
    real(DP), intent(inout) :: fscal(:), qext
    type(coef_set), intent(inout) :: st_coef
    type(sol_set), intent(inout) :: st_sol
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_time%out_iter == 1) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, st_mat%nreg_num
        st_coef%temp_rhs(i) = DZERO
      end do
      !$omp end parallel do
      ! -- Calculate function value (func)
        call calc_func(st_sol%stor_old, st_sol%surf_head, st_mat, st_sol%stor_new,&
                       st_sol%head_new, st_sol%srat_new, st_sol%rel_perm, st_sol%surf_rati,&
                       st_coef%temp_rhs, fscal, qext)
    else
      ! -- Use the function value of the last iteration, which is at the same head
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        st_coef%temp_rhs(i) = prev_func(i)
      end do
      !$omp end parallel do
    end if

    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, st_mat%nreg_num
      st_mat%array_var(1)%rhs(i) = -st_coef%temp_rhs(i)
    end do
    !$omp end parallel do

    ! -- Make matrix (matrix)
      call make_matrix(st_mat%nreg_num, st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                       st_sol, st_coef, st_mat%array_var(1)%dmat, st_mat%array_var(1)%lumat)
    if (d_flag .and. st_schm%geog_flow_type == 1 .and. st_schm%rech_geog_type /= 0) then
      ! -- Add slope of recharge by the deeper cells (deep_rech)
        call add_deep_rech(st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                           st_sol%head_new, st_mat%array_var(1)%dmat,&
                           st_mat%array_var(1)%lumat, st_coef%deri_wrat)
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
    ! -- Send and Receive real vector value (rvectv)
      call senrec_rvectv(st_mat%array_var(1)%dmat)
      call senrec_rvectv(st_mat%array_var(1)%rhs)
    end if
#endif

    if (st_ctrl%precon_type == 1) then
      ! -- Make amg matrix (amgmat)
        call make_amgmat(st_mat)
    end if

  end subroutine make_matvec

  subroutine make_matrix(regn, offind, offrow, st_sol, st_coef, diamat, lumat)
  !*********************************************************************************************
  ! make_matrix -- Make matrix
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_sim
    use calc_parameter, only: calc_srat_rperm
    ! -- inout
    integer(I4), intent(in) :: regn
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(sol_set), intent(in) :: st_sol
    type(coef_set), intent(inout) :: st_coef
    real(DP), intent(out) :: diamat(:), lumat(:)
    ! -- local
    integer(I4) :: i, s
    logical :: rech_flag
    !-------------------------------------------------------------------------------------------
    rech_flag = st_schm%rech_dreg_type == 1 .or. st_schm%rech_hort_type == 2 .or.&
                st_schm%rech_dunn_type == 2 .or. st_schm%rech_geog_type /= 0
    !$acc update device(st_time%form_switch) if(gpu_now)
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      st_coef%dstor_dpsi(i) = DZERO ; st_coef%rivd(i) = DZERO ; st_coef%lakd(i) = DZERO
      st_coef%stod(i) = DZERO ; st_coef%sead(i) = DZERO ; st_coef%dmats(i) = DZERO
      st_coef%recd(i) = DZERO ; st_coef%weld(i) = DZERO
    end do
    !$omp end parallel do
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, regn
      st_coef%dkr_dpsi(i) = DZERO ; st_coef%cond(i) = DZERO
    end do
    !$omp end parallel do
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      st_coef%surd(i) = DZERO
    end do
    !$omp end parallel do

    ! -- Calculate saturation and relative permeability (srat_rperm)
      call calc_srat_rperm(ncalc, st_sol%head_new, dkr_dpsi=st_coef%dkr_dpsi,&
                           dstor_dpsi=st_coef%dstor_dpsi)

    if (st_sim%sim_type >= 0) then
      ! -- Form storage change (stochn)
        call form_stochn(st_coef%dstor_dpsi, st_coef%stod)
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
    ! -- Send and Receive real vector value (rvectv)
      call senrec_rvectv(st_coef%dkr_dpsi)
    end if
#endif

    ! -- Form connect flow from adjacent cells (connflow)
      call form_connflow(regn, offind, offrow, st_coef%dkr_dpsi, st_sol, st_coef%cond, lumat)

    ! -- Set river boundary dmat (rivebound)
      call set_rivebound(st_coef%dkr_dpsi, st_sol, st_coef%rivd, st_coef%over_riv,&
                         st_coef%deri_r, st_coef%deri_ks_riv, st_coef%delh_r, st_coef%rel_riv,&
                         st_coef%tran_riv, st_coef%dkr_riv)

    ! -- Set lake boundary dmat (lakebound)
      call set_lakebound(st_coef%dkr_dpsi, st_sol, st_coef%lakd, st_coef%over_lak,&
                         st_coef%deri_l, st_coef%deri_ks_lak, st_coef%delh_l, st_coef%rel_lak,&
                         st_coef%tran_lak, st_coef%dkr_lak)

    if (st_schm%geog_flow_type == 1) then
      ! -- Set wet ground boundary dmat (wetbound)
        call set_wetbound(offind, offrow, st_coef%dkr_dpsi, st_sol, lumat, st_coef%surd)
    else
      ! -- Set surface boundary dmat (surfbound)
        call set_surfbound(offind, offrow, st_coef%dkr_dpsi, st_sol, lumat, st_coef%surd,&
                           st_coef%over_sur, st_coef%deri_s, st_coef%deri_ks_sur,&
                           st_coef%delh_s, st_coef%tran_sur)
    end if

    ! -- Set sea boundary dmat (seabound)
      call set_seabound(st_coef%dkr_dpsi, st_sol, st_coef%sead, st_coef%deri_sea,&
                        st_coef%deri_ks_sea, st_coef%delh_sea, st_coef%rel_sea,&
                        st_coef%tran_sea)

    if (st_schm%well_head_type == 2) then
      ! -- Set well boundary dmat (wellbound)
        call set_wellbound(offind, offrow, st_sol, st_coef%weld, lumat)
    end if

    if (rech_flag) then
      ! -- Set recharge boundary dmat (rechbound)
        call set_rechbound(offind, offrow, st_sol, st_coef%recd, lumat)
    end if

    !$omp parallel
    !$omp do private(s)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do s = 1, ncals
      st_coef%dmats(s) = st_coef%surd(s) + st_coef%rivd(s) + st_coef%lakd(s)
    end do
    !$omp end do
    if (rech_flag) then
      !$omp do private(s)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do s = 1, ncals
        st_coef%dmats(s) = st_coef%dmats(s) + st_coef%recd(s)
      end do
      !$omp end do
    end if
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
    do i = ncals+1, ncalc
      st_coef%dmats(i) = st_coef%rivd(i) + st_coef%lakd(i)
    end do
    !$omp end do
    if (st_schm%rech_root_type /= 0 .and. st_schm%rech_dreg_type == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
      do i = ncals+1, ncalc
        st_coef%dmats(i) = st_coef%dmats(i) + st_coef%recd(i)
      end do
      !$omp end do
    end if
    if (st_schm%geog_flow_type == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
      do i = ncals+1, ncalc
        st_coef%dmats(i) = st_coef%dmats(i) + st_coef%surd(i)
      end do
      !$omp end do
    end if

    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      diamat(i) = st_coef%dmats(i) + st_coef%stod(i) + st_coef%cond(i) + st_coef%sead(i) +&
                  st_coef%weld(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine make_matrix

  subroutine form_stochn(dstor_dpsi, dmat_sto)
  !*********************************************************************************************
  ! form_stochn -- Form storage change
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: dstor_dpsi(:)
    real(DP), intent(out) :: dmat_sto(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      dmat_sto(i) = -dstor_dpsi(i)*st_time%delt_inv*st_geom%cell_vol(i)
    end do
    !$omp end parallel do

  end subroutine form_stochn

  subroutine form_connflow(regn, offind, offrow, dkr_dpsi, st_sol, dmat_con, lumat_con)
  !*********************************************************************************************
  ! form_connflow -- Form connect flow from adjacent cells
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_hyd_upwind
    ! -- inout
    integer(I4), intent(in) :: regn
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: dkr_dpsi(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_con(:)
    real(DP), intent(out) :: lumat_con(:)
    ! -- local
    integer(I4) :: i, j, ind, tot_ind
    real(DP) :: delhead, relat, cond, deri_kr
    logical :: newton_flag
    !-------------------------------------------------------------------------------------------
    tot_ind = offind(regn) ; newton_flag = st_time%form_switch == 1
    !$omp parallel do private(i, j, ind, delhead, relat, cond, deri_kr)
    !$acc parallel loop gang vector if(gpu_now .and. tot_ind > 0) default(present) private(j,&
    !$acc   delhead, relat, cond, deri_kr)
    do i = 1, regn
      !$acc loop seq
      do ind = offind(i-1)+1, offind(i)
        j = offrow(ind) ; delhead = st_sol%head_new(j) - st_sol%head_new(i)
        ! -- Calculate hydradulic conductivity by upwind (hyd_upwind)
          call calc_hyd_upwind(-delhead, st_sol%rel_perm(i), st_sol%rel_perm(j), relat)
        cond = st_hydr%hydf_conn(ind)*relat*st_hydr%abyd_conn(ind)
        lumat_con(ind) = cond ; dmat_con(i) = dmat_con(i) - cond
        if (newton_flag .and. delhead <= DZERO) then
          deri_kr = st_hydr%hydf_conn(ind)*dkr_dpsi(i)*delhead*st_hydr%abyd_conn(ind)
          dmat_con(i) = dmat_con(i) + deri_kr
        else if (newton_flag) then
          deri_kr = st_hydr%hydf_conn(ind)*dkr_dpsi(j)*delhead*st_hydr%abyd_conn(ind)
          lumat_con(ind) = lumat_con(ind) + deri_kr
        end if
      end do
    end do
    !$omp end parallel do

  end subroutine form_connflow

  subroutine set_rivebound(dkr, st_sol, dmat, over, deri, deri_ks, delh, rel, tran, dkr_r)
  !*********************************************************************************************
  ! set_rivebound -- Set river boundary to dmat
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: dkr(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat(:)
    real(DP), intent(out) :: over(:), deri(:), deri_ks(:), delh(:), rel(:), tran(:), dkr_r(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)
    do i = 1, st_bcnd%rive_num
      over(i) = DZERO ; deri(i) = DZERO ; deri_ks(i) = DZERO
      delh(i) = DZERO ; rel(i) = DZERO ; tran(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      rel(i) = st_sol%rel_perm(c)
      dkr_r(i) = dkr(c)
      head_eff = max(st_forc%rive_head(i), st_forc%rive_bott(i))
      if (st_forc%rive_head(i) > st_forc%rive_bott(i)) then
        bott_eff = st_forc%rive_bott(i) - st_forc%rive_bedt(i)
      else
        bott_eff = st_forc%rive_bott(i)
      end if
      tran(i) = st_forc%rive_hydk(i)*st_forc%abyd_rive(i)
      if (st_forc%rive_bedt(i) > DZERO) then
        rel(i) = DONE ; dkr_r(i) = DZERO
      end if
      if (st_sol%head_new(c) >= bott_eff) then
        delh(i) = head_eff - st_sol%head_new(c)
        over(i) = DONE
        deri(i) = -tran(i)*rel(i)
      else
        delh(i) = head_eff - bott_eff
        over(i) = DZERO
        deri(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)
      do i = 1, st_bcnd%rive_num
        deri_ks(i) = dkr_r(i)*delh(i)*tran(i)
      end do
      !$omp end do
    end if

    !$omp do private(i, c)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)&
    !$acc   private(c)
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      dmat(c) = deri(i) + deri_ks(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_rivebound

  subroutine set_lakebound(dkr, st_sol, dmat, over, deri, deri_ks, delh, rel, tran, dkr_l)
  !*********************************************************************************************
  ! set_lakebound -- Set lake boundary to dmat
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: dkr(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat(:)
    real(DP), intent(out) :: over(:), deri(:), deri_ks(:), delh(:), rel(:), tran(:), dkr_l(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)
    do i = 1, st_bcnd%lake_num
      over(i) = DZERO ; deri(i) = DZERO ; deri_ks(i) = DZERO
      delh(i) = DZERO ; rel(i) = DZERO ; tran(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      rel(i) = st_sol%rel_perm(c)
      dkr_l(i) = dkr(c)
      head_eff = max(st_forc%lake_head(i), st_forc%lake_bott(i))
      if (st_forc%lake_head(i) > st_forc%lake_bott(i)) then
        bott_eff = st_forc%lake_bott(i) - st_forc%lake_bedt(i)
      else
        bott_eff = st_forc%lake_bott(i)
      end if
      tran(i) = st_forc%lake_hydk(i)*st_forc%abyd_lake(i)
      if (st_forc%lake_bedt(i) > DZERO) then
        rel(i) = DONE ; dkr_l(i) = DZERO
      end if
      if (st_sol%head_new(c) >= bott_eff) then
        delh(i) = head_eff - st_sol%head_new(c)
        over(i) = DONE
        deri(i) = -tran(i)*rel(i)
      else
        delh(i) = head_eff - bott_eff
        over(i) = DZERO
        deri(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)
      do i = 1, st_bcnd%lake_num
        deri_ks(i) = dkr_l(i)*delh(i)*tran(i)
      end do
      !$omp end do
    end if

    !$omp do private(i, c)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)&
    !$acc   private(c)
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      dmat(c) = deri(i) + deri_ks(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_lakebound

  subroutine set_surfbound(conn_ind, conn_cell, dkr, st_sol, lumat_sur, dmat, over, deri,&
                           deri_ks, delh, tran)
  !*********************************************************************************************
  ! set_surfbound -- Set surface boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_topcell_wrat
    ! -- inout
    integer(I4), intent(in) :: conn_ind(0:), conn_cell(:)
    real(DP), intent(in) :: dkr(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: lumat_sur(:)
    real(DP), intent(out) :: dmat(:)
    real(DP), intent(out) :: over(:), deri(:), deri_ks(:), delh(:), tran(:)
    ! -- local
    integer(I4) :: i, j
    real(DP) :: wet_rati, drati, drati_next
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      over(i) = DZERO ; deri(i) = DZERO ; deri_ks(i) = DZERO
      delh(i) = DZERO ; tran(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      tran(i) = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)
      if (st_sol%head_new(i) >= st_hydr%surf_top(i)) then
        if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
          delh(i) = st_sol%surf_head(i) - st_sol%head_new(i)
        else
          delh(i) = st_hydr%surf_bott(i) - st_sol%head_new(i)
        end if
        over(i) = DONE
        deri(i) = -tran(i)*st_sol%rel_perm(i)*st_sol%surf_rati(i)
      else if (st_sol%head_new(i) >= st_hydr%surf_bott(i)) then
        if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
          delh(i) = st_sol%surf_head(i) - st_sol%head_new(i)
        else
          delh(i) = st_hydr%surf_bott(i) - st_sol%head_new(i)
        end if
        over(i) = DONE
        deri(i) = -tran(i)*st_sol%rel_perm(i)*st_sol%surf_rati(i)
      else if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
        delh(i) = st_sol%surf_head(i) - st_hydr%surf_bott(i)
        over(i) = DZERO
        deri(i) = DZERO
      else
        delh(i) = DZERO
        over(i) = DONE
        deri(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i, j, wet_rati, drati, drati_next)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)&
      !$acc   private(j, wet_rati, drati, drati_next)
      do i = 1, ncals
        deri_ks(i) = dkr(i)*delh(i)*tran(i)*st_sol%surf_rati(i)
        if (delh(i) < DZERO .and. st_hydr%surf_reli(i) /= DZERO .and.&
            st_geom%cell_down(i) > 0) then
          ! -- Calculate wet part of the ground beside the top cell (topcell_wrat)
            call calc_topcell_wrat(i, st_sol%head_new, st_schm%rech_geog_hwid, wet_rati, drati,&
                               drati_next)
          deri_ks(i) = deri_ks(i) + tran(i)*st_sol%rel_perm(i)*delh(i)*drati
          do j = conn_ind(i-1)+1, conn_ind(i)
            if (conn_cell(j) == st_geom%cell_down(i)) then
              lumat_sur(j) = lumat_sur(j) + tran(i)*st_sol%rel_perm(i)*delh(i)*drati_next
            end if
          end do
        else if (delh(i) < DZERO .and. st_sol%head_new(i) < st_hydr%surf_top(i) .and.&
                 st_hydr%surf_reli(i) /= DZERO) then
          deri_ks(i) = deri_ks(i) + tran(i)*st_sol%rel_perm(i)*delh(i)*&
                           st_hydr%surf_parm(i)*st_sol%surf_rati(i)/&
                           (st_sol%head_new(i)-st_hydr%surf_bott(i))
        end if
      end do
      !$omp end do
    end if

    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      dmat(i) = deri(i) + deri_ks(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_surfbound

  subroutine set_wetbound(conn_ind, conn_cell, dkr, st_sol, lumat_wet, dmat_wet)
  !*********************************************************************************************
  ! set_wetbound -- Set wet ground boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: delh_s, calc_wet_ground
    ! -- inout
    integer(I4), intent(in) :: conn_ind(0:), conn_cell(:)
    real(DP), intent(in) :: dkr(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: lumat_wet(:)
    real(DP), intent(out) :: dmat_wet(:)
    ! -- local
    integer(I4) :: i, j, c, n, up_cell
    real(DP) :: cond, perm, dperm, wet_rati, wet_head, next_rati, next_head, dhead_next
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      dmat_wet(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, j, c, n, up_cell, cond, perm, dperm, wet_rati, wet_head)&
    !$omp&   private(next_rati, next_head, dhead_next)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)&
    !$acc   private(j, c, n, up_cell, cond, perm, dperm, wet_rati, wet_head, next_rati,&
    !$acc   next_head, dhead_next)
    do i = 1, ncals
      c = i ; up_cell = 0 ; cond = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)
      do while (c > 0)
        n = st_geom%cell_next(c) ; perm = st_sol%rel_perm(c)
        dperm = merge(dkr(c), DZERO, st_time%form_switch == 1)
        if (up_cell == 0 .and. st_geom%cell_down(c) > 0) then
          perm = DONE ; dperm = DZERO
        end if
        dmat_wet(c) = -cond*(perm*st_sol%surf_rati(c)+dperm*delh_s(c))
        ! -- Calculate wet ground beside a cell (wet_ground)
          call calc_wet_ground(i, c, up_cell, st_sol%head_new, wet_rati, wet_head, next_rati,&
                               next_head, dhead_next)
        if (st_time%form_switch == 1 .and. abs(dhead_next) > DZERO) then
          do j = conn_ind(c-1)+1, conn_ind(c)
            if (conn_cell(j) == n) then
              lumat_wet(j) = lumat_wet(j) - cond*perm*dhead_next
            end if
          end do
        else if (st_time%form_switch /= 1 .and. up_cell == 0) then
          ! the matrix of the Picard iteration stays symmetric
          dmat_wet(c) = dmat_wet(c) - cond*perm*dhead_next
        end if
        up_cell = c ; c = n
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_wetbound

  subroutine set_seabound(dkr, st_sol, dmat, deri, deri_ks, delh, rel, tran)
  !*********************************************************************************************
  ! set_seabound -- Set sea boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_kr_cell
    ! -- inout
    real(DP), intent(in) :: dkr(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat(:)
    real(DP), intent(out) :: deri(:), deri_ks(:), delh(:), rel(:), tran(:)
    ! -- local
    integer(I4) :: i, j, c, s
    real(DP) :: relat
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)
    do i = 1, st_bcnd%seal_num
      deri(i) = DZERO ; deri_ks(i) = DZERO ; delh(i) = DZERO
      rel(i) = DZERO ; tran(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, s, relat)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
    !$acc   private(c, s, relat)
    do i = 1, st_bcnd%seal_num
      c = st_bcnd%seal2calc(i) ; s = st_bcnd%seal2seal(i)
      delh(i) = st_forc%read_seal(s) - st_sol%head_new(c)
      if (delh(i) > DZERO) then
        ! -- Relative permeability of the cell at the sea head (kr_cell)
          call calc_kr_cell(c, st_forc%read_seal(s)-st_hydr%krpos_seal(i), relat)
      else
        relat = st_sol%rel_perm(c)
      end if
      rel(i) = relat*st_hydr%hydf_seal(i)
      deri(i) = -rel(i)*st_hydr%abyd_seal(i)
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i, c)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
      !$acc   private(c)
      do i = 1, st_bcnd%seal_num
        c = st_bcnd%seal2calc(i)
        if (delh(i) <= DZERO) then
          deri_ks(i) = dkr(c)*st_hydr%hydf_seal(i)*delh(i)*st_hydr%abyd_seal(i)
        end if
      end do
      !$omp end do
    end if

    !$omp do private(i, j, c)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
    !$acc   private(j, c)
    do i = 1, st_bcnd%seal_num
      c = st_bcnd%seal2calc(i)
      if (i > 1) then
        if (st_bcnd%seal2calc(i-1) == c) then
          cycle
        end if
      end if
      do j = i, st_bcnd%seal_num
        if (st_bcnd%seal2calc(j) /= c) then
          exit
        end if
        dmat(c) = dmat(c) + deri(j) + deri_ks(j)
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_seabound

  subroutine set_wellbound(offind, offrow, st_sol, dmat_wel, lumat_wel)
  !*********************************************************************************************
  ! set_wellbound -- Set well boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_well_head, calc_well_lack, calc_well_cond
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_wel(:), lumat_wel(:)
    ! -- local
    integer(I4) :: i, j, k, n, m, ind, sta_wind, end_wind, wcon_top, down_cell
    real(DP) :: well_resi, cond_sum, head_ref, head_mean, cond, dcond, head_bott, delh, rati
    real(DP) :: diag, lack, pump_rati, dpump
    logical :: bott_flag, dry_flag, lack_flag
    !-------------------------------------------------------------------------------------------
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%well_num > 0) default(present)&
    !$acc   private(j, k, n, m, ind, sta_wind, end_wind, wcon_top, down_cell, well_resi,&
    !$acc   cond_sum, head_ref, head_mean, cond, dcond, head_bott, delh, rati, diag, lack,&
    !$acc   pump_rati, dpump, bott_flag, dry_flag, lack_flag)
    do i = 1, st_bcnd%well_num
      sta_wind = st_bcnd%well_index(i-1) + 1 ; end_wind = st_bcnd%well_index(i)
      ! -- Calculate rate that a well lacks at the layer bottoms (well_lack)
        call calc_well_lack(i, st_sol%head_new, lack, pump_rati, cond_sum, lack_flag, dpump)
      if (.not. lack_flag) then
        ! -- Calculate well head (well_head)
          call calc_well_head(i, st_sol%head_new, wcon_top, well_resi, cond_sum, head_ref,&
                              head_mean, bott_flag)
      end if
      !$acc loop seq
      do k = sta_wind, end_wind
        st_hydr%well_rati(k) = DZERO ; st_hydr%deri_well(k) = DZERO
        if (lack_flag) then
          j = st_bcnd%well_conn(k)
          call calc_well_cond(i, k, st_sol%head_new(j), cond, dcond)
          if (cond > DZERO) then
            if (st_time%form_switch /= 1) then
              dcond = DZERO
            end if
            rati = cond/cond_sum
            delh = st_sol%head_new(j) - st_forc%well_bott(i) - max(st_hydr%wcell_bott(k), DZERO)
            diag = cond + dcond*(delh+lack*pump_rati/cond_sum)
            st_hydr%well_rati(k) = rati
            ! the cut of the lacking rate changes with the head too
            st_hydr%deri_well(k) = diag - (DONE-pump_rati)*(cond+dcond*delh) - lack*dpump*dcond
            diag = rati*st_hydr%deri_well(k) - diag
            !$acc atomic update
            dmat_wel(j) = dmat_wel(j) + diag
          end if
        else if (cond_sum > DZERO .or. bott_flag) then
          j = st_bcnd%well_conn(k)
          call calc_well_cond(i, k, st_sol%head_new(j), cond, dcond)
          head_bott = st_sol%head_new(j) - st_forc%well_bott(i)
          dry_flag = st_schm%well_bott_type == 1 .and. head_bott <= DZERO
          if (dry_flag) then
            head_bott = DZERO
          end if
          if (k < wcon_top) then
            rati = DZERO ; delh = st_hydr%wcell_bott(k) - head_bott
          else if (bott_flag) then
            rati = DZERO ; delh = -head_bott
          else
            rati = cond/cond_sum
            delh = well_resi/cond_sum + (head_mean-(head_bott-head_ref))
          end if
          dcond = dcond*delh
          if (st_time%form_switch /= 1) then
            dcond = DZERO
          end if
          if (dry_flag) then
            cond = DZERO
          end if
          diag = (dcond-cond)*(DONE-rati)
          if (.not. bott_flag .and. (.not. dry_flag .or. st_time%form_switch == 1)) then
            st_hydr%well_rati(k) = rati
          end if
          ! Picard leaves out the effect of a cell above the well level to stay symmetric
          if (.not. bott_flag .and. (k >= wcon_top .or. st_time%form_switch == 1)) then
            st_hydr%deri_well(k) = cond - dcond
          end if
          !$acc atomic update
          dmat_wel(j) = dmat_wel(j) + diag
        end if
      end do
      ! only the adjacent layers are in the matrix, add_wellflow has the others
      !$acc loop seq
      do k = sta_wind, end_wind
        j = st_bcnd%well_conn(k) ; down_cell = st_geom%cell_down(j)
        !$acc loop seq
        do n = sta_wind, end_wind
          m = st_bcnd%well_conn(n)
          if (down_cell == m .or. st_geom%cell_down(m) == j) then
            !$acc loop seq
            do ind = offind(j-1)+1, offind(j)
              if (offrow(ind) == m) then
                !$acc atomic update
                lumat_wel(ind) = lumat_wel(ind) + st_hydr%well_rati(k)*st_hydr%deri_well(n)
              end if
            end do
          end if
        end do
      end do
    end do

  end subroutine set_wellbound

  subroutine set_rechbound(offind, offrow, st_sol, dmat_rec, lumat_rec)
  !*********************************************************************************************
  ! set_rechbound -- Set recharge boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_rech_fact
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_rec(:), lumat_rec(:)
    ! -- local
    integer(I4) :: i, s, c, k, j, up_cell
    real(DP) :: rech_fact, drech_fact, rech_val, sum_rfra, dist_rech, rest_rech
    real(DP) :: up_dist, up_drech, drech_next
    logical :: rej_flag
    !-------------------------------------------------------------------------------------------
    rej_flag = st_schm%rech_hort_type == 2 .or. st_schm%rech_dunn_type == 2 .or.&
               st_schm%rech_geog_type /= 0
    !$omp parallel do private(i, s, c, k, j, up_cell, rech_fact, drech_fact, rech_val)&
    !$omp&            private(sum_rfra, dist_rech, rest_rech, up_dist, up_drech, drech_next)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rech_num > 0) default(present)&
    !$acc   private(s, c, k, j, up_cell, rech_fact, drech_fact, rech_val, sum_rfra, dist_rech,&
    !$acc   rest_rech, up_dist, up_drech, drech_next)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i)
      if (st_schm%rech_root_type /= 0 .and. st_schm%rech_dreg_type == 1 .and.&
          st_forc%calc_rech(i) < DZERO) then
        c = s ; sum_rfra = DZERO
        do k = 1, st_bcnd%root_num(s)
          sum_rfra = sum_rfra + st_hydr%read_rfra(c) ; c = st_geom%cell_down(c)
        end do
        c = s ; up_cell = 0 ; rest_rech = DZERO ; up_dist = DZERO ; up_drech = DZERO
        do k = 1, st_bcnd%root_num(s)
          if (st_schm%rech_root_type == 2) then
            dist_rech = merge(DONE, rest_rech, k == 1)
          else
            dist_rech = st_hydr%read_rfra(c)/sum_rfra + rest_rech
          end if
          call calc_rech_fact(st_sol%head_new(c)-st_geom%cell_top(c), st_schm%rech_dreg_hmin,&
                              st_schm%rech_dreg_hwid, rech_fact, drech_fact)
          dmat_rec(c) = st_forc%calc_rech(i)*dist_rech*drech_fact
          if (st_time%form_switch == 1 .and. up_cell > 0 .and. st_schm%rech_root_type /= 1) then
            do j = offind(c-1)+1, offind(c)
              if (offrow(j) == up_cell) then
                lumat_rec(j) = lumat_rec(j) - st_forc%calc_rech(i)*rech_fact*up_dist*up_drech
              end if
            end do
          end if
          up_cell = c ; up_dist = dist_rech ; up_drech = drech_fact
          if (st_schm%rech_root_type /= 1) then
            rest_rech = dist_rech*(DONE-rech_fact)
          end if
          c = st_geom%cell_down(c)
        end do
      else if (st_schm%rech_dreg_type == 1 .and. st_forc%calc_rech(i) < DZERO) then
        call calc_rech_fact(st_sol%head_new(s)-st_geom%cell_top(s), st_schm%rech_dreg_hmin,&
                            st_schm%rech_dreg_hwid, rech_fact, drech_fact)
        dmat_rec(s) = st_forc%calc_rech(i)*drech_fact
      else if (rej_flag .and. st_forc%calc_rech(i) > DZERO) then
        call calc_rech_rej(i, s, st_sol%head_new, rech_val, dqval=drech_fact, dqnext=drech_next)
        dmat_rec(s) = drech_fact
        if (st_time%form_switch == 1 .and. abs(drech_next) > DZERO) then
          do j = offind(s-1)+1, offind(s)
            if (offrow(j) == st_geom%cell_down(s)) then
              lumat_rec(j) = lumat_rec(j) + drech_next
            end if
          end do
        end if
      end if
    end do
    !$omp end parallel do

  end subroutine set_rechbound

  subroutine add_deep_rech(offind, offrow, cell_head, diamat, lumat, dwrat)
  !*********************************************************************************************
  ! add_deep_rech -- Add slope of recharge by the heads of the deeper cells to the next cell
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_column_wrat
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: cell_head(:), diamat(:)
    real(DP), intent(inout) :: lumat(:), dwrat(:)
    ! -- local
    integer(I4) :: i, s, c, j, up_cell, low_cell
    real(DP) :: rech_val, dry_rech, rati, drati, drati_next, upper_val, lower_val, diag_val
    real(DP) :: follow_rati, slope
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, s, c, j, up_cell, low_cell, rech_val, dry_rech, rati, drati)&
    !$omp&            private(drati_next, upper_val, lower_val, diag_val, follow_rati, slope)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rech_num > 0) default(present)&
    !$acc   private(s, c, j, up_cell, low_cell, rech_val, dry_rech, rati, drati, drati_next,&
    !$acc   upper_val, lower_val, diag_val, follow_rati, slope)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i) ; c = s ; low_cell = 0 ; slope = DZERO ; follow_rati = DZERO
      if (st_forc%calc_rech(i) > DZERO) then
        call calc_rech_rej(i, s, cell_head, rech_val, dryval=dry_rech)
        ! -- Calculate wet part of the ground of a column (column_wrat)
          call calc_column_wrat(s, cell_head, st_schm%rech_geog_hwid, rati, drati, drati_next,&
                                dwrat)
        do while (st_geom%cell_next(c) > 0)
          c = st_geom%cell_next(c) ; slope = max(slope, dwrat(c))
        end do
      end if
      if (slope > DZERO) then
        ! each cell follows the cell above it by the ratio from the matrix of the column
        slope = DZERO
        do while (st_geom%cell_prev(c) /= s)
          up_cell = st_geom%cell_prev(c) ; upper_val = DZERO ; lower_val = DZERO
          do j = offind(c-1)+1, offind(c)
            if (offrow(j) == up_cell) then
              upper_val = lumat(j)
            else if (offrow(j) == low_cell) then
              lower_val = lumat(j)
            end if
          end do
          diag_val = diamat(c) + lower_val*follow_rati ; follow_rati = DZERO
          if (diag_val < DZERO) then
            follow_rati = min(max(-upper_val/diag_val, DZERO), DONE)
          end if
          slope = (slope+dwrat(c))*follow_rati ; low_cell = c ; c = up_cell
        end do
        do j = offind(s-1)+1, offind(s)
          if (offrow(j) == c) then
            lumat(j) = lumat(j) - dry_rech*slope
          end if
        end do
      end if
    end do
    !$omp end parallel do

  end subroutine add_deep_rech

end module make_linearsystem

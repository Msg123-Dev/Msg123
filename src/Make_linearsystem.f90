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
    integer(I4) :: tot_ind
    !-------------------------------------------------------------------------------------------
    tot_ind = st_mat%crs_index(1)%offind(st_mat%nreg_num)

    allocate(st_coef%temp_rhs(st_mat%nreg_num), st_coef%dkr_dpsi(st_mat%nreg_num))
    allocate(st_coef%dstor_dpsi(ncalc))
    allocate(st_coef%stod(ncalc), st_coef%cond(st_mat%nreg_num), st_coef%sead(ncalc))
    allocate(st_coef%dmats(ncalc))
    allocate(st_coef%rivd(ncalc), st_coef%lakd(ncalc), st_coef%surd(ncals), st_coef%recd(ncalc))
    allocate(st_coef%weld(ncalc))
    allocate(st_coef%deri_dcon(tot_ind), st_coef%rel_hyd(tot_ind), st_coef%deri_lucon(tot_ind))
    allocate(st_coef%deri_con1(tot_ind), st_coef%deri_con2(tot_ind))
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

  subroutine make_matvec(st_coef, st_sol, st_mat, fscal, qext)
  !*********************************************************************************************
  ! make_matvec -- Make matrix and vector
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_func
    use make_amg_matrix, only: make_amgmat
    ! -- inout
    type(coef_set), intent(inout) :: st_coef
    type(sol_set), intent(inout) :: st_sol
    type(matrix_set), intent(inout) :: st_mat
    real(DP), intent(out) :: fscal(:), qext
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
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

    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, st_mat%nreg_num
      st_mat%array_var(1)%rhs(i) = -st_coef%temp_rhs(i)
    end do
    !$omp end parallel do

    ! -- Make matrix (matrix)
      call make_matrix(st_mat%nreg_num, st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
                       st_sol, st_coef, st_mat%array_var(1)%dmat, st_mat%array_var(1)%lumat)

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
                st_schm%rech_dunn_type == 2 .or. st_schm%rech_geog_type == 2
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
      call form_connflow(regn, offind, offrow, st_coef%dkr_dpsi, st_sol, st_coef%cond,&
                         lumat, st_coef%deri_dcon, st_coef%rel_hyd, st_coef%deri_lucon,&
                         st_coef%deri_con1, st_coef%deri_con2)

    ! -- Set river boundary dmat (rivebound)
      call set_rivebound(st_coef%dkr_dpsi, st_sol, st_coef%rivd, st_coef%over_riv,&
                         st_coef%deri_r, st_coef%deri_ks_riv, st_coef%delh_r, st_coef%rel_riv,&
                         st_coef%tran_riv, st_coef%dkr_riv)

    ! -- Set lake boundary dmat (lakebound)
      call set_lakebound(st_coef%dkr_dpsi, st_sol, st_coef%lakd, st_coef%over_lak,&
                         st_coef%deri_l, st_coef%deri_ks_lak, st_coef%delh_l, st_coef%rel_lak,&
                         st_coef%tran_lak, st_coef%dkr_lak)

    ! -- Set surface boundary dmat (surfbound)
      call set_surfbound(st_coef%dkr_dpsi, st_sol, st_coef%surd, st_coef%over_sur,&
                         st_coef%deri_s, st_coef%deri_ks_sur, st_coef%delh_s, st_coef%tran_sur)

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

  subroutine form_connflow(regn, offind, offrow, dkr_dpsi, st_sol, dmat_con, lumat_con,&
                           deri_dcon, rel_hyd, deri_lucon, deri_con1, deri_con2)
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
    real(DP), intent(out) :: deri_dcon(:), rel_hyd(:), deri_lucon(:), deri_con1(:), deri_con2(:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: tot_ind, sta_ind, end_ind, ind
    real(DP) :: delhead, relp1, relp2, relat
    !-------------------------------------------------------------------------------------------
    tot_ind = offind(regn)
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. tot_ind > 0) default(present)
    do i = 1, tot_ind
      deri_dcon(i) = DZERO ; rel_hyd(i) = DZERO ; deri_lucon(i) = DZERO
      deri_con1(i) = DZERO ; deri_con2(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, j, k, sta_ind, end_ind, ind, relat, delhead, relp1, relp2)
    !$acc parallel loop gang vector if(gpu_now .and. tot_ind > 0) default(present) private(j,&
    !$acc   k, sta_ind, end_ind, ind, relat, delhead, relp1, relp2)
    do i = 1, regn
      sta_ind = offind(i-1) ; end_ind = offind(i)
      do k = 1, end_ind-sta_ind
        ind = sta_ind + k ; j = offrow(ind)
        delhead = st_sol%head_new(j) - st_sol%head_new(i)
        relp1 = st_sol%rel_perm(i) ; relp2 = st_sol%rel_perm(j)

        ! -- Calculate hydradulic conductivity by upwind (hyd_upwind)
          call calc_hyd_upwind(-delhead, relp1, relp2, relat)

        rel_hyd(ind) = st_hydr%hydf_conn(ind)*relat
        deri_dcon(ind) = -rel_hyd(ind)*st_hydr%abyd_conn(ind)
        deri_lucon(ind) = rel_hyd(ind)*st_hydr%abyd_conn(ind)
      end do
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i, j, k, sta_ind, end_ind, ind, delhead)
      !$acc parallel loop gang vector if(gpu_now .and. tot_ind > 0) default(present) private(j,&
      !$acc   k, sta_ind, end_ind, ind, delhead)
      do i = 1, regn
        sta_ind = offind(i-1)
        end_ind = offind(i)
        do k = 1, end_ind-sta_ind
          ind = sta_ind + k
          j = offrow(ind)

          delhead = st_sol%head_new(j) - st_sol%head_new(i)

          if (delhead <= DZERO) then
            deri_con1(ind) = st_hydr%hydf_conn(ind)*dkr_dpsi(i)*delhead*st_hydr%abyd_conn(ind)
          else
            deri_con2(ind) = st_hydr%hydf_conn(ind)*dkr_dpsi(j)*delhead*st_hydr%abyd_conn(ind)
          end if
        end do
      end do
      !$omp end do
    end if

    !$omp do private(i, k, sta_ind, end_ind, ind)
    !$acc parallel loop gang vector if(gpu_now .and. tot_ind > 0) default(present) private(k,&
    !$acc   sta_ind, end_ind, ind)
    do i = 1, regn
      sta_ind = offind(i-1) ; end_ind = offind(i)
      do k = 1, end_ind-sta_ind
        ind = sta_ind + k
        lumat_con(ind) = deri_lucon(ind) + deri_con2(ind)
        dmat_con(i) = dmat_con(i) + deri_dcon(ind) + deri_con1(ind)
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine form_connflow

  subroutine set_rivebound(dkr_dpsi, st_sol, dmat_riv, over_riv, deri_r, deri_ks_riv, delh_r,&
                           rel_riv, tran_riv, dkr_riv)
  !*********************************************************************************************
  ! set_rivebound -- Set river boundary to dmat
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: dkr_dpsi(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_riv(:)
    real(DP), intent(out) :: over_riv(:), deri_r(:), deri_ks_riv(:), delh_r(:)
    real(DP), intent(out) :: rel_riv(:), tran_riv(:)
    real(DP), intent(out) :: dkr_riv(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)
    do i = 1, st_bcnd%rive_num
      over_riv(i) = DZERO ; deri_r(i) = DZERO ; deri_ks_riv(i) = DZERO
      delh_r(i) = DZERO ; rel_riv(i) = DZERO ; tran_riv(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      rel_riv(i) = st_sol%rel_perm(c)
      dkr_riv(i) = dkr_dpsi(c)
      head_eff = max(st_forc%rive_head(i), st_forc%rive_bott(i))
      if (st_forc%rive_head(i) > st_forc%rive_bott(i)) then
        bott_eff = st_forc%rive_bott(i) - st_forc%rive_bedt(i)
      else
        bott_eff = st_forc%rive_bott(i)
      end if
      tran_riv(i) = st_forc%rive_hydk(i)*st_forc%abyd_rive(i)
      if (st_forc%rive_bedt(i) > DZERO) then
        rel_riv(i) = DONE ; dkr_riv(i) = DZERO
      end if
      if (st_sol%head_new(c) >= bott_eff) then
        delh_r(i) = head_eff - st_sol%head_new(c)
        over_riv(i) = DONE
        deri_r(i) = -tran_riv(i)*rel_riv(i)
      else
        delh_r(i) = head_eff - bott_eff
        over_riv(i) = DZERO
        deri_r(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)
      do i = 1, st_bcnd%rive_num
        deri_ks_riv(i) = dkr_riv(i)*delh_r(i)*tran_riv(i)
      end do
      !$omp end do
    end if

    !$omp do private(i, c)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)&
    !$acc   private(c)
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      dmat_riv(c) = deri_r(i) + deri_ks_riv(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_rivebound

  subroutine set_lakebound(dkr_dpsi, st_sol, dmat_lak, over_lak, deri_l, deri_ks_lak, delh_l,&
                           rel_lak, tran_lak, dkr_lak)
  !*********************************************************************************************
  ! set_lakebound -- Set lake boundary to dmat
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: dkr_dpsi(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_lak(:)
    real(DP), intent(out) :: over_lak(:), deri_l(:), deri_ks_lak(:), delh_l(:)
    real(DP), intent(out) :: rel_lak(:), tran_lak(:)
    real(DP), intent(out) :: dkr_lak(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)
    do i = 1, st_bcnd%lake_num
      over_lak(i) = DZERO ; deri_l(i) = DZERO ; deri_ks_lak(i) = DZERO
      delh_l(i) = DZERO ; rel_lak(i) = DZERO ; tran_lak(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      rel_lak(i) = st_sol%rel_perm(c)
      dkr_lak(i) = dkr_dpsi(c)
      head_eff = max(st_forc%lake_head(i), st_forc%lake_bott(i))
      if (st_forc%lake_head(i) > st_forc%lake_bott(i)) then
        bott_eff = st_forc%lake_bott(i) - st_forc%lake_bedt(i)
      else
        bott_eff = st_forc%lake_bott(i)
      end if
      tran_lak(i) = st_forc%lake_hydk(i)*st_forc%abyd_lake(i)
      if (st_forc%lake_bedt(i) > DZERO) then
        rel_lak(i) = DONE ; dkr_lak(i) = DZERO
      end if
      if (st_sol%head_new(c) >= bott_eff) then
        delh_l(i) = head_eff - st_sol%head_new(c)
        over_lak(i) = DONE
        deri_l(i) = -tran_lak(i)*rel_lak(i)
      else
        delh_l(i) = head_eff - bott_eff
        over_lak(i) = DZERO
        deri_l(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)
      do i = 1, st_bcnd%lake_num
        deri_ks_lak(i) = dkr_lak(i)*delh_l(i)*tran_lak(i)
      end do
      !$omp end do
    end if

    !$omp do private(i, c)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)&
    !$acc   private(c)
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      dmat_lak(c) = deri_l(i) + deri_ks_lak(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_lakebound

  subroutine set_surfbound(dkr_dpsi, st_sol, dmat_sur, over_sur, deri_s, deri_ks_sur, delh_s,&
                           tran_sur)
  !*********************************************************************************************
  ! set_surfbound -- Set surface boundary to dmat
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: dkr_dpsi(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(out) :: dmat_sur(:)
    real(DP), intent(out) :: over_sur(:), deri_s(:), deri_ks_sur(:), delh_s(:), tran_sur(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      over_sur(i) = DZERO ; deri_s(i) = DZERO ; deri_ks_sur(i) = DZERO
      delh_s(i) = DZERO ; tran_sur(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      tran_sur(i) = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)
      if (st_sol%head_new(i) >= st_hydr%surf_top(i)) then
        if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
          delh_s(i) = st_sol%surf_head(i) - st_sol%head_new(i)
        else
          delh_s(i) = st_hydr%surf_bott(i) - st_sol%head_new(i)
        end if
        over_sur(i) = DONE
        deri_s(i) = -tran_sur(i)*st_sol%rel_perm(i)*st_sol%surf_rati(i)
      else if (st_sol%head_new(i) >= st_hydr%surf_bott(i)) then
        if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
          delh_s(i) = st_sol%surf_head(i) - st_sol%head_new(i)
        else
          delh_s(i) = st_hydr%surf_bott(i) - st_sol%head_new(i)
        end if
        over_sur(i) = DONE
        deri_s(i) = -tran_sur(i)*st_sol%rel_perm(i)*st_sol%surf_rati(i)
      else if (st_sol%surf_head(i) > st_hydr%surf_bott(i)) then
        delh_s(i) = st_sol%surf_head(i) - st_hydr%surf_bott(i)
        over_sur(i) = DZERO
        deri_s(i) = DZERO
      else
        delh_s(i) = DZERO
        over_sur(i) = DONE
        deri_s(i) = DZERO
      end if
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do i = 1, ncals
        deri_ks_sur(i) = dkr_dpsi(i)*delh_s(i)*tran_sur(i)*st_sol%surf_rati(i)
        if (delh_s(i) < DZERO .and. st_sol%head_new(i) < st_hydr%surf_top(i) .and.&
            st_hydr%surf_reli(i) /= DZERO) then
          deri_ks_sur(i) = deri_ks_sur(i) + tran_sur(i)*st_sol%rel_perm(i)*delh_s(i)*&
                           st_hydr%surf_parm(i)*st_sol%surf_rati(i)/&
                           (st_sol%head_new(i)-st_hydr%surf_bott(i))
        end if
      end do
      !$omp end do
    end if

    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      dmat_sur(i) = deri_s(i) + deri_ks_sur(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_surfbound

  subroutine set_seabound(dkr_dpsi, st_sol, dmat_sea, deri_sea, deri_ks_sea, delh_sea, rel_sea,&
                          tran_sea)
  !*********************************************************************************************
  ! set_seabound -- Set sea boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_kr_cell
    ! -- inout
    real(DP), intent(in) :: dkr_dpsi(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_sea(:)
    real(DP), intent(out) :: deri_sea(:), deri_ks_sea(:), delh_sea(:), rel_sea(:)
    real(DP), intent(out) :: tran_sea(:)
    ! -- local
    integer(I4) :: i, j, c, s
    real(DP) :: relat
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)
    do i = 1, st_bcnd%seal_num
      deri_sea(i) = DZERO ; deri_ks_sea(i) = DZERO ; delh_sea(i) = DZERO
      rel_sea(i) = DZERO ; tran_sea(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i, c, s, relat)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
    !$acc   private(c, s, relat)
    do i = 1, st_bcnd%seal_num
      c = st_bcnd%seal2calc(i) ; s = st_bcnd%seal2seal(i)
      delh_sea(i) = st_forc%read_seal(s) - st_sol%head_new(c)
      if (delh_sea(i) > DZERO) then
        ! -- Relative permeability of the cell at the sea head (kr_cell)
          call calc_kr_cell(c, st_forc%read_seal(s)-st_hydr%krpos_seal(i), relat)
      else
        relat = st_sol%rel_perm(c)
      end if
      rel_sea(i) = relat*st_hydr%hydf_seal(i)
      deri_sea(i) = -rel_sea(i)*st_hydr%abyd_seal(i)
    end do
    !$omp end do

    if (st_time%form_switch == 1) then
      !$omp do private(i, c)
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
      !$acc   private(c)
      do i = 1, st_bcnd%seal_num
        c = st_bcnd%seal2calc(i)
        if (delh_sea(i) <= DZERO) then
          deri_ks_sea(i) = dkr_dpsi(c)*st_hydr%hydf_seal(i)*delh_sea(i)*st_hydr%abyd_seal(i)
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
        dmat_sea(c) = dmat_sea(c) + deri_sea(j) + deri_ks_sea(j)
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
    use calc_function, only: calc_well_head, calc_well_cond
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_wel(:), lumat_wel(:)
    ! -- local
    integer(I4) :: i, j, k, n, m, ind, sta_wind, end_wind, down_cell
    real(DP) :: cond_sum, head_ref, head_mean, cond, dcond, head_bott, delh, rati, diag
    logical :: bott_flag, dry_flag
    !-------------------------------------------------------------------------------------------
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%well_num > 0) default(present)&
    !$acc   private(j, k, n, m, ind, sta_wind, end_wind, down_cell, cond_sum, head_ref,&
    !$acc   head_mean, cond, dcond, head_bott, delh, rati, diag, bott_flag, dry_flag)
    do i = 1, st_bcnd%well_num
      sta_wind = st_bcnd%well_index(i-1) + 1 ; end_wind = st_bcnd%well_index(i)
      ! -- Calculate well head (well_head)
        call calc_well_head(i, st_sol%head_new, cond_sum, head_ref, head_mean, bott_flag)
      !$acc loop seq
      do k = sta_wind, end_wind
        st_hydr%well_rati(k) = DZERO ; st_hydr%deri_well(k) = DZERO
        if (cond_sum > DZERO) then
          j = st_bcnd%well_conn(k)
          call calc_well_cond(i, k, st_sol%head_new(j), cond, dcond)
          head_bott = st_sol%head_new(j) - st_forc%well_bott(i)
          dry_flag = st_schm%well_bott_type == 1 .and. head_bott <= DZERO
          if (dry_flag) then
            head_bott = DZERO
          end if
          if (bott_flag) then
            rati = DZERO ; delh = -head_bott
          else
            rati = cond/cond_sum
            delh = st_forc%read_well(i)/cond_sum + (head_mean-(head_bott-head_ref))
          end if
          dcond = dcond*delh
          if (st_time%form_switch /= 1 .or. delh >= DZERO) then
            dcond = DZERO
          end if
          if (dry_flag) then
            cond = DZERO
          end if
          diag = (dcond-cond)*(DONE-rati)
          if (.not. bott_flag .and. (.not. dry_flag .or. st_time%form_switch == 1)) then
            st_hydr%well_rati(k) = rati
          end if
          if (.not. bott_flag) then
            st_hydr%deri_well(k) = cond - dcond
          end if
          !$acc atomic update
          dmat_wel(j) = dmat_wel(j) + diag
        end if
      end do
      ! put the adjacent layers in the matrix and the others together on the diagonal
      !$acc loop seq
      do k = sta_wind, end_wind
        j = st_bcnd%well_conn(k) ; down_cell = st_geom%cell_down(j) ; diag = DZERO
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
          else if (n /= k) then
            diag = diag + st_hydr%well_rati(k)*st_hydr%deri_well(n)
          end if
        end do
        !$acc atomic update
        dmat_wel(j) = dmat_wel(j) + diag
      end do
    end do

  end subroutine set_wellbound

  subroutine set_rechbound(offind, offrow, st_sol, dmat_rec, lumat_rec)
  !*********************************************************************************************
  ! set_rechbound -- Set recharge boundary to dmat
  !*********************************************************************************************
    ! -- modules
    use calc_function, only: calc_rech_fact, calc_rech_rej
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(sol_set), intent(in) :: st_sol
    real(DP), intent(inout) :: dmat_rec(:), lumat_rec(:)
    ! -- local
    integer(I4) :: i, s, c, k, j, up_cell
    real(DP) :: rech_fact, drech_fact, rech_val, sum_rfra, dist_rech, rest_rech
    real(DP) :: up_dist, up_drech
    logical :: rej_flag
    !-------------------------------------------------------------------------------------------
    rej_flag = st_schm%rech_hort_type == 2 .or. st_schm%rech_dunn_type == 2 .or.&
               st_schm%rech_geog_type == 2
    !$omp parallel do private(i, s, c, k, j, up_cell, rech_fact, drech_fact, rech_val)&
    !$omp&            private(sum_rfra, dist_rech, rest_rech, up_dist, up_drech)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rech_num > 0) default(present)&
    !$acc   private(s, c, k, j, up_cell, rech_fact, drech_fact, rech_val, sum_rfra, dist_rech,&
    !$acc   rest_rech, up_dist, up_drech)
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
        call calc_rech_rej(i, s, st_sol%head_new(s), rech_val, dqval=drech_fact)
        dmat_rec(s) = drech_fact
      end if
    end do
    !$omp end parallel do

  end subroutine set_rechbound

end module make_linearsystem

module calc_function
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: BLOCKLEN, SZERO, DZERO, DHALF, DONE
  use types_module, only: matrix_set, sol_set
  use utility_module, only: sum_block, add_sum_block, gpu_now, gpu_run
  use initial_module, only: st_sim, st_schm
  use make_cell, only: st_geom
  use set_cell, only: ncalc, ncals
  use set_condition, only: st_hydr, st_bcnd
  use prep_calculation, only: st_time
  use assign_boundary, only: st_forc
  use calc_parameter, only: calc_srat_rperm
#ifdef MPI_MSG
  use utility_module, only: st_mpi
  use mpi_solve, only: senrec_rvectv
#endif

  implicit none
  private
  public :: allocate_calfun, enter_gpu_calfun, calc_func, calc_mass
  public :: set_surfw_head, func_rechterm, func_wellterm, func_surfterm, func_riveterm
  public :: func_laketerm, func_sealterm, calc_rech_fact, calc_rech_rej, calc_hort_fcap
  public :: calc_rech_geog, calc_well_head, calc_well_lack, calc_well_cond
  public :: add_wet_column, calc_wet_ground, calc_wet_head, calc_column_wrat, calc_topcell_wrat
  ! -- local
  real(DP), allocatable :: stof(:), conf(:), welf(:), seaf(:)
  real(DP), allocatable :: funcvs(:)
  real(DP), allocatable :: recf(:), surf(:), rivf(:), lakf(:)
  real(DP), allocatable :: stor_work(:)
  real(DP), allocatable :: conn_flow(:)
  real(DP), allocatable :: scal_work(:)
  real(DP), allocatable, public :: delh_s(:)
  real(DP), allocatable :: elev_rati(:)
  real(DP), allocatable :: surf_work(:)
  real(DP), allocatable :: delh_r(:), delh_l(:), seal_flow(:)

  contains

  subroutine allocate_calfun()
  !*********************************************************************************************
  ! allocate_calfun -- Allocate for calculate function value
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    !-------------------------------------------------------------------------------------------
    allocate(stof(ncalc), conf(ncalc), welf(ncalc), seaf(ncalc))
    allocate(funcvs(ncalc))
    allocate(recf(ncalc), surf(st_bcnd%surf_num), rivf(ncalc), lakf(ncalc))
    allocate(stor_work(ncalc))
    allocate(conn_flow(ncalc))
    allocate(scal_work(ncalc))
    allocate(delh_s(st_bcnd%surf_num), elev_rati(ncals))
    allocate(surf_work(ncals))
    allocate(delh_r(st_bcnd%rive_num), delh_l(st_bcnd%lake_num), seal_flow(st_bcnd%seal_num))

    if (st_schm%rech_geog_type /= 0) then
      ! -- Set head lost in the top cells (topcell_loss)
        call set_topcell_loss()
    end if
    if (st_schm%geog_flow_type == 1) then
      ! -- Set cells of each column for the wet ground (wet_cell)
        call set_wet_cell()
    end if

  end subroutine allocate_calfun

  subroutine set_topcell_loss()
  !*********************************************************************************************
  ! set_topcell_loss -- Set share of the head difference to the cell below lost in the top cell
  !*********************************************************************************************
    ! -- modules
    use set_cell, only: check_col_part
    ! -- inout

    ! -- local
    integer(I4) :: i, n
    real(DP) :: top_loss, next_loss, half_dis
    !-------------------------------------------------------------------------------------------
    ! -- Check the column partition (col_part)
      call check_col_part()

    allocate(st_hydr%loss_rati(ncals))
    !$omp parallel do private(i, n, top_loss, next_loss, half_dis)
    do i = 1, ncals
      st_hydr%loss_rati(i) = DZERO ; n = st_geom%cell_down(i)
      if (n > 0) then
        half_dis = st_geom%cell_cent(i) - st_geom%cell_bot(i)
        top_loss = half_dis*real(st_hydr%read_hydz(n), DP)
        next_loss = (st_geom%cell_top(n)-st_geom%cell_cent(n))*real(st_hydr%read_hydz(i), DP)
        if (top_loss+next_loss > DZERO) then
          st_hydr%loss_rati(i) = top_loss/(top_loss+next_loss)
        end if
        ! the head stands at the cell top where the relative permeability is taken
        if (st_schm%krpos_type /= 1) then
          st_hydr%loss_rati(i) = st_hydr%loss_rati(i)*&
                                 (st_geom%cell_top(i)-st_geom%cell_bot(i))/half_dis
          ! the head at the cell bottom stays between the two heads
          st_hydr%loss_rati(i) = min(st_hydr%loss_rati(i), DONE)
        end if
      end if
    end do
    !$omp end parallel do

  end subroutine set_topcell_loss

  subroutine set_wet_cell()
  !*********************************************************************************************
  ! set_wet_cell -- Set next cells in the column and wet ground between the cell faces
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: gmap_get
    use initial_module, only: st_grid
    use set_cell, only: st_conn, get_cals_grid
    ! -- inout

    ! -- local
    integer(I4) :: i, k, c, n, nijk, i_num, j_num, up_cell
    real(DP) :: up_level, bott_level, bott_rati
    !-------------------------------------------------------------------------------------------
    allocate(st_geom%cell_next(ncalc), st_geom%cell_prev(ncalc))
    allocate(st_hydr%wet_bott_rati(ncalc), st_hydr%wet_cell_head(ncalc))
    allocate(st_hydr%bott_loss(ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      st_geom%cell_next(i) = 0 ; st_geom%cell_prev(i) = 0
      st_hydr%wet_bott_rati(i) = DZERO ; st_hydr%wet_cell_head(i) = DZERO
      st_hydr%bott_loss(i) = DZERO ; n = st_geom%cell_down(i)
      ! head lost down to the cell bottom by the water that the cell below lets through
      if (n > 0 .and. st_hydr%read_hydz(i) > SZERO) then
        st_hydr%bott_loss(i) = (st_geom%cell_cent(i)-st_geom%cell_bot(i))*&
                               real(st_hydr%read_hydz(n), DP)/real(st_hydr%read_hydz(i), DP)
      end if
    end do
    !$omp end do

    !$omp do private(i, k, c, nijk, i_num, j_num, up_cell, up_level, bott_level, bott_rati)
    do i = 1, ncals
      call get_cals_grid(i, i_num, j_num)
      up_cell = i
      do k = 2, st_grid%nz
        nijk = (st_grid%nx*st_grid%ny)*(k-1) + st_grid%nx*(j_num-1) + i_num
        c = gmap_get(st_conn%glo2loc_map, nijk)
        if (c /= 0 .and. c <= ncalc) then
          st_geom%cell_next(up_cell) = c ; st_geom%cell_prev(c) = up_cell ; up_cell = c
        end if
      end do

      ! the lowest cell takes all the ground below its top
      c = i ; up_cell = 0 ; up_level = DZERO
      do while (c > 0)
        bott_rati = DZERO ; bott_level = st_hydr%surf_bott(i)
        if (st_geom%cell_next(c) > 0) then
          bott_level = st_geom%cell_bot(c)
        end if
        if (bott_level > st_hydr%surf_bott(i)) then
          ! -- Calculate wet part of the ground (wet_rati)
            call calc_wet_rati(i, bott_level, bott_rati)
        end if
        if (up_cell > 0) then
          ! -- Calculate head over the wet ground (wet_head)
            call calc_wet_head(i, bott_level, up_level, bott_rati, st_hydr%wet_cell_head(c))
        end if
        st_hydr%wet_bott_rati(c) = bott_rati
        up_cell = c ; up_level = bott_level ; c = st_geom%cell_next(c)
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine set_wet_cell

  subroutine enter_gpu_calfun()
  !*********************************************************************************************
  ! enter_gpu_calfun -- Enter work arrays for calculate function on the GPU
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    !$acc enter data create(stof, conf, welf, seaf, funcvs, recf, surf, rivf, lakf, stor_work,&
    !$acc   conn_flow, scal_work, delh_s, elev_rati, surf_work, delh_r, delh_l, seal_flow)&
    !$acc   if(gpu_run)

  end subroutine enter_gpu_calfun

  subroutine calc_func(stold, surfh, stmat, stnew, infx, snew, rperm, surfr, funcv, fscal, qext)
  !*********************************************************************************************
  ! calc_func -- Calculate function value
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: stold(:), surfh(:)
    type(matrix_set), intent(in) :: stmat
    real(DP), intent(inout) :: stnew(:), infx(:), snew(:), rperm(:), surfr(:)
    real(DP), intent(out) :: funcv(:)
    real(DP), intent(out), optional :: fscal(:), qext
    ! -- local
    integer(I4) :: i, s, b, block_num
    real(DP) :: qext_sum
    logical :: scal_need
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      stof(i) = DZERO ; conf(i) = DZERO ; welf(i) = DZERO ; seaf(i) = DZERO
      funcvs(i) = DZERO ; funcv(i) = DZERO ; rivf(i) = DZERO ; lakf(i) = DZERO ; recf(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncals
      surf(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    ! -- Calculate saturation and relative permeability (srat_rperm)
      call calc_srat_rperm(ncalc, infx, snew, rperm, stnew)

    if (st_sim%sim_type >= 0) then
      ! -- Function storage change (stochn)
        call func_stochn(stnew, stold, stof)
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(infx)
        call senrec_rvectv(rperm)
    end if
#endif

    scal_need = present(fscal)
    ! -- Function connect flow from adjacent cells (connflow)
      call func_connflow(stmat%crs_index(1)%offind, stmat%crs_index(1)%offrow, infx, rperm,&
                         scal_need, conf)

    ! -- Function recharge term (rechterm)
      call func_rechterm(infx, recf)

    ! -- Function well term (wellterm)
      call func_wellterm(infx, welf)

    if (st_sim%sim_type == -1) then
      ! -- Set surface water level from the current head (surfw_head)
        call set_surfw_head(infx, surf_work)
      ! -- Function surface term (surfterm)
        call func_surfterm(infx, surf_work, rperm, surf, surfr)
    else
      ! -- Function surface term (surfterm)
        call func_surfterm(infx, surfh, rperm, surf, surfr)
    end if

    ! -- Function river term (riveterm)
      call func_riveterm(infx, rperm, rivf)

    ! -- Function lake term (laketerm)
      call func_laketerm(infx, rperm, lakf)

    ! -- Function sea level term (sealterm)
      call func_sealterm(infx, rperm, seaf)

    !$omp parallel do private(s)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do s = 1, ncals
      funcvs(s) = recf(s) + surf(s) + rivf(s) + lakf(s)
    end do
    !$omp end parallel do
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
    do i = ncals+1, ncalc
      funcvs(i) = rivf(i) + lakf(i)
    end do
    !$omp end parallel do
    if (st_schm%rech_root_type /= 0) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
      do i = ncals+1, ncalc
        funcvs(i) = funcvs(i) + recf(i)
      end do
      !$omp end parallel do
    end if

    if (st_schm%geog_flow_type == 1) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
      do i = ncals+1, ncalc
        funcvs(i) = funcvs(i) + surf(i)
      end do
      !$omp end parallel do
    end if

    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      funcv(i) = funcvs(i) + stof(i) + conf(i) + welf(i) + seaf(i)
    end do
    !$omp end parallel do

    if (present(fscal)) then
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        scal_work(i) = scal_work(i) + abs(stof(i)) + abs(welf(i)) + abs(seaf(i))
      end do
      !$omp end parallel do
      !$omp parallel do private(s)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do s = 1, ncals
        scal_work(s) = scal_work(s) + abs(recf(s)) + abs(surf(s)) + abs(rivf(s)) + abs(lakf(s))
      end do
      !$omp end parallel do
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
      do i = ncals+1, ncalc
        scal_work(i) = scal_work(i) + abs(rivf(i)) + abs(lakf(i))
      end do
      !$omp end parallel do
      if (st_schm%rech_root_type /= 0) then
        !$omp parallel do private(i)
        !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
        do i = ncals+1, ncalc
          scal_work(i) = scal_work(i) + abs(recf(i))
        end do
        !$omp end parallel do
      end if
      if (st_schm%geog_flow_type == 1) then
        !$omp parallel do private(i)
        !$acc parallel loop gang vector if(gpu_now .and. ncalc > ncals) default(present)
        do i = ncals+1, ncalc
          scal_work(i) = scal_work(i) + abs(surf(i))
        end do
        !$omp end parallel do
      end if
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        fscal(i) = scal_work(i)
      end do
      !$omp end parallel do
    end if

    if (present(qext)) then
      block_num = (ncalc-1)/BLOCKLEN + 1
      !$omp parallel do private(b, i, qext_sum)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(qext_sum)
      do b = 1, block_num
        qext_sum = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:qext_sum)
#endif
        do i = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, ncalc)
          qext_sum = qext_sum + abs(funcvs(i)) + abs(welf(i)) + abs(seaf(i))
        end do
        sum_block(b,1) = qext_sum
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      qext = add_sum_block(block_num, 1)
    end if

  end subroutine calc_func

  subroutine calc_mass(sfla, stmat, stom, conm, seam, welm, recm, surm, rivm, lakm, st_sol)
  !*********************************************************************************************
  ! calc_mass -- Calculate function value for massbalance
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    integer(I4), intent(in) :: sfla
    type(matrix_set), intent(in) :: stmat
    real(DP), intent(inout) :: stom(:), conm(:), seam(:), welm(:)
    real(DP), intent(inout) :: recm(:), surm(:), rivm(:), lakm(:)
    type(sol_set), intent(inout) :: st_sol
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    ! -- Calculate saturation and relative permeability (srat_rperm)
      call calc_srat_rperm(ncalc, st_sol%head_new, st_sol%srat_new, st_sol%rel_perm, stor_work)

    if (st_sim%sim_type >= 0) then
      ! -- Function storage change (stochn)
        call func_stochn(stor_work, st_sol%stor_old, stom)
    end if
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(st_sol%head_new)
        call senrec_rvectv(st_sol%rel_perm)
    end if
#endif

    ! -- Function connect flow from adjacent cells (connflow)
      call func_connflow(stmat%crs_index(1)%offind, stmat%crs_index(1)%offrow,&
                         st_sol%head_new, st_sol%rel_perm, .false., conm)

    ! -- Function recharge term (rechterm)
      call func_rechterm(st_sol%head_new, recm)

    ! -- Function well term (wellterm)
      call func_wellterm(st_sol%head_new, welm)

    if (sfla == 0) then
      ! -- Function surface term (surfterm)
        call func_surfterm(st_sol%head_new, st_sol%surf_old, st_sol%rel_perm, surm,&
                           st_sol%surf_rati)
    end if

    ! -- Function river term (riveterm)
      call func_riveterm(st_sol%head_new, st_sol%rel_perm, rivm)

    ! -- Function lake term (laketerm)
      call func_laketerm(st_sol%head_new, st_sol%rel_perm, lakm)

    ! -- Function sea level term (sealterm)
      call func_sealterm(st_sol%head_new, st_sol%rel_perm, seam)

    if (st_sim%sim_type >= 0) then
      !$omp parallel
      !$omp do private(i)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do i = 1, ncalc
        stom(i) = stom(i)*st_time%delt ; conm(i) = conm(i)*st_time%delt
        seam(i) = seam(i)*st_time%delt ; welm(i) = welm(i)*st_time%delt
        rivm(i) = rivm(i)*st_time%delt ; lakm(i) = lakm(i)*st_time%delt
        recm(i) = recm(i)*st_time%delt ; surm(i) = surm(i)*st_time%delt
      end do
      !$omp end do
      !$omp end parallel
    end if


  end subroutine calc_mass

  subroutine func_stochn(stnew, stold, stofunc)
  !*********************************************************************************************
  ! func_stochn -- Function storage change
  !*********************************************************************************************
    ! -- modules
    use make_cell, only: st_geom
    ! -- inout
    real(DP), intent(in) :: stnew(:), stold(:)
    real(DP), intent(out) :: stofunc(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      stofunc(i) = -(stnew(i)-stold(i))*st_time%delt_inv*st_geom%cell_vol(i)
    end do
    !$omp end parallel do

  end subroutine func_stochn

  subroutine func_connflow(offind, offrow, infconn, rperm, wscal, confunc)
  !*********************************************************************************************
  ! func_connflow -- Function connect flow from adjacent cells
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_hyd_upwind
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: infconn(:), rperm(:)
    logical, intent(in) :: wscal
    real(DP), intent(out) :: confunc(:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: sta_ind, end_ind, ind
    real(DP) :: relat, delhead, relp1, relp2, conn_val
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      conn_flow(i) = DZERO
      if (wscal) then
        scal_work(i) = DZERO
      end if
    end do
    !$omp end do

    !$omp do private(i, j, k, sta_ind, end_ind, ind, delhead, relp1, relp2, relat, conn_val)
    !$acc parallel loop gang vector if(gpu_now .and. offind(ncalc) > 0) default(present)&
    !$acc   private(j, k, sta_ind, end_ind, ind, delhead, relp1, relp2, relat, conn_val)
    do i = 1, ncalc
      sta_ind = offind(i-1) ; end_ind = offind(i)
      do k = 1, end_ind-sta_ind
        ind = sta_ind + k ; j = offrow(ind)
        delhead = infconn(j) - infconn(i)
        relp1 = rperm(i) ; relp2 = rperm(j)

        ! -- Calculate hydradulic conductivity by upwind (hyd_upwind)
          call calc_hyd_upwind(-delhead, relp1, relp2, relat)

        conn_val = st_hydr%hydf_conn(ind)*relat*st_hydr%abyd_conn(ind)*delhead
        conn_flow(i) = conn_flow(i) + conn_val
        if (wscal) then
          scal_work(i) = scal_work(i) + abs(conn_val)
        end if
      end do
    end do
    !$omp end do

    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      confunc(i) = conn_flow(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_connflow

  subroutine set_surfw_head(inh, outs)
  !*********************************************************************************************
  ! set_surfw_head -- Set surface water level from the current head
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: inh(:)
    real(DP), intent(out) :: outs(:)
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    select case (st_schm%surfw_type)
    case (0)
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do i = 1, ncals
        outs(i) = inh(i)
      end do
      !$omp end parallel do
    case (1)
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do i = 1, ncals
        outs(i) = min(inh(i), st_geom%surf_elev(i))
      end do
      !$omp end parallel do
    case (2)
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do i = 1, ncals
        outs(i) = st_geom%surf_elev(i)
      end do
      !$omp end parallel do
    case (3)
      !$omp parallel do private(i)
      !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
      do i = 1, ncals
        outs(i) = st_hydr%surf_bott(i)
      end do
      !$omp end parallel do
    end select

  end subroutine set_surfw_head

  subroutine func_rechterm(infrech, recfunc)
  !*********************************************************************************************
  ! func_rechterm -- Function recharge term
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: infrech(:)
    real(DP), intent(inout) :: recfunc(:)
    ! -- local
    integer(I4) :: i, s, c, k
    real(DP) :: rech_fact, sum_rfra, dist_rech, rest_rech
    logical :: rej_flag
    !-------------------------------------------------------------------------------------------
    rej_flag = st_schm%rech_hort_type /= 0 .or. st_schm%rech_dunn_type /= 0 .or.&
               st_schm%rech_geog_type /= 0
    !$omp parallel do private(i, s, c, k, rech_fact, sum_rfra, dist_rech, rest_rech)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rech_num > 0) default(present)&
    !$acc   private(s, c, k, rech_fact, sum_rfra, dist_rech, rest_rech)
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i)
      if (st_schm%rech_root_type /= 0 .and. st_forc%calc_rech(i) < DZERO) then
        c = s ; sum_rfra = DZERO
        do k = 1, st_bcnd%root_num(s)
          sum_rfra = sum_rfra + st_hydr%read_rfra(c) ; c = st_geom%cell_down(c)
        end do
        c = s ; rest_rech = DZERO
        do k = 1, st_bcnd%root_num(s)
          if (st_schm%rech_root_type == 2) then
            dist_rech = merge(DONE, rest_rech, k == 1)
          else
            dist_rech = st_hydr%read_rfra(c)/sum_rfra + rest_rech
          end if
          rech_fact = DONE
          if (st_schm%rech_dreg_type == 1) then
            call calc_rech_fact(infrech(c)-st_geom%cell_top(c), st_schm%rech_dreg_hmin,&
                                st_schm%rech_dreg_hwid, rech_fact)
          end if
          recfunc(c) = st_forc%calc_rech(i)*dist_rech*rech_fact
          if (st_schm%rech_root_type /= 1) then
            rest_rech = dist_rech*(DONE-rech_fact)
          end if
          c = st_geom%cell_down(c)
        end do
      else if (st_schm%rech_dreg_type == 1 .and. st_forc%calc_rech(i) < DZERO) then
        call calc_rech_fact(infrech(s)-st_geom%cell_top(s), st_schm%rech_dreg_hmin,&
                            st_schm%rech_dreg_hwid, rech_fact)
        recfunc(s) = st_forc%calc_rech(i)*rech_fact
      else if (rej_flag .and. st_forc%calc_rech(i) > DZERO) then
        call calc_rech_rej(i, s, infrech, recfunc(s))
      else
        recfunc(s) = st_forc%calc_rech(i)
      end if
    end do
    !$omp end parallel do

  end subroutine func_rechterm

  subroutine calc_rech_fact(phead, hmin, hwid, rfact, drfact)
  !*********************************************************************************************
  ! calc_rech_fact -- Calculate recharge downregulation factor
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    real(DP), intent(in) :: phead, hmin, hwid
    real(DP), intent(out) :: rfact
    real(DP), intent(out), optional :: drfact
    ! -- local
    real(DP) :: norm_head
    !-------------------------------------------------------------------------------------------
    norm_head = min(max((phead-hmin)/hwid, DZERO), DONE)
    rfact = DONE - (DONE-norm_head**2)**2
    if (present(drfact)) then
      drfact = 4.00_DP*norm_head*(DONE-norm_head**2)/hwid
    end if

  end subroutine calc_rech_fact

  subroutine calc_rech_rej(rnum, snum, head_val, qval, gval, sval, dqval, dqnext, dryval)
  !*********************************************************************************************
  ! calc_rech_rej -- Calculate positive recharge left after horton and dunne rejection
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: rnum, snum
    real(DP), intent(in) :: head_val(:)
    real(DP), intent(out) :: qval
    real(DP), intent(out), optional :: gval, sval, dqval, dqnext, dryval
    ! -- local
    real(DP) :: rech_val, dunn_fact, ddunn_fact, fcap, dfcap, smin_val, dsmin, dsmin_next
    real(DP) :: geog_fact, dgeog_fact, dgeog_next
    !-------------------------------------------------------------------------------------------
    rech_val = st_forc%calc_rech(rnum) ; dunn_fact = DONE ; ddunn_fact = DZERO
    geog_fact = DONE ; dgeog_fact = DZERO ; dgeog_next = DZERO
    if (st_schm%rech_geog_type /= 0) then
      call calc_rech_geog(snum, head_val, geog_fact, dgeog_fact, dgeog_next)
    end if
    if (st_schm%rech_dunn_type == 1) then
      dunn_fact = st_forc%dunn_rati(rnum)
    else if (st_schm%rech_dunn_type == 2) then
      call calc_rech_fact(st_geom%cell_top(snum)-head_val(snum), DZERO, st_schm%rech_dunn_hwid,&
                          dunn_fact, ddunn_fact)
      ddunn_fact = -ddunn_fact
    end if

    smin_val = rech_val ; dsmin = DZERO
    if (rech_val > DZERO .and. st_schm%rech_hort_type /= 0) then
      if (st_schm%rech_hort_type == 1) then
        fcap = st_forc%hort_fcap(rnum) ; dfcap = DZERO
      else
        call calc_hort_fcap(snum, head_val(snum), fcap, dfcap)
      end if
      call calc_rech_smin(rech_val, fcap, smin_val, dsmin)
      dsmin = dsmin*dfcap
    end if
    dsmin = geog_fact*dsmin + smin_val*dgeog_fact ; dsmin_next = smin_val*dgeog_next
    if (present(dryval)) then
      dryval = dunn_fact*smin_val
    end if
    smin_val = smin_val*geog_fact

    qval = dunn_fact*smin_val
    if (present(gval)) then
      gval = dunn_fact
    end if
    if (present(sval)) then
      sval = smin_val
    end if
    if (present(dqval)) then
      dqval = ddunn_fact*smin_val + dunn_fact*dsmin
    end if
    if (present(dqnext)) then
      dqnext = dunn_fact*dsmin_next
    end if

  end subroutine calc_rech_rej

  subroutine calc_rech_geog(cnum, ghead, area_rati, darea_rati, darea_next)
  !*********************************************************************************************
  ! calc_rech_geog -- Calculate part of the land surface where recharge can enter
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    real(DP), intent(in) :: ghead(:)
    real(DP), intent(out) :: area_rati
    real(DP), intent(out), optional :: darea_rati, darea_next
    ! -- local
    real(DP), parameter :: NORM_MIN = 1.00E-02_DP
    real(DP) :: water_dep, norm_elev, drati, drati_next
    !-------------------------------------------------------------------------------------------
    area_rati = DONE ; drati = DZERO ; drati_next = DZERO
    water_dep = ghead(cnum) - st_hydr%surf_bott(cnum)
    if (st_schm%geog_flow_type == 1) then
      ! -- Calculate wet part of the ground of a column (column_wrat)
        call calc_column_wrat(cnum, ghead, st_schm%rech_geog_hwid, area_rati, drati, drati_next)
      area_rati = DONE - area_rati ; drati = -drati ; drati_next = -drati_next
    else if (st_hydr%surf_reli(cnum) /= DZERO .and. st_geom%cell_down(cnum) > 0) then
      ! -- Calculate wet part of the ground beside the top cell (topcell_wrat)
        call calc_topcell_wrat(cnum, ghead, st_schm%rech_geog_hwid, area_rati, drati,&
                               drati_next)
      area_rati = DONE - area_rati ; drati = -drati ; drati_next = -drati_next
    else if (st_hydr%surf_reli(cnum) /= DZERO .and. water_dep >= DZERO) then
      if (water_dep < st_hydr%surf_reli(cnum)) then
        norm_elev = water_dep/st_hydr%surf_reli(cnum)
        area_rati = DONE - norm_elev**st_hydr%surf_parm(cnum)
        drati = -st_hydr%surf_parm(cnum)*max(norm_elev, NORM_MIN)**&
                (st_hydr%surf_parm(cnum)-DONE)/st_hydr%surf_reli(cnum)
      else
        area_rati = DZERO
      end if
    end if
    if (present(darea_rati)) then
      darea_rati = drati
    end if
    if (present(darea_next)) then
      darea_next = drati_next
    end if

  end subroutine calc_rech_geog

  subroutine calc_rech_smin(rval, fval, sval, dsval)
  !*********************************************************************************************
  ! calc_rech_smin -- Calculate smoothed minimum of recharge and infiltration capacity
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    real(DP), intent(in) :: rval, fval
    real(DP), intent(out) :: sval
    real(DP), intent(out), optional :: dsval
    ! -- local
    real(DP) :: rwid, rati, dsmin
    !-------------------------------------------------------------------------------------------
    rwid = st_schm%rech_hort_rwid ; rati = fval/rval
    if (rati <= DONE-rwid) then
      sval = fval ; dsmin = DONE
    else if (rati >= DONE+rwid) then
      sval = rval ; dsmin = DZERO
    else
      sval = rval*(rati-(rati-DONE+rwid)**2/(4.00_DP*rwid))
      dsmin = DONE - (rati-DONE+rwid)/(2.00_DP*rwid)
    end if
    if (present(dsval)) then
      dsval = dsmin
    end if

  end subroutine calc_rech_smin

  subroutine calc_hort_fcap(snum, head, fcap, dfcap)
  !*********************************************************************************************
  ! calc_hort_fcap -- Calculate horton infiltration capacity
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: snum
    real(DP), intent(in) :: head
    real(DP), intent(out) :: fcap
    real(DP), intent(out), optional :: dfcap
    ! -- local
    real(DP), parameter :: FCAP_RFAC = 0.10_DP
    real(DP) :: ks_area, half_dis, rwid, grad_head, cap_fact, dcap_fact
    !-------------------------------------------------------------------------------------------
    ks_area = st_hydr%hydf_surf(snum)*st_hydr%rech_area(snum)
    cap_fact = DONE ; dcap_fact = DZERO
    if (st_schm%rech_hort_form == 0) then
      half_dis = st_geom%cell_top(snum) - st_geom%cell_cent(snum) ; rwid = FCAP_RFAC*half_dis
      grad_head = st_geom%surf_elev(snum) - head
      if (grad_head >= half_dis+rwid) then
        cap_fact = grad_head/half_dis ; dcap_fact = DONE/half_dis
      else if (grad_head > half_dis-rwid) then
        cap_fact = DONE + (grad_head-half_dis+rwid)**2/(4.00_DP*rwid*half_dis)
        dcap_fact = (grad_head-half_dis+rwid)/(2.00_DP*rwid*half_dis)
      end if
    end if
    fcap = ks_area*cap_fact
    if (present(dfcap)) then
      dfcap = -ks_area*dcap_fact
    end if

  end subroutine calc_hort_fcap

  subroutine func_wellterm(infwell, welfunc)
  !*********************************************************************************************
  ! func_wellterm -- Function well term
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: infwell(:)
    real(DP), intent(inout) :: welfunc(:)
    ! -- local
    integer(I4) :: i, j, k, wcon_top
    real(DP) :: well_resi, cond_sum, head_ref, head_mean, cond, head_bott, flow
    real(DP) :: lack, pump_rati
    logical :: bott_flag, lack_flag
    !-------------------------------------------------------------------------------------------
    if (st_schm%well_head_type == 1) then
      !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%well_num > 0) default(present)&
      !$acc   private(j, k)
      do i = 1, st_bcnd%well_num
        !$acc loop seq
        do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          j = st_bcnd%well_conn(k)
          welfunc(j) = st_forc%calc_well(j)
        end do
      end do
      return
    end if

    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%well_num > 0) default(present)&
    !$acc   private(j, k, wcon_top, well_resi, cond_sum, head_ref, head_mean, cond, head_bott,&
    !$acc   flow, lack, pump_rati, bott_flag, lack_flag)
    do i = 1, st_bcnd%well_num
      ! -- Calculate rate that a well lacks at the layer bottoms (well_lack)
        call calc_well_lack(i, infwell, lack, pump_rati, cond_sum, lack_flag)
      if (lack_flag) then
        !$acc loop seq
        do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          j = st_bcnd%well_conn(k)
          call calc_well_cond(i, k, infwell(j), cond)
          head_bott = infwell(j) - st_forc%well_bott(i)
          if (cond > DZERO) then
            flow = cond*(max(st_hydr%wcell_bott(k), DZERO)-head_bott) -&
                   lack*pump_rati*(cond/cond_sum)
            !$acc atomic update
            welfunc(j) = welfunc(j) + flow
          end if
        end do
        cycle
      end if
      ! -- Calculate well head (well_head)
        call calc_well_head(i, infwell, wcon_top, well_resi, cond_sum, head_ref, head_mean,&
                            bott_flag)
      if (cond_sum > DZERO .or. bott_flag) then
        !$acc loop seq
        do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          j = st_bcnd%well_conn(k)
          call calc_well_cond(i, k, infwell(j), cond)
          head_bott = infwell(j) - st_forc%well_bott(i)
          if (st_schm%well_bott_type == 1) then
            head_bott = max(head_bott, DZERO)
          end if
          if (k < wcon_top) then
            flow = cond*(st_hydr%wcell_bott(k)-head_bott)
          else if (bott_flag) then
            flow = -cond*head_bott
          else
            flow = well_resi*(cond/cond_sum) + cond*(head_mean-(head_bott-head_ref))
          end if
          !$acc atomic update
          welfunc(j) = welfunc(j) + flow
        end do
      end if
    end do

  end subroutine func_wellterm

  subroutine calc_well_head(wnum, inhead, top_wind, w_resi, c_sum, h_ref, h_mean, b_flag)
  !*********************************************************************************************
  ! calc_well_head -- Calculate well head above the well bottom
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: wnum
    real(DP), intent(in) :: inhead(:)
    integer(I4), intent(out) :: top_wind
    real(DP), intent(out) :: w_resi, c_sum, h_ref, h_mean
    logical, intent(out) :: b_flag
    ! -- local
    integer(I4) :: j, k, sta_wind, end_wind
    real(DP) :: cond, cond_top, head_bott
    !-------------------------------------------------------------------------------------------
    sta_wind = st_bcnd%well_index(wnum-1) + 1 ; end_wind = st_bcnd%well_index(wnum)
    top_wind = sta_wind ; w_resi = st_forc%read_well(wnum) ; b_flag = .false.
    do
      c_sum = DZERO ; cond_top = DZERO ; h_ref = DZERO ; h_mean = DZERO
      do k = top_wind, end_wind
        j = st_bcnd%well_conn(k)
        call calc_well_cond(wnum, k, inhead(j), cond)
        head_bott = inhead(j) - st_forc%well_bott(wnum)
        if (st_schm%well_bott_type == 1) then
          head_bott = max(head_bott, DZERO)
        end if
        if (k == top_wind) then
          h_ref = head_bott ; cond_top = cond
        end if
        c_sum = c_sum + cond ; h_mean = h_mean + cond*(head_bott-h_ref)
      end do
      if (c_sum <= DZERO) then
        exit
      end if
      h_mean = h_mean/c_sum
      if (top_wind == end_wind) then
        exit
      else if (h_ref + h_mean + w_resi/c_sum >= st_hydr%wcell_bott(top_wind)) then
        exit
      end if
      ! the well level is below the highest cell, which flows only down to its own bottom
      w_resi = w_resi + cond_top*(h_ref-st_hydr%wcell_bott(top_wind))
      top_wind = top_wind + 1
    end do
    if (c_sum > DZERO) then
      if (st_schm%well_bott_type == 1 .and. st_forc%read_well(wnum) < DZERO) then
        b_flag = h_ref + h_mean + w_resi/c_sum <= DZERO
      end if
    else if (end_wind >= sta_wind) then
      b_flag = st_forc%read_well(wnum) < DZERO
    end if

  end subroutine calc_well_head

  subroutine calc_well_lack(wnum, inhead, l_rate, p_rati, c_sum, l_flag, dp_rati)
  !*********************************************************************************************
  ! calc_well_lack -- Calculate rate that a well lacks when its level is at the layer bottoms
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: wnum
    real(DP), intent(in) :: inhead(:)
    real(DP), intent(out) :: l_rate, p_rati, c_sum
    logical, intent(out) :: l_flag
    real(DP), intent(out), optional :: dp_rati
    ! -- local
    integer(I4) :: j, k
    real(DP), parameter :: WET_FULL = 5.00E-02_DP
    real(DP) :: cond, cond_full, wet_rati
    !-------------------------------------------------------------------------------------------
    l_rate = DZERO ; p_rati = DZERO ; c_sum = DZERO ; l_flag = .false.
    if (present(dp_rati)) then
      dp_rati = DZERO
    end if
    if (st_schm%well_bott_type /= 2 .or. st_forc%read_well(wnum) >= DZERO) then
      return
    end if
    l_rate = -st_forc%read_well(wnum) ; cond_full = DZERO
    do k = st_bcnd%well_index(wnum-1)+1, st_bcnd%well_index(wnum)
      j = st_bcnd%well_conn(k)
      call calc_well_cond(wnum, k, inhead(j), cond)
      c_sum = c_sum + cond ; cond_full = cond_full + st_hydr%abyd_well(k)
      l_rate = l_rate - cond*(inhead(j)-st_forc%well_bott(wnum)-&
                              max(st_hydr%wcell_bott(k), DZERO))
    end do
    l_flag = l_rate > DZERO
    if (l_flag .and. c_sum > DZERO) then
      ! the lacking rate falls to zero while the last 5 % of the screens run dry
      wet_rati = min(c_sum/(WET_FULL*cond_full), DONE)
      p_rati = wet_rati*wet_rati*(3.0_DP-2.0_DP*wet_rati)
      if (present(dp_rati)) then
        dp_rati = 6.0_DP*wet_rati*(DONE-wet_rati)/(WET_FULL*cond_full)
      end if
    end if

  end subroutine calc_well_lack

  subroutine calc_well_cond(wnum, wind, head, cond, dcond)
  !*********************************************************************************************
  ! calc_well_cond -- Calculate well conductance from the wet part of the open interval
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: wnum, wind
    real(DP), intent(in) :: head
    real(DP), intent(out) :: cond
    real(DP), intent(out), optional :: dcond
    ! -- local
    real(DP), parameter :: WET_MIN = 1.00E-06_DP
    real(DP) :: thick, wet_rati, wet_low
    !-------------------------------------------------------------------------------------------
    thick = st_hydr%open_top(wind) - st_hydr%open_bott(wind)
    wet_rati = (head-st_hydr%open_bott(wind))/thick
    ! the lowest cell keeps a small part so that a dry well still has a place to flow
    wet_low = merge(WET_MIN, DZERO, wind == st_bcnd%well_index(wnum) .and.&
                    (st_schm%well_bott_type /= 2 .or. st_forc%read_well(wnum) >= DZERO))
    cond = st_hydr%abyd_well(wind)*min(max(wet_rati, wet_low), DONE)
    if (present(dcond)) then
      dcond = DZERO
      if (wet_rati > wet_low .and. wet_rati < DONE) then
        dcond = st_hydr%abyd_well(wind)/thick
      end if
    end if

  end subroutine calc_well_cond

  subroutine func_surfterm(infsurf, inshead, rperm, surfunc, surfr)
  !*********************************************************************************************
  ! func_surfterm -- Function surface term
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: infsurf(:), inshead(:), rperm(:)
    real(DP), intent(inout) :: surfunc(:), surfr(:)
    ! -- local
    integer(I4) :: i
    real(DP) :: drati, drati_next
    !-------------------------------------------------------------------------------------------
    if (st_schm%geog_flow_type == 1) then
      ! -- Function wet ground term (wetterm)
        call func_wetterm(infsurf, rperm, surfunc, surfr, delh_s)
      return
    end if

    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)
    do i = 1, ncals
      delh_s(i) = DZERO ; elev_rati(i) = DZERO ; surfr(i) = DONE
    end do
    !$omp end do

    !$omp do private(i, drati, drati_next)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)&
    !$acc   private(drati, drati_next)
    do i = 1, ncals
      if (infsurf(i) >= st_hydr%surf_top(i)) then
        if (inshead(i) > st_hydr%surf_bott(i)) then
          delh_s(i) = inshead(i) - infsurf(i)
        else
          delh_s(i) = st_hydr%surf_bott(i) - infsurf(i)
        end if
        surfr(i) = DONE
      else if (infsurf(i) >= st_hydr%surf_bott(i)) then
        if (inshead(i) > st_hydr%surf_bott(i)) then
          delh_s(i) = inshead(i) - infsurf(i)
        else
          delh_s(i) = st_hydr%surf_bott(i) - infsurf(i)
        end if
        if (st_hydr%surf_reli(i) /= DZERO) then
          elev_rati(i) = (infsurf(i)-st_hydr%surf_bott(i))/st_hydr%surf_reli(i)
          if (elev_rati(i) > DONE) then
            elev_rati(i) = DONE
          end if
          surfr(i) = elev_rati(i)**st_hydr%surf_parm(i)
        else
          surfr(i) = DONE
        end if
      else if (inshead(i) > st_hydr%surf_bott(i)) then
        delh_s(i) = inshead(i) - st_hydr%surf_bott(i)
        if (st_hydr%surf_reli(i) /= DZERO) then
          elev_rati(i) = (inshead(i)-st_hydr%surf_bott(i))/st_hydr%surf_reli(i)
          if (elev_rati(i) > DONE) then
            elev_rati(i) = DONE
          end if
          surfr(i) = elev_rati(i)**st_hydr%surf_parm(i)
        else
          surfr(i) = DONE
        end if
      else
        delh_s(i) = DZERO
      end if

      if (st_hydr%surf_reli(i) /= DZERO .and. st_geom%cell_down(i) > 0 .and.&
          infsurf(i) >= st_hydr%surf_bott(i) .and. delh_s(i) < DZERO) then
        ! -- Calculate wet part of the ground beside the top cell (topcell_wrat)
          call calc_topcell_wrat(i, infsurf, st_schm%rech_geog_hwid, surfr(i), drati,&
                                 drati_next)
      end if

      surfunc(i) = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)*delh_s(i)*rperm(i)*surfr(i)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_surfterm

  subroutine func_wetterm(infwet, wetperm, wetfunc, wetr, weth)
  !*********************************************************************************************
  ! func_wetterm -- Function wet ground term, the flow out of every cell of the columns
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: infwet(:), wetperm(:)
    real(DP), intent(inout) :: wetfunc(:), wetr(:), weth(:)
    ! -- local
    integer(I4) :: i, c, up_cell
    real(DP) :: cond, perm, wet_rati, wet_head, next_rati, next_head, dhead_next
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do i = 1, ncalc
      wetfunc(i) = DZERO ; wetr(i) = DZERO ; weth(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, c, up_cell, cond, perm, wet_rati, wet_head, next_rati, next_head)&
    !$omp&   private(dhead_next)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present)&
    !$acc   private(c, up_cell, cond, perm, wet_rati, wet_head, next_rati, next_head,&
    !$acc   dhead_next)
    do i = 1, ncals
      c = i ; up_cell = 0 ; cond = st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i)
      next_rati = DZERO ; next_head = DZERO
      do while (c > 0)
        wetr(c) = next_rati ; weth(c) = next_head
        ! -- Calculate wet ground beside a cell (wet_ground)
          call calc_wet_ground(i, c, up_cell, infwet, wet_rati, wet_head, next_rati, next_head,&
                               dhead_next)
        wetr(c) = wetr(c) + wet_rati ; weth(c) = weth(c) + wet_head
        perm = wetperm(c)
        ! the ground under the line of positive pressure is saturated
        if (up_cell == 0 .and. st_geom%cell_down(c) > 0) then
          perm = DONE
        end if
        wetfunc(c) = -cond*perm*weth(c) ; up_cell = c ; c = st_geom%cell_next(c)
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_wetterm

  subroutine add_wet_column(wetflow)
  !*********************************************************************************************
  ! add_wet_column -- Add flow out of the deeper cells to the top cell of each column
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(inout) :: wetflow(:)
    ! -- local
    integer(I4) :: i, c
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, c)
    !$acc parallel loop gang vector if(gpu_now .and. ncals > 0) default(present) private(c)
    do i = 1, ncals
      c = st_geom%cell_next(i)
      do while (c > 0)
        wetflow(i) = wetflow(i) + wetflow(c) ; c = st_geom%cell_next(c)
      end do
    end do
    !$omp end parallel do

  end subroutine add_wet_column

  subroutine calc_wet_ground(snum, cnum, unum, head, wrat, whead, nrat, nhead, dnext)
  !*********************************************************************************************
  ! calc_wet_ground -- Calculate wet ground beside a cell drained by the cell and the cell below
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: snum, cnum, unum
    real(DP), intent(in) :: head(:)
    real(DP), intent(out) :: wrat, whead, nrat, nhead, dnext
    ! -- local
    integer(I4) :: next_cell
    real(DP) :: cell_head, perch_level
    !-------------------------------------------------------------------------------------------
    wrat = DZERO ; whead = DZERO ; nrat = DZERO ; nhead = DZERO ; dnext = DZERO
    next_cell = st_geom%cell_down(cnum) ; cell_head = head(cnum)
    if (unum == 0 .and. next_cell > 0) then
      ! -- Calculate head of the seepage from the top cell (topcell_seep)
        call calc_topcell_seep(snum, cell_head, head(next_cell), whead, wrat, dnext)
    else if (next_cell == 0) then
      ! -- Calculate wet part of the ground between the faces (wet_cell)
        call calc_wet_cell(snum, cnum, unum, cell_head, wrat, whead)
    else
      ! the groundwater comes up from the cell below
      perch_level = cell_head - st_hydr%bott_loss(cnum) ; cell_head = head(next_cell)
      ! -- Calculate wet part of the ground between the faces (wet_cell)
        call calc_wet_cell(snum, cnum, unum, cell_head, nrat, nhead)
      if (perch_level > cell_head) then
        ! water held in the cell by a less permeable cell below
        ! -- Calculate wet part of the ground between the faces (wet_cell)
          call calc_wet_cell(snum, cnum, unum, perch_level, wrat, whead)
        whead = whead - nhead
        if (wrat > DZERO) then
          dnext = -nrat
        end if
      end if
    end if

  end subroutine calc_wet_ground

  subroutine calc_wet_cell(snum, cnum, unum, head, wrat, whead)
  !*********************************************************************************************
  ! calc_wet_cell -- Calculate wet part of the ground between the faces of a cell and its head
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: snum, cnum, unum
    real(DP), intent(in) :: head
    real(DP), intent(out) :: wrat, whead
    ! -- local
    real(DP) :: bott_level
    logical :: full_flag
    !-------------------------------------------------------------------------------------------
    wrat = DZERO ; whead = DZERO ; full_flag = .false.
    bott_level = st_hydr%surf_bott(snum)
    if (st_geom%cell_next(cnum) > 0) then
      bott_level = max(st_geom%cell_bot(cnum), bott_level)
    end if
    if (unum > 0) then
      full_flag = head >= st_geom%cell_bot(unum)
    end if
    if (head > bott_level .and. full_flag) then
      wrat = st_hydr%wet_bott_rati(unum) - st_hydr%wet_bott_rati(cnum)
      whead = st_hydr%wet_cell_head(cnum) + (head-st_geom%cell_bot(unum))*wrat
    else if (head > bott_level) then
      ! -- Calculate wet part of the ground (wrat)
        call calc_wet_rati(snum, head, wrat)
      ! -- Calculate head over the wet ground (whead)
        call calc_wet_head(snum, bott_level, head, st_hydr%wet_bott_rati(cnum), whead)
      wrat = wrat - st_hydr%wet_bott_rati(cnum)
    end if

  end subroutine calc_wet_cell

  subroutine calc_topcell_wrat(cell_num, head_val, width, top_wet, dtop_wet, dnext_wet)
  !*********************************************************************************************
  ! calc_topcell_wrat -- Calculate wet part of the ground beside the top cell over a head width
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cell_num
    real(DP), intent(in) :: head_val(:)
    real(DP), intent(in) :: width
    real(DP), intent(out) :: top_wet, dtop_wet, dnext_wet
    ! -- local
    integer(I4) :: n
    real(DP) :: half, high_seep, high_dseep, high_dnext, low_seep, low_dseep, low_dnext
    !-------------------------------------------------------------------------------------------
    n = st_geom%cell_down(cell_num) ; half = DHALF*width
    ! -- Calculate head of the seepage from the top cell (topcell_seep)
      call calc_topcell_seep(cell_num, head_val(cell_num)+half, head_val(n)+half, high_seep,&
                             high_dseep, high_dnext)
    top_wet = high_dseep + high_dnext ; dtop_wet = DZERO ; dnext_wet = DZERO
    if (width > DZERO .and. top_wet > DZERO) then
      ! -- Calculate head of the seepage from the top cell (topcell_seep)
        call calc_topcell_seep(cell_num, head_val(cell_num)-half, head_val(n)-half, low_seep,&
                               low_dseep, low_dnext)
      top_wet = (high_seep-low_seep)/width
      dtop_wet = (high_dseep-low_dseep)/width ; dnext_wet = (high_dnext-low_dnext)/width
    end if

  end subroutine calc_topcell_wrat

  subroutine calc_topcell_seep(top_num, top_head, next_head, seep_head, dseep, dseep_next)
  !*********************************************************************************************
  ! calc_topcell_seep -- Calculate head of the seepage from the top cell and its slopes
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: top_num
    real(DP), intent(in) :: top_head, next_head
    real(DP), intent(out) :: seep_head, dseep, dseep_next
    ! -- local
    integer(I4) :: n
    real(DP) :: surf_low, top_level, bott_level, next_level, loss, top_pres, bott_pres
    real(DP) :: next_pres, bott_weight, top_weight, next_weight, from_rati, to_rati, add_seep
    !-------------------------------------------------------------------------------------------
    n = st_geom%cell_down(top_num) ; surf_low = st_hydr%surf_bott(top_num)
    loss = st_hydr%loss_rati(top_num) ; bott_level = st_geom%cell_bot(top_num)
    if (st_schm%krpos_type == 1) then
      top_level = st_geom%cell_cent(top_num) ; next_level = st_geom%cell_cent(n)
    else
      top_level = st_geom%cell_top(top_num) ; next_level = bott_level
    end if
    top_pres = top_head - top_level
    bott_pres = top_head - loss*(top_head-next_head) - bott_level

    ! the ground below the level of the top head
    ! -- Calculate weights of the two pressures (wet_weight)
      call calc_wet_weight(top_num, bott_level, top_level, bott_pres, top_pres, bott_weight,&
                           top_weight)
    seep_head = bott_weight*bott_pres + top_weight*top_pres
    dseep = bott_weight*(DONE-loss) + top_weight ; dseep_next = bott_weight*loss

    ! the ground above it
    if (top_head > max(top_level, surf_low)) then
      from_rati = DZERO
      if (top_level > surf_low) then
        ! -- Calculate wet part of the ground (wet_rati)
          call calc_wet_rati(top_num, top_level, from_rati)
      end if
      ! -- Calculate wet part of the ground (wet_rati)
        call calc_wet_rati(top_num, top_head, to_rati)
      ! -- Calculate head over the wet ground (wet_head)
        call calc_wet_head(top_num, max(top_level, surf_low), top_head, from_rati, add_seep)
      seep_head = seep_head + add_seep ; dseep = dseep + to_rati - from_rati
    end if

    ! the top cell takes all the ground of the column
    if (st_schm%geog_flow_type == 0 .and. surf_low < bott_level) then
      if (next_level < bott_level) then
        next_pres = next_head - next_level
        ! -- Calculate weights of the two pressures (wet_weight)
          call calc_wet_weight(top_num, next_level, bott_level, next_pres, bott_pres,&
                               next_weight, bott_weight)
        seep_head = seep_head + next_weight*next_pres + bott_weight*bott_pres
        dseep = dseep + bott_weight*(DONE-loss)
        dseep_next = dseep_next + next_weight + bott_weight*loss
      end if
      next_level = min(next_level, next_head)
      if (next_level > surf_low) then
        ! -- Calculate wet part of the ground (wet_rati)
          call calc_wet_rati(top_num, next_level, to_rati)
        ! -- Calculate head over the wet ground (wet_head)
          call calc_wet_head(top_num, surf_low, next_level, DZERO, add_seep)
        seep_head = seep_head + add_seep + (next_head-next_level)*to_rati
        dseep_next = dseep_next + to_rati
      end if
    end if

  end subroutine calc_topcell_seep

  subroutine calc_wet_weight(cell_num, sta_level, end_level, sta_pres, end_pres, sta_weight,&
                             end_weight)
  !*********************************************************************************************
  ! calc_wet_weight -- Calculate weights of two pressures for wet ground between their levels
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cell_num
    real(DP), intent(in) :: sta_level, end_level, sta_pres, end_pres
    real(DP), intent(out) :: sta_weight, end_weight
    ! -- local
    real(DP) :: surf_low, thick, from_level, to_level, from_rati, to_rati, add_seep
    !-------------------------------------------------------------------------------------------
    sta_weight = DZERO ; end_weight = DZERO ; surf_low = st_hydr%surf_bott(cell_num)
    if (max(sta_pres, end_pres) > DZERO .and. end_level > surf_low) then
      thick = end_level - sta_level ; from_level = sta_level ; to_level = end_level
      if (sta_pres < DZERO) then
        from_level = sta_level - thick*sta_pres/(end_pres-sta_pres)
      else if (end_pres < DZERO) then
        to_level = sta_level + thick*sta_pres/(sta_pres-end_pres)
      end if
      if (to_level > surf_low) then
        from_rati = DZERO
        if (from_level > surf_low) then
          ! -- Calculate wet part of the ground (wet_rati)
            call calc_wet_rati(cell_num, from_level, from_rati)
        end if
        from_level = max(from_level, surf_low)
        ! -- Calculate wet part of the ground (wet_rati)
          call calc_wet_rati(cell_num, to_level, to_rati)
        ! -- Calculate head over the wet ground (wet_head)
          call calc_wet_head(cell_num, from_level, to_level, from_rati, add_seep)
        sta_weight = (add_seep+(end_level-to_level)*(to_rati-from_rati))/thick
        end_weight = to_rati - from_rati - sta_weight
      end if
    end if

  end subroutine calc_wet_weight

  subroutine calc_wet_rati(cnum, level, wet_rati, dwet_rati)
  !*********************************************************************************************
  ! calc_wet_rati -- Calculate wet part of the ground for a water level
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    real(DP), intent(in) :: level
    real(DP), intent(out) :: wet_rati
    real(DP), intent(out), optional :: dwet_rati
    ! -- local
    real(DP), parameter :: NORM_MIN = 1.00E-02_DP
    real(DP) :: water_dep, norm_elev, parm_a, parm_b, high_area, slope
    !-------------------------------------------------------------------------------------------
    wet_rati = DZERO ; slope = DZERO ; water_dep = level - st_hydr%surf_bott(cnum)
    if (water_dep >= st_hydr%surf_reli(cnum)) then
      wet_rati = DONE
    else if (water_dep >= DZERO) then
      parm_a = st_hydr%surf_parm(cnum) ; parm_b = st_hydr%surf_parb(cnum)
      norm_elev = water_dep/st_hydr%surf_reli(cnum)
      high_area = DONE - st_hydr%surf_drain(cnum)
      wet_rati = DONE - high_area*(DONE-norm_elev**parm_a)**parm_b
      if (present(dwet_rati)) then
        norm_elev = min(max(norm_elev, NORM_MIN), DONE-NORM_MIN)
        slope = high_area*parm_a*parm_b*norm_elev**(parm_a-DONE)*&
                (DONE-norm_elev**parm_a)**(parm_b-DONE)/st_hydr%surf_reli(cnum)
      end if
    end if
    if (present(dwet_rati)) then
      dwet_rati = slope
    end if

  end subroutine calc_wet_rati

  subroutine calc_wet_head(cnum, low_level, top_level, low_rati, wet_head)
  !*********************************************************************************************
  ! calc_wet_head -- Calculate mean head over the ground that gets wet between two levels
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: cnum
    real(DP), intent(in) :: low_level, top_level, low_rati
    real(DP), intent(out) :: wet_head
    ! -- local
    ! 16 points of Gauss-Legendre moved towards both ends by y = x^2(3-2x), the lower half
    real(DP), parameter :: POIN(8) = [8.39574590732196878E-05_DP, 2.26138066493637496E-03_DP,&
      1.29347240496478968E-02_DP, 4.12118972626921223E-02_DP, 9.55646328716799193E-02_DP,&
      1.80508034365140374E-01_DP, 2.94380166720980219E-01_DP, 4.28955046058886236E-01_DP]
    real(DP), parameter :: WEIG(8) = [4.29398289548654148E-04_DP, 5.03217143125615860E-03_DP,&
      1.78909388715711264E-02_DP, 4.01334120203733907E-02_DP, 6.93634279365668432E-02_DP,&
      1.00253228669341221E-01_DP, 1.26092146506278924E-01_DP, 1.40805276275063701E-01_DP]
    integer(I4) :: i
    real(DP) :: low_dep, top_dep, reli, dep_len, dry_area, low_norm, top_norm, parm_a, parm_b
    !-------------------------------------------------------------------------------------------
    reli = st_hydr%surf_reli(cnum) ; parm_a = st_hydr%surf_parm(cnum)
    parm_b = st_hydr%surf_parb(cnum) ; top_dep = top_level - st_hydr%surf_bott(cnum)
    low_dep = max(low_level-st_hydr%surf_bott(cnum), DZERO)
    wet_head = max(top_dep-max(low_dep, reli), DZERO)*(DONE-low_rati)
    dep_len = min(top_dep, reli) - low_dep
    if (dep_len > DZERO .and. abs(parm_b-DONE) < SZERO) then
      dry_area = (DONE-st_hydr%surf_drain(cnum))*(dep_len-reli/(parm_a+DONE)*&
                 (((low_dep+dep_len)/reli)**(parm_a+DONE)-(low_dep/reli)**(parm_a+DONE)))
      wet_head = wet_head + max(dep_len*(DONE-low_rati)-dry_area, DZERO)
    else if (dep_len > DZERO) then
      dry_area = DZERO
      do i = 1, 8
        low_norm = min((low_dep+dep_len*POIN(i))/reli, DONE)
        top_norm = min((low_dep+dep_len*(DONE-POIN(i)))/reli, DONE)
        dry_area = dry_area + WEIG(i)*((DONE-low_norm**parm_a)**parm_b+&
                                       (DONE-top_norm**parm_a)**parm_b)
      end do
      dry_area = dry_area*(DONE-st_hydr%surf_drain(cnum))
      wet_head = wet_head + dep_len*max(DONE-low_rati-dry_area, DZERO)
    end if

  end subroutine calc_wet_head

  subroutine calc_column_wrat(snum, head, rise, wrat, dwrat, dwrat_next, dwrat_cell)
  !*********************************************************************************************
  ! calc_column_wrat -- Calculate wet part of the ground of a column
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    integer(I4), intent(in) :: snum
    real(DP), intent(in) :: head(:)
    real(DP), intent(in) :: rise
    real(DP), intent(out) :: wrat, dwrat, dwrat_next
    real(DP), intent(inout), optional :: dwrat_cell(:)
    ! -- local
    integer(I4) :: c, n, up_cell, head_cell
    real(DP) :: bott_level, bott_rati, up_level, up_rati, rati, drati, wet_level, start_len
    !-------------------------------------------------------------------------------------------
    wrat = DZERO ; dwrat = DZERO ; dwrat_next = DZERO
    c = snum ; up_cell = 0 ; up_level = DZERO ; up_rati = DZERO ; start_len = rise
    do while (c > 0)
      bott_level = st_hydr%surf_bott(snum) ; bott_rati = st_hydr%wet_bott_rati(c)
      if (st_geom%cell_next(c) > 0) then
        bott_level = max(st_geom%cell_bot(c), bott_level)
        if (present(dwrat_cell)) then
          dwrat_cell(st_geom%cell_next(c)) = DZERO
        end if
      end if
      wet_level = head(c) ; head_cell = c ; n = st_geom%cell_down(c)
      if (up_cell > 0 .and. n > 0) then
        wet_level = head(c) - st_hydr%bott_loss(c)
        if (head(n) >= wet_level) then
          wet_level = head(n) ; head_cell = n
        end if
      end if
      if (up_cell == 0 .and. n > 0) then
        ! -- Calculate wet part of the ground beside the top cell (topcell_wrat)
          call calc_topcell_wrat(snum, head, rise, wrat, dwrat, dwrat_next)
      else if (wet_level > bott_level) then
        if (up_cell > 0 .and. wet_level >= up_level) then
          rati = up_rati ; drati = DZERO
        else
          ! -- Calculate wet part of the ground (wet_rati)
            call calc_wet_rati(snum, wet_level, rati, drati)
          if (bott_level <= st_hydr%surf_bott(snum)) then
            ! -- Calculate smooth start of the wet part (wet_start)
              call calc_wet_start(wet_level-bott_level, start_len, rati, drati)
          end if
        end if
        wrat = wrat + rati - bott_rati
        if (head_cell == snum) then
          dwrat = drati
        else if (head_cell == st_geom%cell_next(snum)) then
          dwrat_next = dwrat_next + drati
        else if (present(dwrat_cell)) then
          dwrat_cell(head_cell) = dwrat_cell(head_cell) + drati
        end if
      end if
      up_cell = c ; up_level = st_geom%cell_bot(c) ; up_rati = bott_rati
      start_len = min(rise, up_level-st_hydr%surf_bott(snum)) ; c = st_geom%cell_next(c)
    end do

  end subroutine calc_column_wrat

  subroutine calc_wet_start(water_dep, rise_len, wet_rati, dwet_rati)
  !*********************************************************************************************
  ! calc_wet_start -- Calculate smooth start of the wet part over a small rise_len of the water
  !*********************************************************************************************
    ! -- modules
    !$acc routine seq
    ! -- inout
    real(DP), intent(in) :: water_dep, rise_len
    real(DP), intent(inout) :: wet_rati
    real(DP), intent(inout), optional :: dwet_rati
    ! -- local
    real(DP) :: norm_rise, start_rati
    !-------------------------------------------------------------------------------------------
    if (water_dep < rise_len) then
      norm_rise = max(water_dep/rise_len, DZERO)
      start_rati = norm_rise*norm_rise*(3.00_DP-2.00_DP*norm_rise)
      if (present(dwet_rati)) then
        dwet_rati = dwet_rati*start_rati + wet_rati*6.00_DP*norm_rise*(DONE-norm_rise)/rise_len
      end if
      wet_rati = wet_rati*start_rati
    end if

  end subroutine calc_wet_start

  subroutine func_riveterm(infrive, rperm, rivfunc)
  !*********************************************************************************************
  ! func_riveterm -- Function river term
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: infrive(:), rperm(:)
    real(DP), intent(inout) :: rivfunc(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)
    do i = 1, st_bcnd%rive_num
      delh_r(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%rive_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      head_eff = max(st_forc%rive_head(i), st_forc%rive_bott(i))
      if (st_forc%rive_head(i) > st_forc%rive_bott(i)) then
        bott_eff = st_forc%rive_bott(i) - st_forc%rive_bedt(i)
      else
        bott_eff = st_forc%rive_bott(i)
      end if
      delh_r(i) = head_eff - max(infrive(c), bott_eff)

      if (st_forc%rive_bedt(i) > DZERO) then
        rivfunc(c) = st_forc%rive_hydk(i)*st_forc%abyd_rive(i)*delh_r(i)
      else
        rivfunc(c) = st_forc%rive_hydk(i)*st_forc%abyd_rive(i)*delh_r(i)*rperm(c)
      end if
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_riveterm

  subroutine func_laketerm(inflake, rperm, lakfunc)
  !*********************************************************************************************
  ! func_laketerm -- Function lake term
  !*********************************************************************************************
    ! -- modules
    ! -- inout
    real(DP), intent(in) :: inflake(:), rperm(:)
    real(DP), intent(inout) :: lakfunc(:)
    ! -- local
    integer(I4) :: i, c
    real(DP) :: head_eff, bott_eff
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)
    do i = 1, st_bcnd%lake_num
      delh_l(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, c, head_eff, bott_eff)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%lake_num > 0) default(present)&
    !$acc   private(c, head_eff, bott_eff)
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      head_eff = max(st_forc%lake_head(i), st_forc%lake_bott(i))
      if (st_forc%lake_head(i) > st_forc%lake_bott(i)) then
        bott_eff = st_forc%lake_bott(i) - st_forc%lake_bedt(i)
      else
        bott_eff = st_forc%lake_bott(i)
      end if
      delh_l(i) = head_eff - max(inflake(c), bott_eff)

      if (st_forc%lake_bedt(i) > DZERO) then
        lakfunc(c) = st_forc%lake_hydk(i)*st_forc%abyd_lake(i)*delh_l(i)
      else
        lakfunc(c) = st_forc%lake_hydk(i)*st_forc%abyd_lake(i)*delh_l(i)*rperm(c)
      end if
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_laketerm

  subroutine func_sealterm(infseal, rperm, seafunc)
  !*********************************************************************************************
  ! func_sealterm -- Function sea level term
  !*********************************************************************************************
    ! -- modules
    use calc_parameter, only: calc_kr_cell
    ! -- inout
    real(DP), intent(in) :: infseal(:), rperm(:)
    real(DP), intent(inout) :: seafunc(:)
    ! -- local
    integer(I4) :: i, j, c, s
    real(DP) :: delhead, relat
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(i)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)
    do i = 1, st_bcnd%seal_num
      seal_flow(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, c, s, delhead, relat)
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%seal_num > 0) default(present)&
    !$acc   private(c, s, delhead, relat)
    do i = 1, st_bcnd%seal_num
      c = st_bcnd%seal2calc(i) ; s = st_bcnd%seal2seal(i)
      delhead = st_forc%read_seal(s) - infseal(c)
      if (delhead > DZERO) then
        ! -- Relative permeability of the cell at the sea head (kr_cell)
          call calc_kr_cell(c, st_forc%read_seal(s)-st_hydr%krpos_seal(i), relat)
      else
        relat = rperm(c)
      end if
      seal_flow(i) = st_hydr%hydf_seal(i)*relat*st_hydr%abyd_seal(i)*delhead
    end do
    !$omp end do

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
        seafunc(c) = seafunc(c) + seal_flow(j)
      end do
    end do
    !$omp end do
    !$omp end parallel

  end subroutine func_sealterm

end module calc_function

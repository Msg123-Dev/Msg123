module mpi_solve
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO, DONE, FACE
  use types_module, only: matrix_set
  use utility_module, only: st_mpi, write_err_stop
  use initial_module, only: st_ctrl
  use mpi_utility, only: mpisum_val
  use set_cell, only: ncalc, neib_mpi_totn, send_cind, recv_cind, send_citem, recv_citem
  use set_cell, only: neib_num
  use mpi

  implicit none
  private
  public :: allocate_mpisolve
  public :: senrec_ivectv, senrec_rvectv
  public :: precon_mpi_dilu, solve_mpi_ilu
  public :: precon_mpi_color_dilu, solve_mpi_color_ilu
  public :: check_mpimaxerr, bcast_convinfo

  ! -- local
  integer, allocatable :: requ_send(:), requ_recv(:)
  integer, allocatable :: stat_s(:,:), stat_r(:,:)
  integer(I4), allocatable :: sbufint(:), rbufint(:)
  real(DP), allocatable :: sbufreal(:), rbufreal(:)
  integer(I4), allocatable :: fix_flag(:), offr_flag(:)
  real(DP), allocatable :: temp_pred(:), temp_outx(:)
  real(DP), allocatable :: lumat_dir(:,:)
  real(DP), allocatable :: dmat_color(:), lmat_color(:), umat_color(:), d_color(:), z_color(:)

  contains

  subroutine allocate_mpisolve(st_matrix)
  !*********************************************************************************************
  ! allocate_mpisolve -- Allocate for mpi solve work buffers
  !*********************************************************************************************
    ! -- module

    ! -- inout
    type(matrix_set), intent(inout) :: st_matrix
    ! -- local
    integer(I4) :: i
    integer(I4) :: nsenrev, off_row_num
    integer(I4), allocatable :: cell_color(:)
    !-------------------------------------------------------------------------------------------
    nsenrev = max(send_cind(neib_mpi_totn), recv_cind(neib_mpi_totn))
    off_row_num = st_matrix%crs_index(1)%offind(st_matrix%nreg_num)

    allocate(requ_send(neib_mpi_totn), requ_recv(neib_mpi_totn))
    allocate(stat_s(MPI_STATUS_SIZE,neib_mpi_totn), stat_r(MPI_STATUS_SIZE,neib_mpi_totn))
    allocate(sbufint(nsenrev), rbufint(nsenrev))
    allocate(sbufreal(nsenrev), rbufreal(nsenrev))
    allocate(fix_flag(st_matrix%nreg_num), offr_flag(off_row_num))
    allocate(temp_pred(st_matrix%nreg_num), temp_outx(st_matrix%nreg_num))
    allocate(lumat_dir(st_matrix%nreg_num,FACE))

    !$omp parallel
    !$omp do private(i)
    do i = 1, nsenrev
      sbufint(i) = 0 ; rbufint(i) = 0
      sbufreal(i) = DZERO ; rbufreal(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, st_matrix%nreg_num
      fix_flag(i) = 0
      temp_pred(i) = DZERO ; temp_outx(i) = DZERO
      lumat_dir(i,:) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, off_row_num
      offr_flag(i) = 0
    end do
    !$omp end do
    !$omp end parallel
    if (st_ctrl%dilu_type == 1) then
      allocate(cell_color(st_matrix%nreg_num))
      ! -- Make mpi multicolor order of cell columns (mpi_color_order)
        call make_mpi_color_order(st_matrix%crs_index(1)%offind,&
                                  st_matrix%crs_index(1)%offrow, st_matrix%dir_conn,&
                                  cell_color, st_matrix)
      ! -- Make mpi multicolor connections of the lower and upper parts (mpi_color_conn)
        call make_mpi_color_conn(st_matrix%crs_index(1)%offind,&
                                 st_matrix%crs_index(1)%offrow, cell_color, st_matrix)
      deallocate(cell_color)
      allocate(dmat_color(ncalc), d_color(st_matrix%nreg_num), z_color(st_matrix%nreg_num))
      allocate(lmat_color(st_matrix%low_ind(ncalc)), umat_color(st_matrix%upp_ind(ncalc)))
      !$omp parallel do private(i)
      do i = 1, st_matrix%nreg_num
        d_color(i) = DZERO ; z_color(i) = DZERO
      end do
      !$omp end parallel do
    end if

  end subroutine allocate_mpisolve

  subroutine senrec_ivectv(ivector)
  !*********************************************************************************************
  ! senrec_ivectv -- Send and Recieve integer vector value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(inout) :: ivector(:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: nsenrev, isend_sta, isend_end, irecv_sta, irecv_end
    integer(I4) :: buflen_send, buflen_recv
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, neib_mpi_totn
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_s(:,i) = 0 ; stat_r(:,i) = 0
    end do
    !$omp end parallel do

    ierr = 0
    nsenrev = max(send_cind(neib_mpi_totn), recv_cind(neib_mpi_totn))
    !$omp parallel
    !$omp do private(i)
    do i = 1, nsenrev
      sbufint(i) = 0 ; rbufint(i) = 0
    end do
    !$omp end do

    !$omp do private(i, j, jj)
    do i = 1, neib_mpi_totn
      do j = send_cind(i-1)+1, send_cind(i)
        jj = send_citem(j)
        sbufint(j) = ivector(jj)
      end do
    end do
    !$omp end do

    !$omp single
    do i = 1, neib_mpi_totn
      isend_sta = send_cind(i-1)+1
      isend_end = send_cind(i)
      buflen_send = isend_end - isend_sta + 1
      if (buflen_send /= 0) then
        call MPI_ISEND(sbufint(isend_sta), buflen_send, MPI_INTEGER, neib_num(i), 0,&
                       st_mpi%comm, requ_send(i), ierr)
      end if
    end do
    do i = 1, neib_mpi_totn
      irecv_sta = recv_cind(i-1)+1
      irecv_end = recv_cind(i)
      buflen_recv = irecv_end - irecv_sta + 1
      if (buflen_recv /= 0) then
        call MPI_IRECV(rbufint(irecv_sta), buflen_recv, MPI_INTEGER, neib_num(i), 0,&
                       st_mpi%comm, requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(neib_mpi_totn, requ_recv, stat_r, ierr)
    call MPI_WAITALL(neib_mpi_totn, requ_send, stat_s, ierr)
    !$omp end single

    !$omp do private(i, k, kk)
    do i = 1, neib_mpi_totn
      do k = recv_cind(i-1)+1, recv_cind(i)
        kk = recv_citem(k)
        ivector(kk) = rbufint(k)
      end do
    end do
    !$omp end do
    !$omp end parallel


  end subroutine senrec_ivectv

  subroutine senrec_rvectv(rvector)
  !*********************************************************************************************
  ! senrec_rvectv -- Send and Recieve real vector value
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(inout) :: rvector(:)
    ! -- local
    integer(I4) :: i, j, k, jj, kk, ierr
    integer(I4) :: nsenrev, isend_sta, isend_end, irecv_sta, irecv_end
    integer(I4) :: buflen_send, buflen_recv
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, neib_mpi_totn
      requ_send(i) = MPI_REQUEST_NULL ; requ_recv(i) = MPI_REQUEST_NULL
      stat_s(:,i) = 0 ; stat_r(:,i) = 0
    end do
    !$omp end parallel do

    ierr = 0
    nsenrev = max(send_cind(neib_mpi_totn), recv_cind(neib_mpi_totn))
    !$omp parallel
    !$omp do private(i)
    do i = 1, nsenrev
      sbufreal(i) = DZERO ; rbufreal(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i, j, jj)
    do i = 1, neib_mpi_totn
      do j = send_cind(i-1)+1, send_cind(i)
        jj = send_citem(j)
        sbufreal(j) = rvector(jj)
      end do
    end do
    !$omp end do

    !$omp single
    do i = 1, neib_mpi_totn
      isend_sta = send_cind(i-1)+1
      isend_end = send_cind(i)
      buflen_send = isend_end - isend_sta + 1
      if (buflen_send /= 0) then
        call MPI_ISEND(sbufreal(isend_sta), buflen_send, MPI_REAL8, neib_num(i), 0,&
                       st_mpi%comm, requ_send(i), ierr)
      end if
    end do
    do i = 1, neib_mpi_totn
      irecv_sta = recv_cind(i-1)+1
      irecv_end = recv_cind(i)
      buflen_recv = irecv_end - irecv_sta + 1
      if (buflen_recv /= 0) then
        call MPI_IRECV(rbufreal(irecv_sta), buflen_recv, MPI_REAL8, neib_num(i), 0,&
                       st_mpi%comm, requ_recv(i), ierr)
      end if
    end do
    call MPI_WAITALL(neib_mpi_totn, requ_recv, stat_r, ierr)
    call MPI_WAITALL(neib_mpi_totn, requ_send, stat_s, ierr)
    !$omp end single

    !$omp do private(i, k, kk)
    do i = 1, neib_mpi_totn
      do k = recv_cind(i-1)+1, recv_cind(i)
        kk = recv_citem(k)
        rvector(kk) = rbufreal(k)
      end do
    end do
    !$omp end do
    !$omp end parallel


  end subroutine senrec_rvectv

  subroutine precon_mpi_dilu(nreg_num, offind, offrow, dir_conn, left_offr, pre_ind, pre_inlu,&
                             pre_d)
  !*********************************************************************************************
  ! precon_mpi_dilu -- Preconditon mpi incomplete lu diagonal
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: nreg_num
    integer(I4), intent(in) :: offind(0:), offrow(:), dir_conn(:), left_offr(:)
    real(DP), intent(in) :: pre_ind(:), pre_inlu(:)
    real(DP), intent(inout) :: pre_d(:)
    ! -- local
    integer(I4) :: i, k
    integer(I4) :: off_sta, off_end
    integer(I4) :: offr, off_left, off_row_num
    integer(I4) :: rank_flag, allp_flag
    real(DP) :: d_invk, d_floor
    !-------------------------------------------------------------------------------------------
    off_row_num = offind(nreg_num)
    !$omp parallel
    !$omp do private(i)
    do i = 1, nreg_num
      fix_flag(i) = 0
      temp_pred(i) = pre_ind(i)
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, off_row_num
      offr_flag(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncalc
      pre_d(i) = pre_ind(i)
    end do
    !$omp end do
    !$omp end parallel
    rank_flag = 0 ; allp_flag = 0
    !$omp parallel do private(i, k)
    do i = 1, ncalc
      do k = offind(i-1)+1, offind(i)
        lumat_dir(i,dir_conn(k)) = pre_inlu(k)
      end do
    end do
    !$omp end parallel do
    do k = 1, FACE
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(lumat_dir(:,k))
    end do
    prefix_loop: do while (allp_flag /= st_mpi%totn)
      do i = 1, ncalc
        if (fix_flag(i) == 0) then
          off_sta = offind(i-1) + 1
          off_end = offind(i)
          do k = off_sta, off_end
            offr = offrow(k) ; off_left = 0
            off_left = left_offr(k)
            if (off_left /= 0 .and. fix_flag(offr) == 1 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1
              d_invk = DONE/pre_d(offr)
              temp_pred(i) = temp_pred(i)&
                             - pre_inlu(k)*d_invk*lumat_dir(offr,FACE+1-dir_conn(k))
            else if (off_left == 0 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1
            end if
          end do
          if (sum(offr_flag(off_sta:off_end)) == off_end-off_sta+1) then
            fix_flag(i) = 1 ; pre_d(i) = temp_pred(i)
            if (st_ctrl%dilu_shift > DZERO) then
              d_floor = st_ctrl%dilu_shift*abs(pre_ind(i))
              if (abs(pre_d(i)) < d_floor) then
                pre_d(i) = sign(d_floor, pre_ind(i))
              end if
            end if
          end if
        end if
      end do
      ! -- Send and Receive integer vector value (ivectv)
        call senrec_ivectv(fix_flag)
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(pre_d)
      if (sum(fix_flag(:)) == nreg_num) then
        rank_flag = 1
      end if
      ! -- Sum value for MPI (val)
        call mpisum_val(rank_flag, "check precondtion", allp_flag)
    end do prefix_loop


  end subroutine precon_mpi_dilu

  subroutine solve_mpi_ilu(nreg_num, offind, offrow, left_offr, right_offr, inrhs, indmat,&
                           inlumat, outx)
  !*********************************************************************************************
  ! solve_mpi_ilu -- Solve mpi ilu factorization
  !*********************************************************************************************
    ! -- module
    ! -- inout
    integer(I4), intent(in) :: nreg_num
    integer(I4), intent(in) :: offind(0:), offrow(:), left_offr(:), right_offr(:)
    real(DP), intent(in) :: inrhs(:), indmat(:), inlumat(:)
    real(DP), intent(inout) :: outx(:)
    ! -- local
    integer(I4) :: i, k
    integer(I4) :: off_sta, off_end, offr
    integer(I4) :: off_row_num, off_left, off_right
    integer(I4) :: rank_flag, allp_flag
    !-------------------------------------------------------------------------------------------
    off_row_num = offind(nreg_num)
    !$omp parallel
    !$omp do private(i)
    do i = 1, nreg_num
      fix_flag(i) = 0
      temp_outx(i) = inrhs(i)
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, off_row_num
      offr_flag(i) = 0
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncalc
      outx(i) = inrhs(i)
    end do
    !$omp end do
    !$omp end parallel
    rank_flag = 0 ; allp_flag = 0
    forwfix_loop: do while (allp_flag /= st_mpi%totn)
      do i = 1, ncalc
        if (fix_flag(i) == 0) then
          off_sta = offind(i-1) + 1
          off_end = offind(i)
          do k = off_sta, off_end
            offr = offrow(k) ; off_left = 0
            off_left = left_offr(k)
            if (off_left /= 0 .and. fix_flag(offr) == 1 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1 ; temp_outx(i) = temp_outx(i) - inlumat(k)*outx(offr)
            else if (off_left == 0 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1
            end if
          end do
          if (sum(offr_flag(off_sta:off_end)) == off_end-off_sta+1) then
            fix_flag(i) = 1 ; outx(i) = temp_outx(i)/indmat(i)
          end if
        end if
      end do
      ! -- Send and Receive integer vector value (ivectv)
        call senrec_ivectv(fix_flag)
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(outx)
      if (sum(fix_flag(:)) == nreg_num) then
        rank_flag = 1
      end if
      ! -- Sum value for MPI (val)
        call mpisum_val(rank_flag, "forward substitution", allp_flag)
    end do forwfix_loop

    !$omp parallel
    !$omp do private(i)
    do i = 1, nreg_num
      fix_flag(i) = 0
      temp_outx(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, off_row_num
      offr_flag(i) = 0
    end do
    !$omp end do
    !$omp end parallel
    rank_flag = 0 ; allp_flag = 0
    backfix_loop: do while (allp_flag /= st_mpi%totn)
      do i = ncalc, 1, -1
        if (fix_flag(i) == 0) then
          off_sta = offind(i-1) + 1
          off_end = offind(i)
          do k = off_sta, off_end
            offr = offrow(k) ; off_right = 0
            off_right = right_offr(k)
            if (off_right /= 0 .and. fix_flag(offr) == 1 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1 ; temp_outx(i) = temp_outx(i) + inlumat(k)*outx(offr)
            else if (off_right == 0 .and. offr_flag(k) == 0) then
              offr_flag(k) = 1
            end if
          end do
          if (sum(offr_flag(off_sta:off_end)) == off_end-off_sta+1) then
            fix_flag(i) = 1 ; outx(i) = outx(i) - temp_outx(i)/indmat(i)
          end if
        end if
      end do
      ! -- Send and Receive integer vector value (ivectv)
        call senrec_ivectv(fix_flag)
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(outx)
      if (sum(fix_flag(:)) == nreg_num) then
        rank_flag = 1
      end if
      ! -- Sum value for MPI (val)
        call mpisum_val(rank_flag, "backward substitution", allp_flag)
    end do backfix_loop


  end subroutine solve_mpi_ilu

  subroutine make_mpi_color_order(offind, offrow, dir_conn, cell_color, st_matrix)
  !*********************************************************************************************
  ! make_mpi_color_order -- Make mpi multicolor order of cell columns
  !*********************************************************************************************
    ! -- module
    use utility_module, only: write_logf
    use mpi_utility, only: mpimin_val
    use set_cell, only: st_conn
    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:), dir_conn(:)
    integer(I4), intent(out) :: cell_color(:)
    type(matrix_set), intent(inout) :: st_matrix
    ! -- local
    integer(I4) :: i, j, k, h, g, c, p, q, n, e
    integer(I4) :: reg_num, column_num, level_num, adj_num, adj_max, halo_adj_num, halo_adj_flag
    integer(I4) :: head, tail, front_end, next_col, start_id, adj_min, loc_val
    integer(I4) :: new_num, new_sum, cell_sum, column_sum, done_sum, cmin, cmax
    integer(I4), allocatable :: up_cell(:), down_cell(:), cell_column(:), column_top(:)
    integer(I4), allocatable :: list_ind(:), cell_list(:), column_color(:), column_order(:)
    integer(I4), allocatable :: column_level(:), column_queue(:), column_id(:)
    integer(I4), allocatable :: adj_column_num(:), adj_id(:), cell_id(:), cell_level(:)
    integer(I4), allocatable :: halo_adj_cell(:), color_fill(:), color_sum(:)
    character(200) :: log_line
    !-------------------------------------------------------------------------------------------
    reg_num = st_matrix%nreg_num
    allocate(up_cell(ncalc), down_cell(ncalc), cell_column(ncalc), cell_list(ncalc))
    allocate(halo_adj_cell(ncalc), cell_id(reg_num), cell_level(reg_num))
    do i = 1, ncalc
      up_cell(i) = 0 ; down_cell(i) = 0 ; cell_column(i) = 0 ; cell_list(i) = 0
    end do
    do i = 1, reg_num
      cell_id(i) = 0 ; cell_level(i) = 0 ; cell_color(i) = 0
    end do
    halo_adj_num = 0
    do i = 1, ncalc
      halo_adj_flag = 0
      do k = offind(i-1)+1, offind(i)
        if (offrow(k) > reg_num) then
          call write_err_stop("Multicolor order: a connection is out of the calculation cells.")
        end if
        if (offrow(k) > ncalc) then
          halo_adj_flag = 1
        end if
        if (dir_conn(k) == 1) then
          up_cell(i) = offrow(k)
        else if (dir_conn(k) == 6) then
          down_cell(i) = offrow(k)
        end if
      end do
      if (up_cell(i) > ncalc .or. down_cell(i) > ncalc) then
        call write_err_stop("Multicolor order: an up or down connection is in another rank.")
      end if
      if (halo_adj_flag == 1) then
        halo_adj_num = halo_adj_num + 1 ; halo_adj_cell(halo_adj_num) = i
      end if
    end do
    do i = 1, ncalc
      if (up_cell(i) /= 0) then
        if (down_cell(up_cell(i)) /= i) then
          call write_err_stop("Multicolor order: up and down connections do not pair.")
        end if
      end if
      if (down_cell(i) /= 0) then
        if (up_cell(down_cell(i)) /= i) then
          call write_err_stop("Multicolor order: up and down connections do not pair.")
        end if
      end if
    end do

    ! -- Columns: chains from the top cells (no up connection), top to bottom
    column_num = 0
    do i = 1, ncalc
      if (up_cell(i) == 0) then
        column_num = column_num + 1
      end if
    end do
    allocate(column_top(column_num), list_ind(0:column_num), column_color(column_num))
    allocate(column_order(column_num), column_id(column_num), adj_column_num(column_num))
    allocate(column_level(column_num), column_queue(column_num))
    h = 0
    do i = 1, ncalc
      if (up_cell(i) == 0) then
        h = h + 1 ; column_top(h) = i
      end if
    end do
    p = 0 ; list_ind(0) = 0
    do h = 1, column_num
      i = column_top(h)
      do while (i /= 0)
        p = p + 1
        if (p > ncalc) then
          call write_err_stop("Multicolor order: a column does not end.")
        end if
        cell_list(p) = i ; cell_column(i) = h
        i = down_cell(i)
      end do
      list_ind(h) = p
    end do
    if (p /= ncalc) then
      call write_err_stop("Multicolor order: some cells are not in a column.")
    end if

    ! -- Column numbers: global numbers of the top cells, also on the halo cells
    do h = 1, column_num
      column_id(h) = st_conn%loc2glo_ijk(column_top(h))
    end do
    do i = 1, ncalc
      cell_id(i) = column_id(cell_column(i))
    end do
    ! -- Send and Receive integer vector value (ivectv)
      call senrec_ivectv(cell_id)

    ! -- Neighbor columns
    adj_max = 0
    do h = 1, column_num
      adj_num = 0
      do p = list_ind(h-1)+1, list_ind(h)
        i = cell_list(p) ; adj_num = adj_num + offind(i) - offind(i-1)
      end do
      adj_max = max(adj_max, adj_num)
    end do
    allocate(adj_id(adj_max))
    do h = 1, column_num
      adj_num = 0
      do p = list_ind(h-1)+1, list_ind(h)
        i = cell_list(p)
        do k = offind(i-1)+1, offind(i)
          g = cell_id(offrow(k))
          if (g /= column_id(h)) then
            q = 0
            do j = 1, adj_num
              if (adj_id(j) == g) then
                q = 1 ; exit
              end if
            end do
            if (q == 0) then
              adj_num = adj_num + 1 ; adj_id(adj_num) = g
            end if
          end if
        end do
      end do
      adj_column_num(h) = adj_num
    end do

    ! -- Levels of a breadth-first search from a column of the fewest neighbors
    do h = 1, column_num
      column_level(h) = 0
    end do
    ! -- Sum value for MPI (val)
      call mpisum_val(ncalc, "multicolor cells", cell_sum)
    ! -- Sum value for MPI (val)
      call mpisum_val(column_num, "multicolor columns", column_sum)
    loc_val = huge(loc_val)
    do h = 1, column_num
      loc_val = min(loc_val, adj_column_num(h))
    end do
    ! -- Min value for MPI (val)
      call mpimin_val(loc_val, "multicolor neighbors", adj_min)
    loc_val = huge(loc_val)
    do h = 1, column_num
      if (adj_column_num(h) == adj_min) then
        loc_val = min(loc_val, column_id(h))
      end if
    end do
    ! -- Min value for MPI (val)
      call mpimin_val(loc_val, "multicolor start", start_id)
    level_num = 0 ; head = 1 ; tail = 0 ; done_sum = 0 ; next_col = 1
    do while (done_sum < column_sum)
      if (start_id == 0) then
        do while (next_col <= column_num)
          if (column_level(next_col) == 0) then
            exit
          end if
          next_col = next_col + 1
        end do
        loc_val = huge(loc_val)
        if (next_col <= column_num) then
          loc_val = column_id(next_col)
        end if
        ! -- Min value for MPI (val)
          call mpimin_val(loc_val, "multicolor start", start_id)
      end if
      level_num = level_num + 1 ; done_sum = done_sum + 1
      h = next_col ; g = 0
      do while (h <= column_num)
        if (column_id(h) == start_id) then
          g = h ; exit
        else if (column_id(h) > start_id) then
          exit
        end if
        h = h + 1
      end do
      if (g /= 0) then
        column_level(g) = level_num
        tail = tail + 1 ; column_queue(tail) = g
        do p = list_ind(g-1)+1, list_ind(g)
          cell_level(cell_list(p)) = level_num
        end do
      end if
      level_loop: do
        ! -- Send and Receive integer vector value (ivectv)
          call senrec_ivectv(cell_level)
        new_num = 0 ; front_end = tail
        do while (head <= front_end)
          h = column_queue(head) ; head = head + 1
          do p = list_ind(h-1)+1, list_ind(h)
            i = cell_list(p)
            do k = offind(i-1)+1, offind(i)
              n = offrow(k)
              if (n <= ncalc) then
                g = cell_column(n)
                if (column_level(g) == 0) then
                  column_level(g) = level_num + 1 ; new_num = new_num + 1
                  tail = tail + 1 ; column_queue(tail) = g
                  do q = list_ind(g-1)+1, list_ind(g)
                    cell_level(cell_list(q)) = level_num + 1
                  end do
                end if
              end if
            end do
          end do
        end do
        do e = 1, halo_adj_num
          i = halo_adj_cell(e) ; g = cell_column(i)
          if (column_level(g) == 0) then
            do k = offind(i-1)+1, offind(i)
              n = offrow(k)
              if (n > ncalc) then
                if (cell_level(n) == level_num) then
                  column_level(g) = level_num + 1 ; new_num = new_num + 1
                  tail = tail + 1 ; column_queue(tail) = g
                  do q = list_ind(g-1)+1, list_ind(g)
                    cell_level(cell_list(q)) = level_num + 1
                  end do
                  exit
                end if
              end if
            end do
          end if
        end do
        ! -- Sum value for MPI (val)
          call mpisum_val(new_num, "multicolor levels", new_sum)
        if (new_sum == 0) then
          exit level_loop
        end if
        level_num = level_num + 1 ; done_sum = done_sum + new_sum
      end do level_loop
      start_id = 0
    end do
    do h = 1, column_num
      if (column_level(h) == 0) then
        call write_err_stop("Multicolor order: some columns are not in a level.")
      end if
    end do

    ! -- Reversed levels, cyclic colors
    st_matrix%ncolor = min(st_ctrl%color_num, level_num)
    do h = 1, column_num
      column_color(h) = mod(level_num-column_level(h), st_matrix%ncolor) + 1
    end do
    do i = 1, ncalc
      cell_color(i) = column_color(cell_column(i))
    end do
    ! -- Send and Receive integer vector value (ivectv)
      call senrec_ivectv(cell_color)

    ! -- No two connected columns of the same color, also across the ranks
    do i = 1, ncalc
      do k = offind(i-1)+1, offind(i)
        n = offrow(k)
        if (cell_id(n) /= cell_id(i)) then
          if (cell_color(n) == cell_color(i)) then
            call write_err_stop("Multicolor order: two connected columns have the same color.")
          end if
        end if
      end do
    end do

    ! -- Order: colors, the columns of a color in the natural order, cells top to bottom
    allocate(st_matrix%color_ind(0:st_matrix%ncolor), st_matrix%column_ind(0:column_num))
    allocate(st_matrix%pos_cell(ncalc), st_matrix%cell_pos(reg_num))
    allocate(color_fill(st_matrix%ncolor), color_sum(st_matrix%ncolor))
    do c = 0, st_matrix%ncolor
      st_matrix%color_ind(c) = 0
    end do
    do h = 1, column_num
      c = column_color(h)
      st_matrix%color_ind(c) = st_matrix%color_ind(c) + 1
    end do
    ! -- Sum value for MPI (val)
      call mpisum_val(st_matrix%color_ind(1:st_matrix%ncolor), "multicolor colors", color_sum)
    cmin = column_sum ; cmax = 0
    do c = 1, st_matrix%ncolor
      cmin = min(cmin, color_sum(c)) ; cmax = max(cmax, color_sum(c))
      st_matrix%color_ind(c) = st_matrix%color_ind(c-1) + st_matrix%color_ind(c)
      color_fill(c) = 0
    end do
    do h = 1, column_num
      c = column_color(h)
      color_fill(c) = color_fill(c) + 1
      column_order(st_matrix%color_ind(c-1)+color_fill(c)) = h
    end do
    p = 0 ; st_matrix%column_ind(0) = 0
    do q = 1, column_num
      h = column_order(q)
      do j = list_ind(h-1)+1, list_ind(h)
        p = p + 1
        st_matrix%pos_cell(p) = cell_list(j) ; st_matrix%cell_pos(cell_list(j)) = p
      end do
      st_matrix%column_ind(q) = p
    end do
    ! -- The halo cells keep their places after the own cells
    do i = ncalc+1, reg_num
      st_matrix%cell_pos(i) = i
    end do

    if (st_mpi%rank == 0) then
      write(log_line,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') "Multicolor order: cells ", cell_sum,&
        ", columns ", column_sum, ", levels ", level_num, ", colors ", st_matrix%ncolor,&
        ", columns per color ", cmin, " to ", cmax
      call write_logf(trim(log_line))
    end if

  end subroutine make_mpi_color_order

  subroutine make_mpi_color_conn(offind, offrow, cell_color, st_matrix)
  !*********************************************************************************************
  ! make_mpi_color_conn -- Make mpi multicolor connections of the lower and upper parts
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: offind(0:), offrow(:), cell_color(:)
    type(matrix_set), intent(inout) :: st_matrix
    ! -- local
    integer(I4) :: p, i, k, q, j, offr, low_num, upp_num, pair_num
    integer(I4), allocatable :: conn_side(:)
    !-------------------------------------------------------------------------------------------
    allocate(conn_side(offind(ncalc)))
    allocate(st_matrix%low_ind(0:ncalc), st_matrix%upp_ind(0:ncalc))
    st_matrix%low_ind(0) = 0 ; st_matrix%upp_ind(0) = 0
    ! -- Lower and upper: by the order for the own cells, by the colors for the halo cells
    do p = 1, ncalc
      i = st_matrix%pos_cell(p) ; low_num = 0 ; upp_num = 0
      do k = offind(i-1)+1, offind(i)
        offr = offrow(k) ; conn_side(k) = 0
        if (offr <= ncalc) then
          if (st_matrix%cell_pos(offr) < p) then
            conn_side(k) = 1
          else if (st_matrix%cell_pos(offr) > p) then
            conn_side(k) = 2
          end if
        else
          if (cell_color(offr) < cell_color(i)) then
            conn_side(k) = 1
          else if (cell_color(offr) > cell_color(i)) then
            conn_side(k) = 2
          end if
        end if
        if (conn_side(k) == 1) then
          low_num = low_num + 1
        else if (conn_side(k) == 2) then
          upp_num = upp_num + 1
        end if
      end do
      st_matrix%low_ind(p) = st_matrix%low_ind(p-1) + low_num
      st_matrix%upp_ind(p) = st_matrix%upp_ind(p-1) + upp_num
    end do
    low_num = st_matrix%low_ind(ncalc) ; upp_num = st_matrix%upp_ind(ncalc)
    allocate(st_matrix%low_row(low_num), st_matrix%low_lupos(low_num))
    allocate(st_matrix%low_pair(low_num))
    allocate(st_matrix%upp_row(upp_num), st_matrix%upp_lupos(upp_num))
    do p = 1, ncalc
      i = st_matrix%pos_cell(p)
      low_num = st_matrix%low_ind(p-1) ; upp_num = st_matrix%upp_ind(p-1)
      do k = offind(i-1)+1, offind(i)
        offr = offrow(k)
        if (conn_side(k) == 1) then
          low_num = low_num + 1
          st_matrix%low_row(low_num) = st_matrix%cell_pos(offr)
          st_matrix%low_lupos(low_num) = k
        else if (conn_side(k) == 2) then
          upp_num = upp_num + 1
          st_matrix%upp_row(upp_num) = st_matrix%cell_pos(offr)
          st_matrix%upp_lupos(upp_num) = k
        end if
      end do
    end do

    ! -- The upper entry of the earlier own row that connects back to this row (0: halo row)
    do p = 1, ncalc
      do q = st_matrix%low_ind(p-1)+1, st_matrix%low_ind(p)
        offr = st_matrix%low_row(q) ; st_matrix%low_pair(q) = 0
        if (offr <= ncalc) then
          pair_num = 0
          do j = st_matrix%upp_ind(offr-1)+1, st_matrix%upp_ind(offr)
            if (st_matrix%upp_row(j) == p) then
              pair_num = pair_num + 1 ; st_matrix%low_pair(q) = j
            end if
          end do
          if (pair_num /= 1) then
            call write_err_stop("Multicolor order: a connection has no single connection back.")
          end if
        end if
      end do
    end do

  end subroutine make_mpi_color_conn

  subroutine precon_mpi_color_dilu(pre_ind, pre_inlu, st_matrix)
  !*********************************************************************************************
  ! precon_mpi_color_dilu -- Precondition mpi multicolor incomplete lu diagonal
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(in) :: pre_ind(:), pre_inlu(:)
    type(matrix_set), intent(in) :: st_matrix
    ! -- local
    integer(I4) :: i, k, c, h, p, q, offr
    real(DP) :: d_invk, d_floor, upp_val
    !-------------------------------------------------------------------------------------------
    !$omp parallel
    !$omp do private(p, q)
    do p = 1, ncalc
      dmat_color(p) = pre_ind(st_matrix%pos_cell(p))
      do q = st_matrix%low_ind(p-1)+1, st_matrix%low_ind(p)
        lmat_color(q) = pre_inlu(st_matrix%low_lupos(q))
      end do
      do q = st_matrix%upp_ind(p-1)+1, st_matrix%upp_ind(p)
        umat_color(q) = pre_inlu(st_matrix%upp_lupos(q))
      end do
    end do
    !$omp end do
    !$omp do private(i, k)
    do i = 1, ncalc
      do k = st_matrix%crs_index(1)%offind(i-1)+1, st_matrix%crs_index(1)%offind(i)
        lumat_dir(i,st_matrix%dir_conn(k)) = pre_inlu(k)
      end do
    end do
    !$omp end do
    !$omp end parallel
    do k = 1, FACE
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(lumat_dir(:,k))
    end do

    do c = 1, st_matrix%ncolor
      !$omp parallel do private(h, p, q, offr, d_invk, d_floor, upp_val)
      do h = st_matrix%color_ind(c-1)+1, st_matrix%color_ind(c)
        do p = st_matrix%column_ind(h-1)+1, st_matrix%column_ind(h)
          d_color(p) = dmat_color(p)
          do q = st_matrix%low_ind(p-1)+1, st_matrix%low_ind(p)
            offr = st_matrix%low_row(q)
            if (st_matrix%low_pair(q) /= 0) then
              upp_val = umat_color(st_matrix%low_pair(q))
            else
              upp_val = lumat_dir(offr,FACE+1-st_matrix%dir_conn(st_matrix%low_lupos(q)))
            end if
            d_invk = DONE/d_color(offr)
            d_color(p) = d_color(p) - lmat_color(q)*d_invk*upp_val
          end do
          if (st_ctrl%dilu_shift > DZERO) then
            d_floor = st_ctrl%dilu_shift*abs(dmat_color(p))
            if (abs(d_color(p)) < d_floor) then
              d_color(p) = sign(d_floor, dmat_color(p))
            end if
          end if
        end do
      end do
      !$omp end parallel do
      if (c < st_matrix%ncolor) then
        ! -- Send and Receive real vector value of a color order (color_rvect)
          call senrec_color_rvect(d_color, st_matrix%cell_pos)
      end if
    end do

  end subroutine precon_mpi_color_dilu

  subroutine solve_mpi_color_ilu(inrhs, outx, st_matrix)
  !*********************************************************************************************
  ! solve_mpi_color_ilu -- Solve mpi multicolor ilu factorization
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(in) :: inrhs(:)
    real(DP), intent(inout) :: outx(:)
    type(matrix_set), intent(in) :: st_matrix
    ! -- local
    integer(I4) :: c, h, p, q
    real(DP) :: temp_val
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(p)
    do p = 1, ncalc
      z_color(p) = inrhs(st_matrix%pos_cell(p))
    end do
    !$omp end parallel do

    ! Forward Substitution
    do c = 1, st_matrix%ncolor
      !$omp parallel do private(h, p, q, temp_val)
      do h = st_matrix%color_ind(c-1)+1, st_matrix%color_ind(c)
        do p = st_matrix%column_ind(h-1)+1, st_matrix%column_ind(h)
          temp_val = z_color(p)
          do q = st_matrix%low_ind(p-1)+1, st_matrix%low_ind(p)
            temp_val = temp_val - lmat_color(q)*z_color(st_matrix%low_row(q))
          end do
          z_color(p) = temp_val/d_color(p)
        end do
      end do
      !$omp end parallel do
      if (c < st_matrix%ncolor) then
        ! -- Send and Receive real vector value of a color order (color_rvect)
          call senrec_color_rvect(z_color, st_matrix%cell_pos)
      end if
    end do

    ! Backward Substitution
    do c = st_matrix%ncolor, 1, -1
      !$omp parallel do private(h, p, q, temp_val)
      do h = st_matrix%color_ind(c-1)+1, st_matrix%color_ind(c)
        do p = st_matrix%column_ind(h), st_matrix%column_ind(h-1)+1, -1
          temp_val = DZERO
          do q = st_matrix%upp_ind(p-1)+1, st_matrix%upp_ind(p)
            temp_val = temp_val + umat_color(q)*z_color(st_matrix%upp_row(q))
          end do
          z_color(p) = z_color(p) - temp_val/d_color(p)
        end do
      end do
      !$omp end parallel do
      if (c > 1) then
        ! -- Send and Receive real vector value of a color order (color_rvect)
          call senrec_color_rvect(z_color, st_matrix%cell_pos)
      end if
    end do

    !$omp parallel do private(p)
    do p = 1, ncalc
      outx(st_matrix%pos_cell(p)) = z_color(p)
    end do
    !$omp end parallel do

  end subroutine solve_mpi_color_ilu

  subroutine senrec_color_rvect(color_vec, cell_pos)
  !*********************************************************************************************
  ! senrec_color_rvect -- Send and Receive real vector value of a color order
  !*********************************************************************************************
    ! -- module

    ! -- inout
    real(DP), intent(inout) :: color_vec(:)
    integer(I4), intent(in) :: cell_pos(:)
    ! -- local
    integer(I4) :: j, k, jj, kk
    !-------------------------------------------------------------------------------------------
    do j = 1, send_cind(neib_mpi_totn)
      jj = send_citem(j)
      temp_outx(jj) = color_vec(cell_pos(jj))
    end do
    ! -- Send and Receive real vector value (rvectv)
      call senrec_rvectv(temp_outx)
    do k = 1, recv_cind(neib_mpi_totn)
      kk = recv_citem(k)
      color_vec(kk) = temp_outx(kk)
    end do

  end subroutine senrec_color_rvect

  subroutine check_mpimaxerr(change, unknow, abs_max_ch, max_un, max_ch)
  !*********************************************************************************************
  ! check_mpimaxerr -- Check mpi max error
  !*********************************************************************************************
    ! -- module
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use constval_module, only: DNOVAL
    use mpi_utility, only: mpimax_val
    ! -- inout
    real(DP), intent(in) :: change, unknow
    real(DP), intent(out) :: abs_max_ch, max_un, max_ch
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: pnum, wrank
    integer(I4) :: nan_flag, max_nan
    real(DP) :: mpimax_err, abs_unk
    !-------------------------------------------------------------------------------------------
    nan_flag = 0 ; abs_unk = DZERO
    if (ieee_is_nan(unknow)) then
      nan_flag = 1
    else if (ncalc > 0) then
      abs_unk = abs(unknow)
    end if
    ! -- MAX value for MPI (val)
      call mpimax_val(abs(change), "absolute change", mpimax_err)
    abs_max_ch = mpimax_err
    ! -- MAX value for MPI (val)
      call mpimax_val(abs_unk, "absolute unknown", mpimax_err)
    max_un = mpimax_err
    ! -- MAX value for MPI (val)
      call mpimax_val(nan_flag, "nan flag", max_nan)
    if (max_nan > 0) then
      max_un = transfer(-1_8, DZERO)
    end if

    pnum = 0 ; wrank = 0
    if (abs(change) == abs_max_ch) then
      pnum = st_mpi%rank
      max_ch = change
    else
      max_ch = DNOVAL
    end if

    ierr = 0
    call MPI_ALLREDUCE(pnum, wrank, 1, MPI_INTEGER, MPI_MAX, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Allreduce absolute change process.")
      end if
    end if

    call MPI_BCAST(max_ch, 1, MPI_REAL8, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change value.")
      end if
    end if

  end subroutine check_mpimaxerr

  subroutine bcast_convinfo(cval, cdmat, crhs, chead, vmax)
  !*********************************************************************************************
  ! bcast_convinfo -- Bcast converge information
  !*********************************************************************************************
    ! -- module

    ! -- inout
    character(*), intent(inout) :: cval
    real(DP), intent(inout) :: cdmat, crhs, chead, vmax
    ! -- local
    integer(I4) :: ierr
    integer(I4) :: pnum, wrank
    integer(I4) :: str_len
    !-------------------------------------------------------------------------------------------
    pnum = 0 ; wrank = 0
    if (len_trim(adjustl(cval)) /= 0) then
      pnum = st_mpi%rank
    end if

    ierr = 0
    call MPI_ALLREDUCE(pnum, wrank, 1, MPI_INTEGER, MPI_MAX, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Allreduce max absolute change process.")
      end if
    end if

    str_len = len_trim(cval)
    call MPI_BCAST(str_len, 1, MPI_INTEGER, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change grid length information.")
      end if
    end if

    if (st_mpi%rank /= wrank) then
      cval = ""
    end if
    call MPI_BCAST(cval, str_len, MPI_CHARACTER, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change grid information.")
      end if
    end if

    call MPI_BCAST(cdmat, 1, MPI_REAL8, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change diagonal information.")
      end if
    end if

    call MPI_BCAST(crhs, 1, MPI_REAL8, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change right hand information.")
      end if
    end if

    call MPI_BCAST(chead, 1, MPI_REAL8, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change maximun value information.")
      end if
    end if

    call MPI_BCAST(vmax, 1, MPI_REAL8, wrank, st_mpi%comm, ierr)
    if (ierr /= MPI_SUCCESS) then
      if (st_mpi%rank == 0) then
        call write_err_stop("Broadcast absolute change unknown value information.")
      end if
    end if

  end subroutine bcast_convinfo

end module mpi_solve

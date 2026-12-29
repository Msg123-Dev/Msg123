module linear_solution
  ! -- modules
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use kind_module, only: I4, DP
  use constval_module, only: BLOCKLEN, DZERO, DONE, DINFI, UROUND
  use types_module, only: kryl_set, amgt_set, matrix_set
  use utility_module, only: sum_block, st_mpi, write_err_stop, add_sum_block, gpu_now
  use initial_module, only: st_ctrl, st_schm
  use make_cell, only: st_geom
  use set_condition, only: st_hydr, st_bcnd
  use prep_calculation, only: st_time
  use check_simulation, only: check_insol
  use calc_simulation, only: calc_l2norm2, calc_resi
#ifdef MPI_MSG
  use mpi_utility, only: mpisum_val
  use mpi_solve, only: senrec_rvectv, precon_mpi_dilu, solve_mpi_ilu
  use mpi_solve, only: precon_mpi_color_dilu, solve_mpi_color_ilu
#endif

  implicit none
  private
  public :: allocate_krylov, allocate_amgalg, solve_linalg, calc_matvec, add_wellflow
  integer(I4), public :: in_iter

  ! -- local
  real(DP), parameter :: DIVERGE_RATIO = 1.00E+03_DP
  real(DP) :: bnorm, rnorm
  real(DP), allocatable :: dmat_color(:), lmat_color(:), umat_color(:), d_color(:), z_color(:)

  contains

  subroutine allocate_krylov(st_kryl, st_mat)
  !*********************************************************************************************
  ! allocate_krylov -- Allocate for krylov work vectors
  !*********************************************************************************************
    ! -- module
    ! -- inout
    type(kryl_set), intent(inout) :: st_kryl
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i, cell_num
    !-------------------------------------------------------------------------------------------
    allocate(st_kryl%resi(st_mat%nreg_num))
    allocate(st_kryl%d(st_mat%nreg_num), st_kryl%z(st_mat%nreg_num), st_kryl%p(st_mat%nreg_num))
    allocate(st_kryl%q(st_mat%nreg_num), st_kryl%v(st_mat%nreg_num))
    allocate(st_kryl%rs(st_mat%nreg_num), st_kryl%t(st_mat%nreg_num))
    allocate(st_kryl%x_rmin(st_mat%nreg_num))

    !$omp parallel do private(i)
    do i = 1, st_mat%nreg_num
      st_kryl%resi(i) = DZERO
      st_kryl%d(i) = DZERO ; st_kryl%z(i) = DZERO ; st_kryl%p(i) = DZERO
      st_kryl%q(i) = DZERO ; st_kryl%v(i) = DZERO
      st_kryl%rs(i) = DZERO ; st_kryl%t(i) = DZERO ; st_kryl%x_rmin(i) = DZERO
    end do
    !$omp end parallel do
    if (st_ctrl%dilu_type == 1) then
      if (st_mpi%totn == 1) then
        cell_num = st_mat%crs_index(1)%unknow
        ! -- Make multicolor order of cell columns (color_order)
          call make_color_order(cell_num, st_mat%crs_index(1)%offind,&
                                st_mat%crs_index(1)%offrow, st_mat%dir_conn, st_mat)
        ! -- Make multicolor connections of the lower and upper parts (color_conn)
          call make_color_conn(cell_num, st_mat%crs_index(1)%offind,&
                               st_mat%crs_index(1)%offrow, st_mat)
        allocate(dmat_color(cell_num), d_color(cell_num), z_color(cell_num))
        allocate(lmat_color(st_mat%low_ind(cell_num)))
        allocate(umat_color(st_mat%upp_ind(cell_num)))
#ifdef _OPENACC
        if (st_ctrl%precon_type == 0) then
          !$acc enter data copyin(st_kryl, st_mat)
          !$acc enter data copyin(st_kryl%resi, st_kryl%d, st_kryl%z, st_kryl%p, st_kryl%q,&
          !$acc   st_kryl%v, st_kryl%rs, st_kryl%t, st_kryl%x_rmin)
          !$acc enter data copyin(st_mat%crs_index, st_mat%array_var)
          !$acc enter data copyin(st_mat%crs_index(1)%offind, st_mat%crs_index(1)%offrow,&
          !$acc   st_mat%array_var(1)%dmat, st_mat%array_var(1)%lumat, st_mat%array_var(1)%rhs)
          !$acc enter data copyin(st_mat%pos_cell, st_mat%color_ind, st_mat%column_ind,&
          !$acc   st_mat%low_ind, st_mat%low_row, st_mat%low_lupos, st_mat%low_pair,&
          !$acc   st_mat%upp_ind, st_mat%upp_row, st_mat%upp_lupos)
          !$acc enter data create(dmat_color, lmat_color, umat_color, d_color, z_color,&
          !$acc   sum_block)
        end if
#endif
      end if
    end if

  end subroutine allocate_krylov

  subroutine allocate_amgalg(st_mat, st_amgt)
  !*********************************************************************************************
  ! allocate_amgalg -- Allocate for amg algebra
  !*********************************************************************************************
    ! -- module
    use set_condition, only: tconn_num
    ! -- inout
    type(matrix_set), intent(in) :: st_mat
    type(amgt_set), intent(inout) :: st_amgt
    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_amgt%tmp_diag(st_mat%nreg_num), st_amgt%tmp_x(st_mat%nreg_num))
    allocate(st_amgt%tmp_rhs(st_mat%nreg_num), st_amgt%tmp_resi(st_mat%nreg_num))
    allocate(st_amgt%tmp_rhs_coa(st_mat%nreg_num), st_amgt%tmp_corr(st_mat%nreg_num))
    allocate(st_amgt%tmp_lumat(tconn_num))
    allocate(st_amgt%save_rhs(st_mat%nreg_num), st_amgt%dilu_d(st_mat%nreg_num))
    allocate(st_amgt%smth_resi(st_mat%nreg_num), st_amgt%smth_corr(st_mat%nreg_num))

    !$omp parallel
    !$omp do private(i)
    do i = 1, st_mat%nreg_num
      st_amgt%tmp_diag(i) = DZERO ; st_amgt%tmp_x(i) = DZERO
      st_amgt%tmp_rhs(i) = DZERO ; st_amgt%tmp_resi(i) = DZERO
      st_amgt%tmp_rhs_coa(i) = DZERO ; st_amgt%tmp_corr(i) = DZERO
      st_amgt%smth_resi(i) = DZERO ; st_amgt%smth_corr(i) = DZERO
      st_amgt%save_rhs(i) = DZERO ; st_amgt%dilu_d(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, tconn_num
      st_amgt%tmp_lumat(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

  end subroutine allocate_amgalg

  subroutine solve_linalg(init_norm, inx, st_kryl, st_amgt, st_mat, last_norm)
  !*********************************************************************************************
  ! solve_linalg -- Solve linear algebra
  !*********************************************************************************************
    ! -- module
    ! -- inout
    real(DP), intent(in) :: init_norm
    real(DP), intent(inout) :: inx(:)
    type(kryl_set), intent(inout) :: st_kryl
    type(amgt_set), intent(inout) :: st_amgt
    type(matrix_set), intent(inout) :: st_mat
    real(DP), intent(out) :: last_norm
    ! -- local
    integer(I4) :: n
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, st_mat%nreg_num
      st_kryl%resi(n) = DZERO
    end do
    !$omp end parallel do

    bnorm = init_norm
    if (st_time%form_switch == 0) then
    ! -- Solve Preconditioned Conjugate Gradient method (pcg)
      call solve_pcg(1, inx, st_kryl, st_amgt, st_mat)
    else if (st_time%form_switch == 1) then
    ! -- Solve Preconditioned Bi-Conjugate Gradient Stabilized method (bicgs)
      call solve_bicgs(1, inx, st_kryl, st_amgt, st_mat)
    end if

    last_norm = rnorm

  end subroutine solve_linalg

  subroutine solve_pcg(level, inx, st_kryl, st_amgt, st_mat)
  !*********************************************************************************************
  ! solve_pcg -- Solve Preconditioned Conjugate Gradient method
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: level
    real(DP), intent(inout) :: inx(:)
    type(kryl_set), intent(inout) :: st_kryl
    type(amgt_set), intent(inout) :: st_amgt
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: n, b, d_size, lu_size, reg_size, block_num
    real(DP) :: sk, sk0, sk2, alpha, beta, rnorm_min
    real(DP) :: guard_nrm1, guard_nrm2, guard_scal
#ifdef MPI_MSG
    real(DP) :: sum_sk, sum_rnorm
    real(DP) :: send_val(3), recv_val(3)
#endif
    !-------------------------------------------------------------------------------------------
    d_size = st_mat%crs_index(level)%unknow
    lu_size = st_mat%crs_index(level)%lunum
    block_num = (d_size-1)/BLOCKLEN + 1
    reg_size = size(inx)

    sk = DZERO ; sk0 = DINFI ; sk2 = DZERO ; alpha = DZERO ; beta = DZERO ; rnorm_min = DINFI
    !$omp parallel
    !$omp do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, reg_size
      st_kryl%z(n) = DZERO ; st_kryl%p(n) = DZERO
      st_kryl%d(n) = st_mat%array_var(level)%dmat(n)
    end do
    !$omp end do
    !$omp do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, d_size
      st_kryl%q(n) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    ! -- Calculate residual (resi)
      call calc_resi(d_size, st_mat%crs_index(level)%offind, st_mat%crs_index(level)%offrow,&
                     st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat, inx,&
                     st_mat%array_var(level)%rhs, st_kryl%resi)
    if (level == 1 .and. st_schm%well_head_type == 2) then
      ! -- Add well flow between separate layers (wellflow)
        call add_wellflow(-DONE, inx, st_kryl%resi)
    end if

    if (st_ctrl%precon_type == 0) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. level == 1) then
        if (st_ctrl%dilu_type == 1) then
          ! -- Precondition mpi multicolor incomplete lu diagonal (mpi_color_dilu)
            call precon_mpi_color_dilu(st_mat%array_var(level)%dmat,&
                                       st_mat%array_var(level)%lumat, st_mat)
        else
          ! -- Preconditon mpi incomplete lu diagonal (mpi_dilu)
            call precon_mpi_dilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                                 st_mat%crs_index(1)%offrow, st_mat%dir_conn,&
                                 st_mat%left_offr, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_kryl%d)
        end if
      else if (st_ctrl%dilu_type == 1) then
        ! -- Precondition multicolor incomplete lu diagonal (color_dilu)
          call precon_color_dilu(d_size, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_mat)
      else
        ! -- Preconditon incomplete lu diagonal (dilu)
          call precon_dilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_mat%dir_conn,&
                           st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat,&
                           st_kryl%d)
      end if
#else
      if (st_ctrl%dilu_type == 1) then
        ! -- Precondition multicolor incomplete lu diagonal (color_dilu)
          call precon_color_dilu(d_size, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_mat)
      else
        ! -- Preconditon incomplete lu diagonal (dilu)
          call precon_dilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_mat%dir_conn,&
                           st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat,&
                           st_kryl%d)
      end if
#endif
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%d)
      end if
#endif
    end if

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Send and Receive real vector value (rvectv)
        call senrec_rvectv(st_kryl%resi)
    end if
#endif

    pcg_inter: do in_iter = 1, st_ctrl%maxinn_iter
      if (st_ctrl%precon_type == 0) then
#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. level == 1) then
          if (st_ctrl%dilu_type == 1) then
            ! -- Solve mpi multicolor ilu factorization (mpi_color_ilu)
              call solve_mpi_color_ilu(st_kryl%resi, st_mat, st_kryl%z)
          else
            ! -- Solve mpi ilu factorization (ilu)
              call solve_mpi_ilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                                 st_mat%crs_index(1)%offrow, st_mat%left_offr,&
                                 st_mat%right_offr, st_kryl%resi, st_kryl%d,&
                                 st_mat%array_var(level)%lumat, st_kryl%z)
          end if
        else if (st_ctrl%dilu_type == 1) then
          ! -- Solve multicolor ilu factorization (color_ilu)
            call solve_color_ilu(d_size, st_kryl%resi, st_mat, st_kryl%z)
        else
          ! -- Solve ilu factorization (ilu)
            call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_kryl%resi, st_kryl%d,&
                           st_mat%array_var(level)%lumat, st_kryl%z)
        end if
#else
        if (st_ctrl%dilu_type == 1) then
          ! -- Solve multicolor ilu factorization (color_ilu)
            call solve_color_ilu(d_size, st_kryl%resi, st_mat, st_kryl%z)
        else
          ! -- Solve ilu factorization (ilu)
            call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_kryl%resi, st_kryl%d,&
                           st_mat%array_var(level)%lumat, st_kryl%z)
        end if
#endif
      else if (st_ctrl%precon_type == 1) then
        ! -- Loop cycle for amg (amg)
          call loop_amg(level, st_kryl%resi, st_amgt, st_mat, st_kryl%z)
      end if

      !$omp parallel do private(b, n, sk)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(sk)
      do b = 1, block_num
        sk = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:sk)
#endif
        do n = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, d_size)
          sk = sk + st_kryl%resi(n)*st_kryl%z(n)
        end do
        sum_block(b,1) = sk
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      sk = add_sum_block(block_num, 1)

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(sk, "sk l2-norm", sum_sk)
        sk = sum_sk
      end if
#endif

      ! -- Exit when the cg recurrence breaks down (sk = sk0 = 0)
      if (sk == DZERO .and. sk0 == DZERO) then
        exit pcg_inter
      end if

      if (in_iter == 1) then
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, d_size
          st_kryl%p(n) = st_kryl%z(n)
        end do
        !$omp end parallel do
      else
        if (abs(sk0) < UROUND*abs(sk)) then
          sk0 = sign(max(abs(sk0), UROUND*abs(sk)), sk0)
        end if
        beta = sk/sk0
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, d_size
          st_kryl%p(n) = st_kryl%z(n) + beta*st_kryl%p(n)
        end do
        !$omp end parallel do
      end if

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%p)
      end if
#endif
      ! -- Calculate matrix-vector multiplication (matvec)
        call calc_matvec(d_size, st_mat%crs_index(level)%offind,&
                         st_mat%crs_index(level)%offrow, st_kryl%p,&
                         st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat, st_kryl%q)
      if (level == 1 .and. st_schm%well_head_type == 2) then
        ! -- Add well flow between separate layers (wellflow)
          call add_wellflow(DONE, st_kryl%p, st_kryl%q)
      end if

      !$omp parallel do private(b, n, sk2, guard_nrm1, guard_nrm2)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present)&
      !$acc   private(sk2, guard_nrm1, guard_nrm2)
      do b = 1, block_num
        sk2 = DZERO ; guard_nrm1 = DZERO ; guard_nrm2 = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:sk2, guard_nrm1, guard_nrm2)
#endif
        do n = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, d_size)
          sk2 = sk2 + st_kryl%p(n)*st_kryl%q(n)
          guard_nrm1 = guard_nrm1 + st_kryl%p(n)*st_kryl%p(n)
          guard_nrm2 = guard_nrm2 + st_kryl%q(n)*st_kryl%q(n)
        end do
        sum_block(b,1) = sk2 ; sum_block(b,2) = guard_nrm1 ; sum_block(b,3) = guard_nrm2
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      sk2 = add_sum_block(block_num, 1)
      guard_nrm1 = add_sum_block(block_num, 2) ; guard_nrm2 = add_sum_block(block_num, 3)

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        send_val(1) = sk2 ; send_val(2) = guard_nrm1 ; send_val(3) = guard_nrm2
        ! -- Sum value for MPI (val)
          call mpisum_val(send_val, "cg inner products", recv_val)
        sk2 = recv_val(1) ; guard_nrm1 = recv_val(2) ; guard_nrm2 = recv_val(3)
      end if
#endif

      guard_scal = sqrt(guard_nrm1*guard_nrm2)
      if (abs(sk2) < UROUND*guard_scal) then
        sk2 = sign(max(abs(sk2), UROUND*guard_scal), sk2)
      end if
      alpha = sk/sk2
      !$omp parallel do private(n)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do n = 1, d_size
        inx(n) = inx(n) + alpha*st_kryl%p(n)
        st_kryl%resi(n) = st_kryl%resi(n) - alpha*st_kryl%q(n)
      end do
      !$omp end parallel do

      ! -- Calculate l2norm square (l2norm2)
        call calc_l2norm2(st_mat%crs_index(level)%unknow, st_kryl%resi, rnorm)
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(rnorm, "residual l2-norm", sum_rnorm)
        rnorm = sum_rnorm
      end if
#endif
      ! -- Check inner solution (check_insol)
        call check_insol(bnorm, rnorm)

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%resi)
          call senrec_rvectv(inx)
      end if
#endif

      if (.not. st_time%conv_flag .and. rnorm < rnorm_min) then
        rnorm_min = rnorm
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, reg_size
          st_kryl%x_rmin(n) = inx(n)
        end do
        !$omp end parallel do
      end if

      if (st_time%conv_flag .or. in_iter == st_ctrl%maxinn_iter .or. ieee_is_nan(rnorm)) then
        exit pcg_inter
      else
        sk0 = sk
      end if

    end do pcg_inter

    if (.not. st_time%conv_flag .and. rnorm_min < DINFI .and.&
        (rnorm > DIVERGE_RATIO**2*rnorm_min .or. ieee_is_nan(rnorm))) then
      rnorm = rnorm_min
      !$omp parallel do private(n)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do n = 1, reg_size
        inx(n) = st_kryl%x_rmin(n)
      end do
      !$omp end parallel do
    end if

  end subroutine solve_pcg

  subroutine solve_bicgs(level, inx, st_kryl, st_amgt, st_mat)
  !*********************************************************************************************
  ! solve_bicgs -- Solve Preconditioned Bi-Conjugate Gradient Stabilized method
  !*********************************************************************************************
    ! -- module

    ! -- inout
    integer(I4), intent(in) :: level
    real(DP), intent(inout) :: inx(:)
    type(kryl_set), intent(inout) :: st_kryl
    type(amgt_set), intent(inout) :: st_amgt
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: n, b, d_size, lu_size, reg_size, block_num
    real(DP) :: sk, sk0, sk2, alpha, beta, bicgs_omega, ts, tt, rnorm_min
    real(DP) :: guard_nrm1, guard_nrm2, guard_scal
#ifdef MPI_MSG
    real(DP) :: send_val(3), recv_val(3)
#endif
#ifdef MPI_MSG
    real(DP) :: sum_sk, sum_rnorm
#endif
    !-------------------------------------------------------------------------------------------
    d_size = st_mat%crs_index(level)%unknow
    lu_size = st_mat%crs_index(level)%lunum
    block_num = (d_size-1)/BLOCKLEN + 1
    reg_size = size(inx)

    sk = DZERO ; sk0 = DINFI ; sk2 = DZERO ; alpha = DZERO ; beta = DZERO
    bicgs_omega = DONE ; ts = DZERO ; tt = DZERO ; rnorm_min = DINFI

    !$omp parallel
    !$omp do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, reg_size
      st_kryl%z(n) = DZERO ; st_kryl%p(n) = DZERO
      st_kryl%d(n) = st_mat%array_var(level)%dmat(n)
    end do
    !$omp end do
    !$omp do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, d_size
      st_kryl%v(n) = DZERO ; st_kryl%rs(n) = DZERO ; st_kryl%t(n) = DZERO
    end do
    !$omp end do
    !$omp end parallel

    ! -- Calculate residual (resi)
      call calc_resi(d_size, st_mat%crs_index(level)%offind, st_mat%crs_index(level)%offrow,&
                     st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat, inx,&
                     st_mat%array_var(level)%rhs, st_kryl%resi)
    if (level == 1 .and. st_schm%well_head_type == 2) then
      ! -- Add well flow between separate layers (wellflow)
        call add_wellflow(-DONE, inx, st_kryl%resi)
    end if

    if (st_ctrl%precon_type == 0) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. level == 1) then
        if (st_ctrl%dilu_type == 1) then
          ! -- Precondition mpi multicolor incomplete lu diagonal (mpi_color_dilu)
            call precon_mpi_color_dilu(st_mat%array_var(level)%dmat,&
                                       st_mat%array_var(level)%lumat, st_mat)
        else
          ! -- Preconditon mpi incomplete lu diagonal (mpi_dilu)
            call precon_mpi_dilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                                 st_mat%crs_index(1)%offrow, st_mat%dir_conn,&
                                 st_mat%left_offr, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_kryl%d)
        end if
      else if (st_ctrl%dilu_type == 1) then
        ! -- Precondition multicolor incomplete lu diagonal (color_dilu)
          call precon_color_dilu(d_size, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_mat)
      else
        ! -- Preconditon incomplete lu diagonal (dilu)
          call precon_dilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_mat%dir_conn,&
                           st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat,&
                           st_kryl%d)
      end if
#else
      if (st_ctrl%dilu_type == 1) then
        ! -- Precondition multicolor incomplete lu diagonal (color_dilu)
          call precon_color_dilu(d_size, st_mat%array_var(level)%dmat,&
                                 st_mat%array_var(level)%lumat, st_mat)
      else
        ! -- Preconditon incomplete lu diagonal (dilu)
          call precon_dilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_mat%dir_conn,&
                           st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat,&
                           st_kryl%d)
      end if
#endif
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%d)
      end if
#endif
    end if

    !$omp parallel do private(n)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do n = 1, d_size
      st_kryl%rs(n) = st_kryl%resi(n)
    end do
    !$omp end parallel do

    bicg_inter: do in_iter = 1, st_ctrl%maxinn_iter
      !$omp parallel do private(b, n, sk)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present) private(sk)
      do b = 1, block_num
        sk = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:sk)
#endif
        do n = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, d_size)
          sk = sk + st_kryl%resi(n)*st_kryl%rs(n)
        end do
        sum_block(b,1) = sk
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      sk = add_sum_block(block_num, 1)
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(sk, "sk l2-norm", sum_sk)
        sk = sum_sk
      end if
#endif

      ! -- Exit when the bicgstab recurrence breaks down (sk = sk0 = 0)
      if (sk == DZERO .and. sk0 == DZERO) then
        exit bicg_inter
      end if

      if (in_iter == 1) then
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, d_size
          st_kryl%p(n) = st_kryl%resi(n)
        end do
        !$omp end parallel do
      else
        if (abs(sk0) < UROUND*abs(sk)) then
          sk0 = sign(max(abs(sk0), UROUND*abs(sk)), sk0)
        end if
        if (abs(bicgs_omega) < UROUND) then
          bicgs_omega = sign(UROUND, bicgs_omega)
        end if
        beta = (sk/sk0)*(alpha/bicgs_omega)
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, d_size
          st_kryl%p(n) = st_kryl%resi(n) + beta*(st_kryl%p(n)-bicgs_omega*st_kryl%v(n))
        end do
        !$omp end parallel do
      end if
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%p)
      end if
#endif

      if (st_ctrl%precon_type == 0) then
#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. level == 1) then
          if (st_ctrl%dilu_type == 1) then
            ! -- Solve mpi multicolor ilu factorization (mpi_color_ilu)
              call solve_mpi_color_ilu(st_kryl%p, st_mat, st_kryl%z)
          else
            ! -- Solve mpi ilu factorization (ilu)
              call solve_mpi_ilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                                 st_mat%crs_index(1)%offrow, st_mat%left_offr,&
                                 st_mat%right_offr, st_kryl%p, st_kryl%d,&
                                 st_mat%array_var(level)%lumat, st_kryl%z)
          end if
        else if (st_ctrl%dilu_type == 1) then
          ! -- Solve multicolor ilu factorization (color_ilu)
            call solve_color_ilu(d_size, st_kryl%p, st_mat, st_kryl%z)
        else
          ! -- Solve ilu factorization (ilu)
            call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_kryl%p, st_kryl%d,&
                           st_mat%array_var(level)%lumat, st_kryl%z)
        end if
#else
        if (st_ctrl%dilu_type == 1) then
          ! -- Solve multicolor ilu factorization (color_ilu)
            call solve_color_ilu(d_size, st_kryl%p, st_mat, st_kryl%z)
        else
          ! -- Solve ilu factorization (ilu)
            call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_kryl%p, st_kryl%d,&
                           st_mat%array_var(level)%lumat, st_kryl%z)
        end if
#endif
      else if (st_ctrl%precon_type == 1) then
        ! -- Loop cycle for amg (amg)
          call loop_amg(level, st_kryl%p, st_amgt, st_mat, st_kryl%z)
      end if

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%z)
      end if
#endif

      ! -- Calculate matrix-vector multiplication (matvec)
        call calc_matvec(d_size, st_mat%crs_index(level)%offind,&
                         st_mat%crs_index(level)%offrow, st_kryl%z,&
                         st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat, st_kryl%v)
      if (level == 1 .and. st_schm%well_head_type == 2) then
        ! -- Add well flow between separate layers (wellflow)
          call add_wellflow(DONE, st_kryl%z, st_kryl%v)
      end if

      !$omp parallel do private(b, n, sk2, guard_nrm1, guard_nrm2)
      !$acc parallel loop gang vector_length(128) if(gpu_now) default(present)&
      !$acc   private(sk2, guard_nrm1, guard_nrm2)
      do b = 1, block_num
        sk2 = DZERO ; guard_nrm1 = DZERO ; guard_nrm2 = DZERO
#ifdef ACC_ORDERED_SUM
        !$acc loop seq
#else
        !$acc loop vector reduction(+:sk2, guard_nrm1, guard_nrm2)
#endif
        do n = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, d_size)
          sk2 = sk2 + st_kryl%v(n)*st_kryl%rs(n)
          guard_nrm1 = guard_nrm1 + st_kryl%v(n)*st_kryl%v(n)
          guard_nrm2 = guard_nrm2 + st_kryl%rs(n)*st_kryl%rs(n)
        end do
        sum_block(b,1) = sk2 ; sum_block(b,2) = guard_nrm1 ; sum_block(b,3) = guard_nrm2
      end do
      !$omp end parallel do
      !$acc update self(sum_block) if(gpu_now)
      sk2 = add_sum_block(block_num, 1)
      guard_nrm1 = add_sum_block(block_num, 2) ; guard_nrm2 = add_sum_block(block_num, 3)
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        send_val(1) = sk2 ; send_val(2) = guard_nrm1 ; send_val(3) = guard_nrm2
        ! -- Sum value for MPI (val)
          call mpisum_val(send_val, "bicgs inner products", recv_val)
        sk2 = recv_val(1) ; guard_nrm1 = recv_val(2) ; guard_nrm2 = recv_val(3)
      end if
#endif
      guard_scal = sqrt(guard_nrm1*guard_nrm2)
      if (abs(sk2) < UROUND*guard_scal) then
        sk2 = sign(max(abs(sk2), UROUND*guard_scal), sk2)
      end if
      alpha = sk/sk2

      !$omp parallel do private(n)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do n = 1, d_size
        inx(n) = inx(n) + alpha*st_kryl%z(n)
        st_kryl%resi(n) = st_kryl%resi(n) - alpha*st_kryl%v(n)
      end do
      !$omp end parallel do

      ! -- Calculate l2norm square (l2norm2)
        call calc_l2norm2(st_mat%crs_index(level)%unknow, st_kryl%resi, rnorm)
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Sum value for MPI (val)
          call mpisum_val(rnorm, "residual l2-norm", sum_rnorm)
        rnorm = sum_rnorm
      end if
#endif
      ! -- Check inner solution (check_insol)
        call check_insol(bnorm, rnorm)

#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_kryl%resi)
          call senrec_rvectv(inx)
      end if
#endif

      if (.not. st_time%conv_flag .and. rnorm < rnorm_min) then
        rnorm_min = rnorm
        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, reg_size
          st_kryl%x_rmin(n) = inx(n)
        end do
        !$omp end parallel do
      end if

      if (st_time%conv_flag .or. ieee_is_nan(rnorm)) then
        exit bicg_inter
      else
        if (st_ctrl%precon_type == 0) then
#ifdef MPI_MSG
          if (st_mpi%totn /= 1 .and. level == 1) then
            if (st_ctrl%dilu_type == 1) then
              ! -- Solve mpi multicolor ilu factorization (mpi_color_ilu)
                call solve_mpi_color_ilu(st_kryl%resi, st_mat, st_kryl%z)
            else
              ! -- Solve mpi ilu factorization (ilu)
                call solve_mpi_ilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                                   st_mat%crs_index(1)%offrow, st_mat%left_offr,&
                                   st_mat%right_offr, st_kryl%resi, st_kryl%d,&
                                   st_mat%array_var(level)%lumat, st_kryl%z)
            end if
          else if (st_ctrl%dilu_type == 1) then
            ! -- Solve multicolor ilu factorization (color_ilu)
              call solve_color_ilu(d_size, st_kryl%resi, st_mat, st_kryl%z)
          else
            ! -- Solve ilu factorization (ilu)
              call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                             st_mat%crs_index(level)%offrow, st_kryl%resi, st_kryl%d,&
                             st_mat%array_var(level)%lumat, st_kryl%z)
          end if
#else
          if (st_ctrl%dilu_type == 1) then
            ! -- Solve multicolor ilu factorization (color_ilu)
              call solve_color_ilu(d_size, st_kryl%resi, st_mat, st_kryl%z)
          else
            ! -- Solve ilu factorization (ilu)
              call solve_ilu(d_size, st_mat%crs_index(level)%offind,&
                             st_mat%crs_index(level)%offrow, st_kryl%resi, st_kryl%d,&
                             st_mat%array_var(level)%lumat, st_kryl%z)
          end if
#endif
        else if (st_ctrl%precon_type == 1) then
        ! -- Loop cycle for amg (amg)
          call loop_amg(level, st_kryl%resi, st_amgt, st_mat, st_kryl%z)
        end if

#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_kryl%z)
        end if
#endif

        ! -- Calculate matrix-vector multiplication (matvec)
          call calc_matvec(d_size, st_mat%crs_index(level)%offind,&
                           st_mat%crs_index(level)%offrow, st_kryl%z,&
                           st_mat%array_var(level)%dmat, st_mat%array_var(level)%lumat,&
                           st_kryl%t)
        if (level == 1 .and. st_schm%well_head_type == 2) then
          ! -- Add well flow between separate layers (wellflow)
            call add_wellflow(DONE, st_kryl%z, st_kryl%t)
        end if

        !$omp parallel do private(b, n, ts, tt, guard_nrm1)
        !$acc parallel loop gang vector_length(128) if(gpu_now) default(present)&
        !$acc   private(ts, tt, guard_nrm1)
        do b = 1, block_num
          ts = DZERO ; tt = DZERO ; guard_nrm1 = DZERO
#ifdef ACC_ORDERED_SUM
          !$acc loop seq
#else
          !$acc loop vector reduction(+:ts, tt, guard_nrm1)
#endif
          do n = (b-1)*BLOCKLEN+1, min(b*BLOCKLEN, d_size)
            ts = ts + st_kryl%t(n)*st_kryl%resi(n)
            tt = tt + st_kryl%t(n)*st_kryl%t(n)
            guard_nrm1 = guard_nrm1 + st_kryl%resi(n)*st_kryl%resi(n)
          end do
          sum_block(b,1) = ts ; sum_block(b,2) = tt ; sum_block(b,3) = guard_nrm1
        end do
        !$omp end parallel do
        !$acc update self(sum_block) if(gpu_now)
        ts = add_sum_block(block_num, 1) ; tt = add_sum_block(block_num, 2)
        guard_nrm1 = add_sum_block(block_num, 3)

#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          send_val(1) = ts ; send_val(2) = tt ; send_val(3) = guard_nrm1
          ! -- Sum value for MPI (val)
            call mpisum_val(send_val, "bicgs omega products", recv_val)
          ts = recv_val(1) ; tt = recv_val(2) ; guard_nrm1 = recv_val(3)
        end if
#endif

        guard_scal = sqrt(tt*guard_nrm1)
        if (abs(tt) < UROUND*guard_scal) then
          tt = sign(max(abs(tt), UROUND*guard_scal), tt)
        end if
        bicgs_omega = ts/tt

        !$omp parallel do private(n)
        !$acc parallel loop gang vector if(gpu_now) default(present)
        do n = 1, d_size
          inx(n) = inx(n) + bicgs_omega*st_kryl%z(n)
          st_kryl%resi(n) = st_kryl%resi(n) - bicgs_omega*st_kryl%t(n)
        end do
        !$omp end parallel do

        ! -- Calculate l2norm square (l2norm2)
          call calc_l2norm2(st_mat%crs_index(level)%unknow, st_kryl%resi, rnorm)
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Sum value for MPI (val)
            call mpisum_val(rnorm, "residual l2-norm", sum_rnorm)
          rnorm = sum_rnorm
        end if
#endif
        ! -- Check inner solution (check_insol)
          call check_insol(bnorm, rnorm)

#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_kryl%resi)
            call senrec_rvectv(inx)
        end if
#endif

        if (.not. st_time%conv_flag .and. rnorm < rnorm_min) then
          rnorm_min = rnorm
          !$omp parallel do private(n)
          !$acc parallel loop gang vector if(gpu_now) default(present)
          do n = 1, reg_size
            st_kryl%x_rmin(n) = inx(n)
          end do
          !$omp end parallel do
        end if

        if (st_time%conv_flag .or. in_iter == st_ctrl%maxinn_iter .or. ieee_is_nan(rnorm)) then
          exit bicg_inter
        else
          sk0 = sk
        end if
      end if

    end do bicg_inter

    if (.not. st_time%conv_flag .and. rnorm_min < DINFI .and.&
        (rnorm > DIVERGE_RATIO**2*rnorm_min .or. ieee_is_nan(rnorm))) then
      rnorm = rnorm_min
      !$omp parallel do private(n)
      !$acc parallel loop gang vector if(gpu_now) default(present)
      do n = 1, reg_size
        inx(n) = st_kryl%x_rmin(n)
      end do
      !$omp end parallel do
    end if

  end subroutine solve_bicgs

  subroutine loop_amg(alevel, r, st_amgt, st_mat, e)
  !*********************************************************************************************
  ! loop_amg -- Loop cycle for amg
  !*********************************************************************************************
    ! -- module
    ! -- inout
    integer(I4), intent(in) :: alevel
    real(DP), intent(in) :: r(:)
    type(amgt_set), intent(inout) :: st_amgt
    type(matrix_set), intent(inout) :: st_mat
    real(DP), intent(out) :: e(:)
    ! -- local
    integer(I4) :: i, j, k, d_size, lu_size, reg_size
    integer(I4) :: mgd_size, mgreg_size, lu_max
    integer(I4) :: v_iter, vlevel, ncoa, nfin
    integer(I4) :: rst, ren, pst, pen
    !-------------------------------------------------------------------------------------------
    mgd_size = st_mat%crs_index(alevel)%unknow
    mgreg_size = size(st_mat%array_var(alevel)%x)
    lu_max = maxval(st_mat%crs_index(alevel:st_ctrl%nlevel)%lunum)
    if (lu_max > size(st_amgt%tmp_lumat)) then
      deallocate(st_amgt%tmp_lumat)
      allocate(st_amgt%tmp_lumat(lu_max))
    end if
    !$omp parallel
    !$omp do private(i)
    do i = 1, mgd_size
      st_mat%array_var(alevel)%x(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, mgreg_size
      st_amgt%save_rhs(i) = st_mat%array_var(alevel)%rhs(i)
      st_mat%array_var(alevel)%rhs(i) = r(i)
      st_amgt%dilu_d(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Preconditon mpi incomplete lu diagonal (mpi_dilu)
        call precon_mpi_dilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                             st_mat%crs_index(1)%offrow, st_mat%dir_conn,&
                             st_mat%left_offr, st_mat%array_var(alevel)%dmat,&
                             st_mat%array_var(alevel)%lumat, st_amgt%dilu_d)
    else
      ! -- Preconditon incomplete lu diagonal (dilu)
        call precon_dilu(mgd_size, st_mat%crs_index(alevel)%offind,&
                         st_mat%crs_index(alevel)%offrow, st_mat%dir_conn,&
                         st_mat%array_var(alevel)%dmat, st_mat%array_var(alevel)%lumat,&
                         st_amgt%dilu_d)
    end if
    if (st_mpi%totn /= 1) then
      call senrec_rvectv(st_amgt%dilu_d)
    end if
#else
    ! -- Preconditon incomplete lu diagonal (dilu)
      call precon_dilu(mgd_size, st_mat%crs_index(alevel)%offind,&
                       st_mat%crs_index(alevel)%offrow, st_mat%dir_conn,&
                       st_mat%array_var(alevel)%dmat, st_mat%array_var(alevel)%lumat,&
                       st_amgt%dilu_d)
#endif

    do v_iter = 1, st_ctrl%maxvcy_iter  ! V-cycle loop
      do vlevel = alevel, st_ctrl%nlevel-1

        d_size = st_mat%crs_index(vlevel)%unknow
        lu_size = st_mat%crs_index(vlevel)%lunum
        reg_size = size(st_mat%array_var(vlevel)%x)
        !$omp parallel
        !$omp do private(i)
        do i = 1, reg_size
          st_amgt%tmp_diag(i) = st_mat%array_var(vlevel)%dmat(i)
          st_amgt%tmp_x(i) = st_mat%array_var(vlevel)%x(i)
          st_amgt%tmp_rhs(i) = st_mat%array_var(vlevel)%rhs(i)
          st_amgt%tmp_resi(i) = DZERO
        end do
        !$omp end do
        !$omp do private(i)
        do i = 1, lu_size
          st_amgt%tmp_lumat(i) = st_mat%array_var(vlevel)%lumat(i)
        end do
        !$omp end do
        !$omp end parallel

#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. vlevel == alevel) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_amgt%tmp_x(1:reg_size))
            call senrec_rvectv(st_amgt%tmp_rhs(1:reg_size))
        end if
#endif
        ! -- Smooth by dilu (smooth)
          call smooth_amg(vlevel, d_size, lu_size, reg_size, alevel, st_mat, st_amgt)

        st_mat%array_var(vlevel)%x(:) = st_amgt%tmp_x(1:reg_size)

        ! -- Calculate residual
          call calc_resi(d_size, st_mat%crs_index(vlevel)%offind,&
                         st_mat%crs_index(vlevel)%offrow, st_amgt%tmp_diag(1:reg_size),&
                         st_amgt%tmp_lumat(1:lu_size), st_amgt%tmp_x(1:reg_size),&
                         st_amgt%tmp_rhs(1:reg_size), st_amgt%tmp_resi(1:reg_size))

#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. vlevel == alevel) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_amgt%tmp_resi(1:reg_size))
        end if
#endif

        ncoa = st_mat%crs_index(vlevel+1)%unknow
        !$omp parallel
        !$omp do private(i)
        do i = 1, ncoa
          st_amgt%tmp_rhs_coa(i) = DZERO
        end do
        !$omp end do
        !$omp do private(i, j, k, rst, ren)
        do i = 1, ncoa
          rst = st_mat%res_var(vlevel+1)%rindex(i-1) + 1
          ren = st_mat%res_var(vlevel+1)%rindex(i)
          do k = rst, ren
            j = st_mat%res_var(vlevel+1)%roffrow(k)
            st_amgt%tmp_rhs_coa(i) = st_amgt%tmp_rhs_coa(i)&
                                     + st_mat%res_var(vlevel+1)%rval(k)*st_amgt%tmp_resi(j)
          end do
          st_mat%array_var(vlevel+1)%rhs(i) = st_amgt%tmp_rhs_coa(i)
        end do
        !$omp end do

        !$omp do private(i)
        do i = 1, ncoa
          st_mat%array_var(vlevel+1)%x(i) = DZERO
        end do
        !$omp end do
        !$omp end parallel
      end do

      d_size = st_mat%crs_index(st_ctrl%nlevel)%unknow
      lu_size = st_mat%crs_index(st_ctrl%nlevel)%lunum
      reg_size = size(st_mat%array_var(st_ctrl%nlevel)%x)

      !$omp parallel
      !$omp do private(i)
      do i = 1, d_size
        st_amgt%tmp_diag(i) = st_mat%array_var(st_ctrl%nlevel)%dmat(i)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, lu_size
        st_amgt%tmp_lumat(i) = st_mat%array_var(st_ctrl%nlevel)%lumat(i)
      end do
      !$omp end do
      !$omp do private(i)
      do i = 1, reg_size
        st_amgt%tmp_x(i) = st_mat%array_var(st_ctrl%nlevel)%x(i)
        st_amgt%tmp_rhs(i) = st_mat%array_var(st_ctrl%nlevel)%rhs(i)
      end do
      !$omp end do
      if (st_ctrl%nlevel == alevel) then
        !$omp do private(i)
        do i = 1, d_size
          st_amgt%tmp_diag(i) = st_amgt%dilu_d(i)
        end do
        !$omp end do
      end if
      !$omp end parallel

#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. st_ctrl%nlevel == alevel) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_amgt%tmp_x(1:reg_size))
          call senrec_rvectv(st_amgt%tmp_rhs(1:reg_size))
      end if
      if (st_mpi%totn /= 1 .and. st_ctrl%nlevel == alevel) then
        ! -- Solve mpi ilu factorization (ilu)
          call solve_mpi_ilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                             st_mat%crs_index(1)%offrow, st_mat%left_offr, st_mat%right_offr,&
                             st_amgt%tmp_rhs(1:reg_size), st_amgt%tmp_diag(1:d_size),&
                             st_amgt%tmp_lumat(1:lu_size), st_amgt%tmp_x(1:reg_size))
      else
        ! -- Solve ilu factorization (ilu)
          call solve_ilu(d_size, st_mat%crs_index(st_ctrl%nlevel)%offind,&
                         st_mat%crs_index(st_ctrl%nlevel)%offrow,&
                         st_amgt%tmp_rhs(1:reg_size), st_amgt%tmp_diag(1:d_size),&
                         st_amgt%tmp_lumat(1:lu_size), st_amgt%tmp_x(1:reg_size))
      end if
#else
        ! -- Solve ilu factorization (ilu)
        call solve_ilu(d_size, st_mat%crs_index(st_ctrl%nlevel)%offind,&
                       st_mat%crs_index(st_ctrl%nlevel)%offrow, st_amgt%tmp_rhs(1:reg_size),&
                       st_amgt%tmp_diag(1:d_size), st_amgt%tmp_lumat(1:lu_size),&
                       st_amgt%tmp_x(1:reg_size))
#endif

#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. st_ctrl%nlevel == alevel) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_amgt%tmp_x(1:reg_size))
      end if
#endif
      st_mat%array_var(st_ctrl%nlevel)%x(:) = st_amgt%tmp_x(1:reg_size)

      do vlevel = st_ctrl%nlevel-1, alevel, -1
        nfin = st_mat%crs_index(vlevel)%unknow
        !$omp parallel
        !$omp do private(i)
        do i = 1, nfin
          st_amgt%tmp_corr(i) = DZERO
        end do
        !$omp end do
        !$omp do private(i, j, k, pst, pen)
        do i = 1, nfin
          pst = st_mat%pro_var(vlevel+1)%pindex(i-1) + 1
          pen = st_mat%pro_var(vlevel+1)%pindex(i)
          do k = pst, pen
            j = st_mat%pro_var(vlevel+1)%poffrow(k)
            st_amgt%tmp_corr(i) = st_amgt%tmp_corr(i) + st_mat%pro_var(vlevel+1)%pval(k)&
                                  *st_mat%array_var(vlevel+1)%x(j)
          end do
          st_mat%array_var(vlevel)%x(i) = st_mat%array_var(vlevel)%x(i) + st_amgt%tmp_corr(i)
        end do
        !$omp end do
        !$omp end parallel

        d_size = st_mat%crs_index(vlevel)%unknow
        lu_size = st_mat%crs_index(vlevel)%lunum
        reg_size = size(st_mat%array_var(vlevel)%x)

        !$omp parallel
        !$omp do private(i)
        do i = 1, reg_size
          st_amgt%tmp_diag(i) = st_mat%array_var(vlevel)%dmat(i)
          st_amgt%tmp_x(i) = st_mat%array_var(vlevel)%x(i)
          st_amgt%tmp_rhs(i) = st_mat%array_var(vlevel)%rhs(i)
        end do
        !$omp end do
        !$omp do private(i)
        do i = 1, lu_size
          st_amgt%tmp_lumat(i) = st_mat%array_var(vlevel)%lumat(i)
        end do
        !$omp end do
        !$omp end parallel

#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. vlevel == alevel) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_amgt%tmp_x(1:reg_size))
            call senrec_rvectv(st_amgt%tmp_rhs(1:reg_size))
        end if
#endif
        ! -- Smooth by dilu (smooth)
          call smooth_amg(vlevel, d_size, lu_size, reg_size, alevel, st_mat, st_amgt)

        st_mat%array_var(vlevel)%x(:) = st_amgt%tmp_x(1:reg_size)
        st_mat%array_var(vlevel)%rhs(:) = st_amgt%tmp_rhs(1:reg_size)

#ifdef MPI_MSG
        if (st_mpi%totn /= 1 .and. vlevel == alevel) then
          ! -- Send and Receive real vector value (rvectv)
            call senrec_rvectv(st_mat%array_var(vlevel)%x)
            call senrec_rvectv(st_mat%array_var(vlevel)%rhs)
        end if
#endif

      end do
    end do

    !$omp parallel
    !$omp do private(i)
    do i = 1, mgd_size
      e(i) = st_mat%array_var(alevel)%x(i)
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, mgreg_size
      st_mat%array_var(alevel)%rhs(i) = st_amgt%save_rhs(i)
    end do
    !$omp end do
    !$omp end parallel


  end subroutine loop_amg

  subroutine precon_dilu(npre, offind, offrow, dir_conn, pre_ind, pre_inlu, pre_d)
  !*********************************************************************************************
  ! precon_dilu -- Preconditon incomplete lu diagonal
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: npre
    integer(I4), intent(in) :: offind(0:), offrow(:), dir_conn(:)
    real(DP), intent(in) :: pre_ind(:), pre_inlu(:)
    real(DP), intent(inout) :: pre_d(:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: off_sta, off_end, off_sta2, off_end2
    integer(I4) :: offr, offr2
    real(DP) :: d_invk, d_floor
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, npre
      pre_d(i) = pre_ind(i)
    end do
    !$omp end parallel do
    do i = 1, npre
      off_sta = offind(i-1) + 1
      off_end = offind(i)
      do k = off_sta, off_end
        offr = offrow(k)
        if (3 >= dir_conn(k)) then
          d_invk = DONE/pre_d(offr)
          off_sta2 = offind(offr-1) + 1
          off_end2 = offind(offr)
          do j = off_sta2, off_end2
            offr2 = offrow(j)
            if (3 < dir_conn(j)) then
              if (offr2 == i) then
                pre_d(i) = pre_d(i) - pre_inlu(k)*d_invk*pre_inlu(j)
              end if
            end if
          end do
        end if
      end do
      if (st_ctrl%dilu_shift > DZERO) then
        d_floor = st_ctrl%dilu_shift*abs(pre_ind(i))
        if (abs(pre_d(i)) < d_floor .or. pre_d(i)*pre_ind(i) < DZERO) then
          pre_d(i) = sign(max(abs(pre_d(i)), d_floor), pre_ind(i))
        end if
      end if
    end do

  end subroutine precon_dilu

  subroutine smooth_amg(smth_level, ns_size, nlu_size, nreg_size, alevel, st_mat, st_amgt)
  !*********************************************************************************************
  ! smooth_amg -- Smooth for AMG
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: smth_level, ns_size, nlu_size, nreg_size, alevel
    type(matrix_set), intent(in) :: st_mat
    type(amgt_set), intent(inout) :: st_amgt
    ! -- local
    integer(I4) :: i, sweep
    !-------------------------------------------------------------------------------------------
    do sweep = 1, st_ctrl%max_sweep
      ! -- Calculate residual (resi)
        call calc_resi(ns_size, st_mat%crs_index(smth_level)%offind,&
                       st_mat%crs_index(smth_level)%offrow, st_amgt%tmp_diag(1:nreg_size),&
                       st_amgt%tmp_lumat(1:nlu_size), st_amgt%tmp_x(1:nreg_size),&
                       st_amgt%tmp_rhs(1:nreg_size), st_amgt%smth_resi(1:nreg_size))
#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. smth_level == alevel) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_amgt%smth_resi(1:nreg_size))
        ! -- Solve mpi ilu factorization (ilu)
          call solve_mpi_ilu(st_mat%nreg_num, st_mat%crs_index(1)%offind,&
                             st_mat%crs_index(1)%offrow, st_mat%left_offr, st_mat%right_offr,&
                             st_amgt%smth_resi(1:nreg_size), st_amgt%dilu_d(1:nreg_size),&
                             st_amgt%tmp_lumat(1:nlu_size), st_amgt%smth_corr(1:nreg_size))
      else if (smth_level == alevel) then
#else
      if (smth_level == alevel) then
#endif
        ! -- Solve ilu factorization (ilu)
          call solve_ilu(ns_size, st_mat%crs_index(smth_level)%offind,&
                         st_mat%crs_index(smth_level)%offrow,&
                         st_amgt%smth_resi(1:nreg_size), st_amgt%dilu_d(1:ns_size),&
                         st_amgt%tmp_lumat(1:nlu_size), st_amgt%smth_corr(1:nreg_size))
      else
        ! -- Solve ilu factorization (ilu)
          call solve_ilu(ns_size, st_mat%crs_index(smth_level)%offind,&
                         st_mat%crs_index(smth_level)%offrow,&
                         st_amgt%smth_resi(1:nreg_size), st_amgt%tmp_diag(1:ns_size),&
                         st_amgt%tmp_lumat(1:nlu_size), st_amgt%smth_corr(1:nreg_size))
      end if
      !$omp parallel do private(i)
      do i = 1, ns_size
        st_amgt%tmp_x(i) = st_amgt%tmp_x(i) + st_amgt%smth_corr(i)
      end do
      !$omp end parallel do
#ifdef MPI_MSG
      if (st_mpi%totn /= 1 .and. smth_level == alevel) then
        ! -- Send and Receive real vector value (rvectv)
          call senrec_rvectv(st_amgt%tmp_x(1:nreg_size))
      end if
#endif
    end do

  end subroutine smooth_amg

  subroutine solve_ilu(npre, offind, offrow, inrhs, indmat, inlumat, outx)
  !*********************************************************************************************
  ! solve_ilu -- Solve ilu factorization
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: npre
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: inrhs(:), indmat(:), inlumat(:)
    real(DP), intent(out) :: outx(:)
    ! -- local
    integer(I4) :: i, k
    integer(I4) :: off_sta, off_end, offr
    real(DP) :: temp_outx
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i)
    do i = 1, npre
      outx(i) = inrhs(i)
    end do
    !$omp end parallel do

    ! Forward Substitution
    do i = 1, npre
      temp_outx = outx(i)
      off_sta = offind(i-1) + 1
      off_end = offind(i)
      do k = off_sta, off_end
        offr = offrow(k)
        if (offr < i) then
          temp_outx = temp_outx - inlumat(k)*outx(offr)
        end if
      end do
      outx(i) = temp_outx/indmat(i)
    end do

    ! Backward Substitution
    do i = npre, 1, -1
      temp_outx = DZERO
      off_sta = offind(i-1) + 1
      off_end = offind(i)
      do k = off_sta, off_end
        offr = offrow(k)
        if (offr > i) then
          temp_outx = temp_outx + inlumat(k)*outx(offr)
        end if
      end do
      outx(i) = outx(i) - temp_outx/indmat(i)
    end do

  end subroutine solve_ilu

  subroutine make_color_order(npre, offind, offrow, dir_conn, st_mat)
  !*********************************************************************************************
  ! make_color_order -- Make multicolor order of cell columns
  !*********************************************************************************************
    ! -- modules
    use utility_module, only: write_logf

    ! -- inout
    integer(I4), intent(in) :: npre
    integer(I4), intent(in) :: offind(0:), offrow(:), dir_conn(:)
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: i, j, k, h, g, c, p, q, adj_num, column_num, level_num, start, adj_min
    integer(I4) :: done_num, head, tail, cmin, cmax
    integer(I4), allocatable :: up_cell(:), down_cell(:), cell_column(:), column_top(:)
    integer(I4), allocatable :: list_ind(:), cell_list(:), column_color(:), column_order(:)
    integer(I4), allocatable :: column_level(:), column_queue(:), column_mark(:)
    integer(I4), allocatable :: adj_ind(:), adj_column(:), color_fill(:)
    character(200) :: log_line
    !-------------------------------------------------------------------------------------------
    allocate(up_cell(npre), down_cell(npre), cell_column(npre), cell_list(npre))
    do i = 1, npre
      up_cell(i) = 0 ; down_cell(i) = 0 ; cell_column(i) = 0 ; cell_list(i) = 0
    end do
    do i = 1, npre
      do k = offind(i-1)+1, offind(i)
        if (offrow(k) > npre) then
          call write_err_stop("Multicolor order: a connection is out of the calculation cells.")
        end if
        if (dir_conn(k) == 1) then
          up_cell(i) = offrow(k)
        else if (dir_conn(k) == 6) then
          down_cell(i) = offrow(k)
        end if
      end do
    end do
    do i = 1, npre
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
    do i = 1, npre
      if (up_cell(i) == 0) then
        column_num = column_num + 1
      end if
    end do
    allocate(column_top(column_num), list_ind(0:column_num), column_color(column_num))
    allocate(column_order(column_num), column_mark(column_num))
    h = 0
    do i = 1, npre
      if (up_cell(i) == 0) then
        h = h + 1 ; column_top(h) = i
      end if
    end do
    p = 0 ; list_ind(0) = 0
    do h = 1, column_num
      i = column_top(h)
      do while (i /= 0)
        p = p + 1
        if (p > npre) then
          call write_err_stop("Multicolor order: a column does not end.")
        end if
        cell_list(p) = i ; cell_column(i) = h
        i = down_cell(i)
      end do
      list_ind(h) = p
    end do
    if (p /= npre) then
      call write_err_stop("Multicolor order: some cells are not in a column.")
    end if

    ! -- Neighbor columns
    allocate(adj_ind(0:column_num), column_level(column_num), column_queue(column_num))
    do h = 1, column_num
      column_mark(h) = 0 ; column_level(h) = 0
    end do
    adj_ind(0) = 0
    do h = 1, column_num
      adj_num = 0
      do p = list_ind(h-1)+1, list_ind(h)
        i = cell_list(p)
        do k = offind(i-1)+1, offind(i)
          g = cell_column(offrow(k))
          if (g /= h) then
            if (column_mark(g) /= h) then
              column_mark(g) = h ; adj_num = adj_num + 1
            end if
          end if
        end do
      end do
      adj_ind(h) = adj_ind(h-1) + adj_num
    end do
    allocate(adj_column(adj_ind(column_num)))
    do h = 1, column_num
      column_mark(h) = 0
    end do
    do h = 1, column_num
      adj_num = adj_ind(h-1)
      do p = list_ind(h-1)+1, list_ind(h)
        i = cell_list(p)
        do k = offind(i-1)+1, offind(i)
          g = cell_column(offrow(k))
          if (g /= h) then
            if (column_mark(g) /= h) then
              column_mark(g) = h ; adj_num = adj_num + 1 ; adj_column(adj_num) = g
            end if
          end if
        end do
      end do
    end do

    ! -- Levels of a breadth-first search from a column of the fewest neighbors
    adj_min = huge(adj_min) ; start = 1
    do h = 1, column_num
      if (adj_ind(h) - adj_ind(h-1) < adj_min) then
        adj_min = adj_ind(h) - adj_ind(h-1) ; start = h
      end if
    end do
    level_num = 0 ; head = 1 ; tail = 0 ; done_num = 0 ; g = start
    do while (done_num < column_num)
      if (g == 0) then
        do h = column_num, 1, -1
          if (column_level(h) == 0) then
            g = h
          end if
        end do
      end if
      level_num = level_num + 1
      column_level(g) = level_num
      tail = tail + 1 ; column_queue(tail) = g ; done_num = done_num + 1
      do while (head <= tail)
        h = column_queue(head) ; head = head + 1
        do q = adj_ind(h-1)+1, adj_ind(h)
          j = adj_column(q)
          if (column_level(j) == 0) then
            column_level(j) = column_level(h) + 1
            tail = tail + 1 ; column_queue(tail) = j ; done_num = done_num + 1
            level_num = max(level_num, column_level(j))
          end if
        end do
      end do
      g = 0
    end do

    ! -- Reversed levels, cyclic colors
    st_mat%ncolor = min(st_ctrl%color_num, level_num)
    do h = 1, column_num
      column_color(h) = mod(level_num-column_level(h), st_mat%ncolor) + 1
    end do

    ! -- No two connected columns of the same color
    do i = 1, npre
      do k = offind(i-1)+1, offind(i)
        g = cell_column(offrow(k)) ; h = cell_column(i)
        if (g /= h) then
          if (column_color(g) == column_color(h)) then
            call write_err_stop("Multicolor order: two connected columns have the same color.")
          end if
        end if
      end do
    end do

    ! -- Order: colors, the columns of a color in the natural order, cells top to bottom
    allocate(st_mat%color_ind(0:st_mat%ncolor), st_mat%column_ind(0:column_num))
    allocate(st_mat%pos_cell(npre), st_mat%cell_pos(npre), color_fill(st_mat%ncolor))
    do c = 0, st_mat%ncolor
      st_mat%color_ind(c) = 0
    end do
    do h = 1, column_num
      c = column_color(h)
      st_mat%color_ind(c) = st_mat%color_ind(c) + 1
    end do
    cmin = column_num ; cmax = 0
    do c = 1, st_mat%ncolor
      cmin = min(cmin, st_mat%color_ind(c)) ; cmax = max(cmax, st_mat%color_ind(c))
      st_mat%color_ind(c) = st_mat%color_ind(c-1) + st_mat%color_ind(c)
      color_fill(c) = 0
    end do
    do h = 1, column_num
      c = column_color(h)
      color_fill(c) = color_fill(c) + 1
      column_order(st_mat%color_ind(c-1)+color_fill(c)) = h
    end do
    p = 0 ; st_mat%column_ind(0) = 0
    do q = 1, column_num
      h = column_order(q)
      do j = list_ind(h-1)+1, list_ind(h)
        p = p + 1
        st_mat%pos_cell(p) = cell_list(j) ; st_mat%cell_pos(cell_list(j)) = p
      end do
      st_mat%column_ind(q) = p
    end do

    write(log_line,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') "Multicolor order: cells ", npre,&
      ", columns ", column_num, ", levels ", level_num, ", colors ", st_mat%ncolor,&
      ", columns per color ", cmin, " to ", cmax
    call write_logf(trim(log_line))

  end subroutine make_color_order

  subroutine make_color_conn(npre, offind, offrow, st_mat)
  !*********************************************************************************************
  ! make_color_conn -- Make multicolor connections of the lower and upper parts
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: npre
    integer(I4), intent(in) :: offind(0:), offrow(:)
    type(matrix_set), intent(inout) :: st_mat
    ! -- local
    integer(I4) :: p, i, k, q, j, offr, low_num, upp_num, pair_num
    !-------------------------------------------------------------------------------------------
    allocate(st_mat%low_ind(0:npre), st_mat%upp_ind(0:npre))
    st_mat%low_ind(0) = 0 ; st_mat%upp_ind(0) = 0
    do p = 1, npre
      i = st_mat%pos_cell(p) ; low_num = 0 ; upp_num = 0
      do k = offind(i-1)+1, offind(i)
        offr = offrow(k)
        if (st_mat%cell_pos(offr) < p) then
          low_num = low_num + 1
        else if (st_mat%cell_pos(offr) > p) then
          upp_num = upp_num + 1
        end if
      end do
      st_mat%low_ind(p) = st_mat%low_ind(p-1) + low_num
      st_mat%upp_ind(p) = st_mat%upp_ind(p-1) + upp_num
    end do
    low_num = st_mat%low_ind(npre) ; upp_num = st_mat%upp_ind(npre)
    allocate(st_mat%low_row(low_num), st_mat%low_lupos(low_num))
    allocate(st_mat%low_pair(low_num))
    allocate(st_mat%upp_row(upp_num), st_mat%upp_lupos(upp_num))
    do p = 1, npre
      i = st_mat%pos_cell(p)
      low_num = st_mat%low_ind(p-1) ; upp_num = st_mat%upp_ind(p-1)
      do k = offind(i-1)+1, offind(i)
        offr = offrow(k)
        if (st_mat%cell_pos(offr) < p) then
          low_num = low_num + 1
          st_mat%low_row(low_num) = st_mat%cell_pos(offr)
          st_mat%low_lupos(low_num) = k
        else if (st_mat%cell_pos(offr) > p) then
          upp_num = upp_num + 1
          st_mat%upp_row(upp_num) = st_mat%cell_pos(offr)
          st_mat%upp_lupos(upp_num) = k
        end if
      end do
    end do

    ! -- The upper entry of the earlier row that connects back to this row
    do p = 1, npre
      do q = st_mat%low_ind(p-1)+1, st_mat%low_ind(p)
        offr = st_mat%low_row(q) ; pair_num = 0
        do j = st_mat%upp_ind(offr-1)+1, st_mat%upp_ind(offr)
          if (st_mat%upp_row(j) == p) then
            pair_num = pair_num + 1 ; st_mat%low_pair(q) = j
          end if
        end do
        if (pair_num /= 1) then
          call write_err_stop("Multicolor order: a connection has no single connection back.")
        end if
      end do
    end do

  end subroutine make_color_conn

  subroutine precon_color_dilu(npre, pre_ind, pre_inlu, st_mat)
  !*********************************************************************************************
  ! precon_color_dilu -- Precondition multicolor incomplete lu diagonal
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: npre
    real(DP), intent(in) :: pre_ind(:), pre_inlu(:)
    type(matrix_set), intent(in) :: st_mat
    ! -- local
    integer(I4) :: c, h, p, q
    real(DP) :: d_invk, d_floor, dilu_shift
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(p, q)
    !$acc parallel loop gang vector if(gpu_now) default(present) private(q)
    do p = 1, npre
      dmat_color(p) = pre_ind(st_mat%pos_cell(p))
      !$acc loop seq
      do q = st_mat%low_ind(p-1)+1, st_mat%low_ind(p)
        lmat_color(q) = pre_inlu(st_mat%low_lupos(q))
      end do
      !$acc loop seq
      do q = st_mat%upp_ind(p-1)+1, st_mat%upp_ind(p)
        umat_color(q) = pre_inlu(st_mat%upp_lupos(q))
      end do
    end do
    !$omp end parallel do

    dilu_shift = st_ctrl%dilu_shift
    !$omp parallel private(c)
    do c = 1, st_mat%ncolor
      !$omp do private(h, p, q, d_invk, d_floor)
      !$acc parallel loop gang vector if(gpu_now) default(present)&
      !$acc   private(p, q, d_invk, d_floor)
      do h = st_mat%color_ind(c-1)+1, st_mat%color_ind(c)
        !$acc loop seq
        do p = st_mat%column_ind(h-1)+1, st_mat%column_ind(h)
          d_color(p) = dmat_color(p)
          !$acc loop seq
          do q = st_mat%low_ind(p-1)+1, st_mat%low_ind(p)
            d_invk = DONE/d_color(st_mat%low_row(q))
            d_color(p) = d_color(p) - lmat_color(q)*d_invk*umat_color(st_mat%low_pair(q))
          end do
          if (dilu_shift > DZERO) then
            d_floor = dilu_shift*abs(dmat_color(p))
            if (abs(d_color(p)) < d_floor .or. d_color(p)*dmat_color(p) < DZERO) then
              d_color(p) = sign(max(abs(d_color(p)), d_floor), dmat_color(p))
            end if
          end if
        end do
      end do
      !$omp end do
    end do
    !$omp end parallel

  end subroutine precon_color_dilu

  subroutine solve_color_ilu(npre, inrhs, st_mat, outx)
  !*********************************************************************************************
  ! solve_color_ilu -- Solve multicolor ilu factorization
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: npre
    real(DP), intent(in) :: inrhs(:)
    type(matrix_set), intent(in) :: st_mat
    real(DP), intent(out) :: outx(:)
    ! -- local
    integer(I4) :: c, h, p, q
    real(DP) :: temp_outx
    !-------------------------------------------------------------------------------------------
    !$omp parallel private(c)
    !$omp do private(p)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do p = 1, npre
      z_color(p) = inrhs(st_mat%pos_cell(p))
    end do
    !$omp end do

    ! Forward Substitution
    do c = 1, st_mat%ncolor
      !$omp do private(h, p, q, temp_outx)
      !$acc parallel loop gang vector if(gpu_now) default(present) private(p, q, temp_outx)
      do h = st_mat%color_ind(c-1)+1, st_mat%color_ind(c)
        !$acc loop seq
        do p = st_mat%column_ind(h-1)+1, st_mat%column_ind(h)
          temp_outx = z_color(p)
          !$acc loop seq
          do q = st_mat%low_ind(p-1)+1, st_mat%low_ind(p)
            temp_outx = temp_outx - lmat_color(q)*z_color(st_mat%low_row(q))
          end do
          z_color(p) = temp_outx/d_color(p)
        end do
      end do
      !$omp end do
    end do

    ! Backward Substitution
    do c = st_mat%ncolor, 1, -1
      !$omp do private(h, p, q, temp_outx)
      !$acc parallel loop gang vector if(gpu_now) default(present) private(p, q, temp_outx)
      do h = st_mat%color_ind(c-1)+1, st_mat%color_ind(c)
        !$acc loop seq
        do p = st_mat%column_ind(h), st_mat%column_ind(h-1)+1, -1
          temp_outx = DZERO
          !$acc loop seq
          do q = st_mat%upp_ind(p-1)+1, st_mat%upp_ind(p)
            temp_outx = temp_outx + umat_color(q)*z_color(st_mat%upp_row(q))
          end do
          z_color(p) = z_color(p) - temp_outx/d_color(p)
        end do
      end do
      !$omp end do
    end do

    !$omp do private(p)
    !$acc parallel loop gang vector if(gpu_now) default(present)
    do p = 1, npre
      outx(st_mat%pos_cell(p)) = z_color(p)
    end do
    !$omp end do
    !$omp end parallel

  end subroutine solve_color_ilu

  subroutine calc_matvec(nmv, offind, offrow, invec, indmat, inlumat, outvec)
  !*********************************************************************************************
  ! calc_matvec -- Calculate matrix-vector multiplication
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: nmv
    integer(I4), intent(in) :: offind(0:), offrow(:)
    real(DP), intent(in) :: invec(:), indmat(:), inlumat(:)
    real(DP), intent(out) :: outvec(:)
    ! -- local
    integer(I4) :: i, j, k
    integer(I4) :: off_sta, off_end
    real(DP) :: temp_vec
    !-------------------------------------------------------------------------------------------
    !$omp parallel do private(i, j, k, off_sta, off_end, temp_vec)
    !$acc parallel loop gang vector if(gpu_now) default(present)&
    !$acc   private(j, off_sta, off_end, temp_vec)
    do i = 1, nmv
      temp_vec = indmat(i)*invec(i)
      off_sta = offind(i-1) + 1
      off_end = offind(i)
      !$acc loop seq
      do k = off_sta, off_end
        j = offrow(k)
        temp_vec = temp_vec + inlumat(k)*invec(j)
      end do
      outvec(i) = temp_vec
    end do
    !$omp end parallel do

  end subroutine calc_matvec

  subroutine add_wellflow(sign_val, invec, outvec)
  !*********************************************************************************************
  ! add_wellflow -- Add well flow between separate layers to matrix-vector multiplication
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    real(DP), intent(in) :: sign_val, invec(:)
    real(DP), intent(inout) :: outvec(:)
    ! -- local
    integer(I4) :: i, j, k, n, m, down_cell
    real(DP) :: temp_vec
    !-------------------------------------------------------------------------------------------
    !$acc parallel loop gang vector if(gpu_now .and. st_bcnd%well_num > 0) default(present)&
    !$acc   private(j, k, n, m, down_cell, temp_vec)
    do i = 1, st_bcnd%well_num
      !$acc loop seq
      do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
        j = st_bcnd%well_conn(k) ; down_cell = st_geom%cell_down(j) ; temp_vec = DZERO
        !$acc loop seq
        do n = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          m = st_bcnd%well_conn(n)
          if (n /= k .and. down_cell /= m .and. st_geom%cell_down(m) /= j) then
            temp_vec = temp_vec + st_hydr%deri_well(n)*invec(m)
          end if
        end do
        !$acc atomic update
        outvec(j) = outvec(j) + sign_val*st_hydr%well_rati(k)*temp_vec
      end do
    end do

  end subroutine add_wellflow

end module linear_solution

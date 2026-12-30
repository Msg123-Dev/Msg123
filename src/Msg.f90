program msg123
!***********************************************************************************************
! Main program of Multi-scale groundwater 1phase 2resolution 3dimensional model (Msg123)
!***********************************************************************************************
  ! -- modules
  use kind_module, only: I4, SP, DP
  use types_module, only: kryl_set, amgt_set, coef_set, sol_set, matrix_set
  use utility_module, only: log_fnum, st_mpi, write_logf
  use initial_module, only: init_msg, st_sim, st_ctrl
  use read_input, only: read_main_file
  use set_cell, only: set_cell_info
  use prep_calculation, only: prepare_calc, st_time
  use set_boundary, only: set_bound
  use allocate_solution, only: allocate_solvar
  use calc_function, only: allocate_calfun
  use make_linearsystem, only: allocate_matvec
  use check_simulation, only: check_lastts, lasttime_flag, write_outstep_note
  use linear_solution, only: allocate_amgalg, allocate_krylov
  use time_module, only: enter_gpu_data, update_tstep
  use calc_column, only: allocate_column
  use nonlinear_solution, only: allocate_nonlin, calc_numsol, noconv_num
  use write_output, only: write_outf
#ifdef ICI
  use ici_module, only: init_ici, set_mapt, put_initv, get_var, alloc_outvar, put_var, fin_ici
#endif
#ifdef MPI_MSG
  use mpi_initfin, only: fin_mpi
  use mpi_solve, only: allocate_mpisolve
#endif

  implicit none

  ! -- local
  integer(I4) :: i
  integer(I4) :: sta_value(8), end_value(8)
  real(DP) :: tot_stime, tot_etime, loop_stime, loop_etime
  type(sol_set) :: st_sol
  type(kryl_set) :: st_kryl
  type(amgt_set) :: st_amgt
  type(coef_set) :: st_coef
  type(matrix_set) :: st_matrix
#ifdef MPI_MSG
#endif
  ! -- format
  11 format(/"Run end date and time(yyyy/mm/dd hh:mm:ss) : ",i4,"/",i2.2,"/",i2.2,1x,i2,":",&
            i2.2,":",i2.2,/)
  12 format(/"Total cpu time : ", es15.6, " (sec)")
  13 format(/"Time loop cpu time : ", es15.6, " (sec)")
  !--------------------------------------------------------------------------------------------
  if (st_mpi%rank == 0) then
    ! -- Start time
      call DATE_AND_TIME(values = sta_value)
    ! -- Calculation start time
      call CPU_TIME(tot_stime)
  end if

  ! -- Initialize msg (msg)
    call init_msg(sta_value)

#ifdef ICI
  ! -- Initialize ici (ici)
    call init_ici(sta_value)
#endif

  if (st_mpi%rank == 0) then
    ! -- Read main files (main_file)
      call read_main_file()
  end if

  ! -- Set cell information (cell_info)
    call set_cell_info()

  ! -- Prepare calculation (calc)
    call prepare_calc()

#ifdef ICI
  ! -- Set mapping table (mapt)
    call set_mapt()
  ! -- Put initial value (initv)
    call put_initv()
  ! -- Get variables (var)
    call get_var()
#endif

  ! -- Set boundary (bound)
    call set_bound()

#ifdef ICI
  ! -- Allocate output variables (outvar)
    call alloc_outvar()
#endif

  ! -- Allocate solution variable for time step (solvar)
    call allocate_solvar(st_sol, st_matrix)
  ! -- Allocate for calculate function value (calfun)
    call allocate_calfun()
  ! -- Allocate for matrix and vector (matvec)
    call allocate_matvec(st_matrix, st_coef)
  ! -- Allocate for nonlinear solution work arrays (nonlin)
    call allocate_nonlin()
  ! -- Allocate for krylov work vectors (krylov)
    call allocate_krylov(st_kryl, st_matrix)
#ifdef MPI_MSG
  if (st_mpi%totn /= 1) then
    ! -- Allocate for mpi solve work buffers (mpisolve)
      call allocate_mpisolve(st_matrix)
  end if
#endif
  if (st_ctrl%precon_type == 1) then
    ! -- Allocate for amg algebra (amgalg)
      call allocate_amgalg(st_matrix, st_amgt)
  end if
  ! -- Enter arrays on the GPU (gpu_data)
    call enter_gpu_data()
  if (st_ctrl%column_type == 1 .and. st_sim%sim_type /= -1) then
    ! -- Allocate columns (column)
      call allocate_column(st_matrix)
  else if (st_ctrl%column_type == 1 .and. st_mpi%rank == 0) then
    call write_logf("The steady state calculation does not use column_type = 1.")
  end if

  if (st_mpi%rank == 0) then
    ! -- Time loop start time
      call CPU_TIME(loop_stime)
  end if

  ! -- Write output step note (outstep_note)
    call write_outstep_note()

  ! start time step loop
  tstep_loop: do
    ! -- Update time step (tstep)
      call update_tstep(st_sol)

    ! -- Calculate numerical solution (numsol)
      call calc_numsol(st_kryl, st_amgt, st_coef, st_sol, st_matrix)

    if (st_time%conv_flag) then
      ! -- Check last time step conditions (lastts)
        call check_lastts()
      ! -- Write output file (outf)
        call write_outf(real(st_time%now_time, kind=SP), st_matrix, st_sol)
#ifdef ICI
      ! -- Put variables (var)
        call put_var(st_sol)
#endif
      if (lasttime_flag == 1) then
        exit tstep_loop
      end if
    end if

  end do tstep_loop

#ifdef ICI
  ! -- Finalize ici (ici)
    call fin_ici()
#endif

#ifdef MPI_MSG
  ! -- Finalize mpi (mpi)
    call fin_mpi(st_mpi%rank, log_fnum)
#endif

  if (st_mpi%rank == 0) then
    if (noconv_num > 0) then
      write(log_fnum,'(a,i0,a)') "Warning!! Simulation convergence failure occurred ",&
                                 noconv_num, " time(s)."
    end if
    ! -- Time loop end time
      call CPU_TIME(loop_etime)
    ! -- Calculation end time
      call CPU_TIME(tot_etime)

    write(log_fnum,13) loop_etime - loop_stime
    write(log_fnum,12) tot_etime - tot_stime

    ! -- End time
      call DATE_AND_TIME(values = end_value)

    write(log_fnum,11) (end_value(i), i = 1, 3), (end_value(i), i = 5, 7)
  end if

end program msg123

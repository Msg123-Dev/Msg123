module set_boundary
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: CHALEN, SNOVAL, DZERO
  use types_module, only: rlbc_set, bfview_set, bound_fview
  use utility_module, only: st_mpi, write_logf, write_err_stop, get_ilen, conv_i2s
  use initial_module, only: in_type, st_in_type, st_rivf_type, st_lakf_type, st_in_path
  use initial_module, only: st_sim, st_schm, st_grid, st_in_unit
  use read_input, only: len_scal, z_base
  use check_condition, only: check_input_nan
  use set_cell, only: ncalc, ncals, st_conn, check_col_part
  use make_cell, only: st_geom
  use set_condition, only: st_bcnd, st_hydr
  use assign_boundary, only: assign_surfbv, assign_rilav, st_forc
  use calc_boundary, only: conv_rech2calc, calc_wlbd, calc_blld, calc_blsl, calc_lsurf
#ifdef MPI_MSG
  use mpi_utility, only: mpisum_val, mpimax_val, mpimin_val, bcast_file
  use mpi_set, only: cals_r4view, cals_r4hview, calc_r4view, calc_r4hview
#endif

  implicit none
  private
  public :: set_bound, set_rive_bed, set_lake_bed, update_rive_wblevel, update_lake_wblevel
  public :: set_rech_root

  type(rlbc_set), public :: st_rive, st_lake
  character(:), allocatable, public :: surfonly_reg
  logical, public :: rech_reprev = .false.
#ifdef MPI_MSG
  type(bound_fview), public :: bfview
  type(bfview_set), public :: rfview, lfview
#endif

  ! -- local
  integer(I4) :: sum_riwln, sum_ribln, sum_riwdn, sum_riden
  integer(I4) :: sum_riarn, sum_lawln, sum_labln, sum_lawdn, sum_laarn
  logical :: rive_blev_dept = .false., rive_blev_wdep = .false., rive_blev_surf = .false.
  logical :: rive_wlev_wdep = .false., lake_blev_wdep = .false., lake_wlev_wdep = .false.
  logical :: lake_wlev_surf = .false.
  logical :: riwl_given = .false., riwd_given = .false., ribl_given = .false.
  logical :: ride_given = .false., lawl_given = .false., lawd_given = .false.
  logical :: labl_given = .false.

  contains

  subroutine set_bound()
  !*********************************************************************************************
  ! set_bound -- Set boundary
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_rivef, open_in_lakef
    use set_condition, only: set_connect, set_srabyd, set_chabyd, check_surfw_area, set_wellconn
    use calc_boundary, only: calc_reprev, count_rivecalc, count_lakecalc, calc_rivea
#ifdef MPI_MSG
   use mpi_set, only: bcast_bound_ftype, bcast_solval
#endif
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4) :: rfv_wl, rfv_wd, rfv_bl, rfv_de, rfv_wi, rfv_le, rfv_bk, rfv_bt
    integer(I4) :: lfv_wl, lfv_wd, lfv_bl, lfv_ar, lfv_bk, lfv_bt
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Bcast boundary file type (bound_ftype)
        call bcast_bound_ftype()
    end if
#endif

    ! -- Set sea level information (seal_info)
      call set_seal_info()

    ! -- Set recharge information (rech_info)
      call set_rech_info()

    ! -- Set well information (well_info)
      call set_well_info()

    ! -- Set precipitation information (prec_info)
      call set_prec_info()

    ! -- Set evapotranspiration information (evap_info)
      call set_evap_info()

    ! -- Set root fraction information (rfra_info)
      call set_rfra_info()

    if (.not. allocated(st_forc%read_rech) .and. allocated(st_forc%read_prec) .and.&
        allocated(st_forc%read_evap)) then
      ! -- Calculate recharge from precipitation and evapotranspiration (reprev)
        call calc_reprev(st_bcnd%rech_num)
        call conv_rech2calc(st_bcnd%rech_num)
      rech_reprev = .true.
      if (st_mpi%rank == 0) then
        call write_logf("Recharge is calculated from precipitation and evapotranspiration.")
        allocate(character(get_ilen(st_bcnd%rech_num)) :: num_str)
        allocate(character(0) :: err_mes)
        call conv_i2s(st_bcnd%rech_num, num_str)
        err_mes = "Set "//num_str//" recharge rate."
        call write_logf(err_mes)
        deallocate(num_str, err_mes)
      end if
    else if (st_mpi%rank == 0) then
      if (.not. allocated(st_forc%read_rech) .and. .not. allocated(st_forc%read_prec) .and.&
          allocated(st_forc%read_evap)) then
        call write_logf("Caution!! Specified only evapotranspiration in input file.")
      else if (.not. allocated(st_forc%read_rech) .and. allocated(st_forc%read_prec) .and.&
               .not. allocated(st_forc%read_evap)) then
        call write_logf("Caution!! Specified only precipitation in input file.")
      end if
    end if

    if (st_in_type%rive == in_type(0)) then
#ifdef MPI_MSG
      ! -- Read input river file (inrivef)
        call open_in_rivef(cals_r4view, cals_r4hview, st_in_path%rive, rfv_wl, rfv_wd, rfv_bl,&
                           rfv_de, rfv_wi, rfv_le, rfv_bk, rfv_bt)
      rfview%wl = rfv_wl ; rfview%wd = rfv_wd ; rfview%bl = rfv_bl ; rfview%de = rfv_de
      rfview%wi = rfv_wi ; rfview%le = rfv_le ; rfview%bk = rfv_bk ; rfview%bt = rfv_bt
#else
      ! -- Read input river file (inrivef)
        call open_in_rivef(0, 0, st_in_path%rive, rfv_wl, rfv_wd, rfv_bl, rfv_de, rfv_wi,&
                           rfv_le, rfv_bk, rfv_bt)
#endif
    end if

    ! -- Set river water level information (riwl_info)
      call set_riwl_info()

    ! -- Set river bottom level information (ribl_info)
      call set_ribl_info()

#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(st_rive%num%wl, "river water level", sum_riwln)
      call mpisum_val(st_rive%num%bl, "river bottom level", sum_ribln)
#else
    sum_riwln = st_rive%num%wl ; sum_ribln = st_rive%num%bl
#endif
    riwl_given = st_rivf_type%wlev > 0 .or. sum_riwln /= 0
    ribl_given = st_rivf_type%blev > 0 .or. sum_ribln /= 0

    if (.not. riwl_given .or. .not. ribl_given) then
      ! -- Set river water depth information (riwd_info)
        call set_riwd_info()
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_rive%num%wd, "river water depth", sum_riwdn)
#else
      sum_riwdn = st_rive%num%wd
#endif
      riwd_given = st_rivf_type%wdep > 0 .or. sum_riwdn /= 0
    end if

    if (.not. ribl_given) then
      ! -- Set river depth information (ride_info)
        call set_ride_info()

#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_rive%num%de, "river depth", sum_riden)
#else
      sum_riden = st_rive%num%de
#endif
      ride_given = st_rivf_type%dept > 0 .or. sum_riden /= 0
      ! -- Set river bottom level (rive_bott)
        call set_rive_bott()

#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(st_rive%num%bl, "river bottom level", sum_ribln)
#else
    sum_ribln = st_rive%num%bl
#endif
    end if

    ! -- Set river water level (rive_wlevel)
      call set_rive_wlevel()

    ! -- Set river width information (riwi_info)
      call set_riwi_info()

    ! -- Set river length information (rile_info)
      call set_rile_info()

    ! -- Set river bed conductivity information (ribk_info)
      call set_ribk_info()

    ! -- Set river bed thickness information (ribt_info)
      call set_ribt_info()

    if (st_rivf_type%widt > 0 .and. st_rivf_type%leng > 0) then
      allocate(st_rive%cflag%ar(ncals))
      allocate(st_rive%calc%ar(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%ar(i) = 0
        st_rive%calc%ar(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Calculate river area (rivea)
        call calc_rivea(st_rive%cflag%wi, st_rive%cflag%le, st_rive%calc%wi, st_rive%calc%le,&
                        st_rive%cflag%ar, st_rive%calc%ar, st_rive%num%ar)
    end if

#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(st_rive%num%ar, "river area", sum_riarn)
#else
    sum_riarn = st_rive%num%ar
#endif

    if (sum_riwln /= 0 .and. sum_ribln /= 0 .and. sum_riarn /= 0) then
      ! -- Count river calculation (rivecalc)
        call count_rivecalc(st_rive%cflag%wl, st_rive%cflag%bl, st_rive%cflag%ar,&
                            st_rive%calc%wl, st_rive%calc%bl, st_rive%calc%ar, st_bcnd%rive_num)
    end if

    if (st_in_type%lake == in_type(0)) then
#ifdef MPI_MSG
      ! -- Open input lake file (in_lakef)
        call open_in_lakef(cals_r4view, cals_r4hview, st_in_path%lake, lfv_wl, lfv_wd, lfv_bl,&
                           lfv_ar, lfv_bk, lfv_bt)
      lfview%wl = lfv_wl ; lfview%wd = lfv_wd ; lfview%bl = lfv_bl ; lfview%ar = lfv_ar
      lfview%bk = lfv_bk ; lfview%bt = lfv_bt
#else
      ! -- Open input lake file (in_lakef)
        call open_in_lakef(0, 0, st_in_path%lake, lfv_wl, lfv_wd, lfv_bl, lfv_ar, lfv_bk,&
                           lfv_bt)
#endif
    end if

    ! -- Set lake water level information (lawl_info)
      call set_lawl_info()

    ! -- Set lake bottom level information (labl_info)
      call set_labl_info()

#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(st_lake%num%wl, "lake water level", sum_lawln)
      call mpisum_val(st_lake%num%bl, "lake bottom level", sum_labln)
#else
    sum_lawln = st_lake%num%wl ; sum_labln = st_lake%num%bl
#endif
    lawl_given = st_lakf_type%wlev > 0 .or. sum_lawln /= 0
    labl_given = st_lakf_type%blev > 0 .or. sum_labln /= 0

    if (.not. lawl_given .or. .not. labl_given) then
      ! -- Set lake water depth information (lawd_info)
        call set_lawd_info()
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_lake%num%wd, "lake water depth", sum_lawdn)
#else
      sum_lawdn = st_lake%num%wd
#endif
      lawd_given = st_lakf_type%wdep > 0 .or. sum_lawdn /= 0
    end if

    ! -- Set lake water or bottom level (lake_wblevel)
      call set_lake_wblevel()

    ! -- Set lake area information (laar_info)
      call set_laar_info()

    ! -- Set lake bed conductivity information (labk_info)
      call set_labk_info()

    ! -- Set lake bed thickness information (labt_info)
      call set_labt_info()

#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(st_lake%num%ar, "lake area", sum_laarn)
#else
    sum_laarn = st_lake%num%ar
#endif

    if (sum_lawln /= 0 .and. sum_labln /= 0 .and. sum_laarn /= 0) then
      ! -- Count lake calculation cell (lakecalc)
        call count_lakecalc(st_lake%cflag%wl, st_lake%cflag%bl, st_lake%cflag%ar,&
                            st_lake%calc%wl, st_lake%calc%bl, st_lake%calc%ar, st_bcnd%lake_num)
    end if

    ! -- Set connectivity (connect)
      call set_connect(st_hydr%read_hydx, st_hydr%read_hydy, st_hydr%read_hydz)

    if (st_bcnd%well_num /= 0) then
      ! -- Set well connectivity (wellconn)
        call set_wellconn(st_bcnd%well_num, st_hydr%read_hydx, st_hydr%read_hydy)
    end if

    ! -- Set river bed conductivity and thickness (rive_bed)
      call set_rive_bed()

    ! -- Set lake bed conductivity and thickness (lake_bed)
      call set_lake_bed()

    if (st_schm%rech_root_type /= 0) then
      ! -- Set recharge root cells (rech_root)
        call set_rech_root()
    end if

    if (st_bcnd%rive_num /= 0) then
      allocate(st_forc%abyd_rive(st_bcnd%rive_num))
      !$omp parallel do private(i)
      do i = 1, st_bcnd%rive_num
        st_forc%abyd_rive(i) = DZERO
      end do
      !$omp end parallel do
      ! -- Set surface&recharge area and area by distance (srabyd)
        call set_srabyd(st_bcnd%rive_num, st_bcnd%rive2cals, st_forc%rive_bott,&
                        st_forc%rive_area, st_forc%abyd_rive, st_forc%rive_bedt)
    end if

    if (st_bcnd%lake_num /= 0) then
      allocate(st_forc%abyd_lake(st_bcnd%lake_num))
      !$omp parallel do private(i)
      do i = 1, st_bcnd%lake_num
        st_forc%abyd_lake(i) = DZERO
      end do
      !$omp end parallel do
      ! -- Set surface&recharge area and area by distance (srabyd)
        call set_srabyd(st_bcnd%lake_num, st_bcnd%lake2cals, st_forc%lake_bott,&
                        st_forc%lake_area, st_forc%abyd_lake, st_forc%lake_bedt)
    end if

    ! -- Set charge area by distance (chabyd)
      call set_chabyd()
    ! -- Check river and lake area against cell area (surfw_area)
      call check_surfw_area()

    allocate(st_forc%read_head(ncalc))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      st_forc%read_head(i) = DZERO
    end do
    !$omp end do

    !$omp do private(i)
    do i = 1, ncalc
      st_forc%read_head(i) = st_hydr%read_init(i)
    end do
    !$omp end do
    !$omp end parallel

    deallocate(st_hydr%read_init)

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Bcast solution value (solval)
        call bcast_solval()
    end if
#endif

    ! -- Check the outlets of each region (outlet)
      call check_outlet()

  end subroutine set_bound

  subroutine check_outlet()
  !*********************************************************************************************
  ! check_outlet -- Check the outlets of each region
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i, c, n, nunit
    integer(I4), allocatable :: bound_flag(:), surf_flag(:), cell_flag(:), reach_flag(:)
#ifdef MPI_MSG
    integer(I4), allocatable :: max_flag(:)
#endif
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
    surfonly_reg = "" ; nunit = 1
    if (st_sim%reg_neib == 0) then
      do i = 1, ncalc
        nunit = max(nunit, st_conn%calc2reg(i))
      end do
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Max value for MPI (val)
          call mpimax_val(nunit, "number of regions", n)
        nunit = n
      end if
#endif
    end if
    allocate(bound_flag(nunit), surf_flag(nunit), cell_flag(nunit))
    do n = 1, nunit
      bound_flag(n) = 0 ; surf_flag(n) = 0 ; cell_flag(n) = 0
    end do
    allocate(reach_flag(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      reach_flag(i) = 0
    end do
    !$omp end parallel do

    do i = 1, ncalc
      n = 1
      if (st_sim%reg_neib == 0) then
        n = st_conn%calc2reg(i)
      end if
      if (n >= 1) then
        cell_flag(n) = 1
      end if
    end do
    do i = 1, st_bcnd%seal_num
      c = st_bcnd%sea2cal(i)
      if (c >= 1 .and. c <= ncalc) then
        n = 1
        if (st_sim%reg_neib == 0) then
          n = st_conn%calc2reg(c)
        end if
        if (n >= 1 .and. st_hydr%sea_hydf(i)*st_hydr%sea_abyd(i) > DZERO) then
          bound_flag(n) = 1 ; reach_flag(c) = 1
        end if
      end if
    end do
    do i = 1, st_bcnd%rive_num
      c = st_bcnd%rive2calc(i)
      if (c >= 1 .and. c <= ncalc) then
        n = 1
        if (st_sim%reg_neib == 0) then
          n = st_conn%calc2reg(c)
        end if
        if (n >= 1 .and. st_forc%rive_hydk(i)*st_forc%abyd_rive(i) > DZERO) then
          bound_flag(n) = 1 ; reach_flag(c) = 1
        end if
      end if
    end do
    do i = 1, st_bcnd%lake_num
      c = st_bcnd%lake2calc(i)
      if (c >= 1 .and. c <= ncalc) then
        n = 1
        if (st_sim%reg_neib == 0) then
          n = st_conn%calc2reg(c)
        end if
        if (n >= 1 .and. st_forc%lake_hydk(i)*st_forc%abyd_lake(i) > DZERO) then
          bound_flag(n) = 1 ; reach_flag(c) = 1
        end if
      end if
    end do
    do i = 1, ncals
      n = 1
      if (st_sim%reg_neib == 0) then
        n = st_conn%calc2reg(i)
      end if
      if (n >= 1 .and. st_hydr%hydf_surf(i)*st_hydr%abyd_surf(i) > DZERO) then
        surf_flag(n) = 1
      end if
    end do

#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      allocate(max_flag(nunit))
      ! -- Max value for MPI (val)
        call mpimax_val(cell_flag, "region cells", max_flag)
      cell_flag(:) = max_flag(:)
      ! -- Max value for MPI (val)
        call mpimax_val(bound_flag, "region sea level, river or lake boundary", max_flag)
      bound_flag(:) = max_flag(:)
      ! -- Max value for MPI (val)
        call mpimax_val(surf_flag, "region ground surface", max_flag)
      surf_flag(:) = max_flag(:)
      deallocate(max_flag)
    end if
#endif

    do n = 1, nunit
      if (st_sim%sim_type == -1 .and. cell_flag(n) == 1 .and. bound_flag(n) == 0) then
        if (st_sim%reg_neib == 0) then
          allocate(character(get_ilen(n)) :: num_str)
          call conv_i2s(n, num_str)
          err_mes = "Region "//num_str
        else
          num_str = "the calculation domain" ; err_mes = "The calculation domain"
        end if
        if (surf_flag(n) == 0) then
          call write_err_stop(err_mes//" has no sea level, river or lake boundary and no "//&
                              "ground surface; its steady state cannot be determined.")
        end if
        if (st_mpi%rank == 0) then
          call write_logf("Caution!! "//err_mes//" has no sea level, river or lake boundary"//&
                          "; in the steady state its only outlet is the ground surface.")
        end if
        if (len(surfonly_reg) == 0) then
          surfonly_reg = num_str
        else
          surfonly_reg = surfonly_reg//", "//num_str
        end if
        deallocate(num_str, err_mes)
      end if
    end do

    ! -- Check the cells without a way to the boundaries (cutoff_cell)
      call check_cutoff_cell(bound_flag, reach_flag)

    deallocate(bound_flag, surf_flag, cell_flag, reach_flag, st_conn%calc2reg)

  end subroutine check_outlet

  subroutine check_cutoff_cell(b_flag, r_flag)
  !*********************************************************************************************
  ! check_cutoff_cell -- Check the cells without a way to the boundaries
  !*********************************************************************************************
    ! -- modules
    use set_condition, only: off_row, off_index
#ifdef MPI_MSG
    use set_cell, only: neib_ncalc, neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem
    use set_cell, only: recv_citem
    use mpi_set, only: senrec_neibval
#endif
    ! -- inout
    integer(I4), intent(in) :: b_flag(:)
    integer(I4), intent(inout) :: r_flag(:)
    ! -- local
    integer(I4) :: i, j, k, n, que_sta, que_end, new_num, cutoff_num, low_ijk, nxy
    integer(I4), allocatable :: que_cell(:)
    character(CHALEN) :: str_pos
    character(:), allocatable :: num_str, err_mes
#ifdef MPI_MSG
    integer(I4) :: all_num
    integer(I4), allocatable :: neib_flag(:)
#endif
    !-------------------------------------------------------------------------------------------
    allocate(que_cell(ncalc))
    que_end = 0
    do i = 1, ncalc
      if (r_flag(i) == 1) then
        que_end = que_end + 1 ; que_cell(que_end) = i
      end if
    end do
#ifdef MPI_MSG
    allocate(neib_flag(ncalc+neib_ncalc))
#endif

    ! follow the connections from the boundary cells until no new cell is reached
    que_sta = 1 ; new_num = 1
    do while (new_num > 0)
      do while (que_sta <= que_end)
        i = que_cell(que_sta) ; que_sta = que_sta + 1
        do k = off_index(i-1)+1, off_index(i)
          j = off_row(k)
          if (j <= ncalc .and. st_hydr%sat_hydf(k)*st_hydr%area_dis(k) > DZERO) then
            call add_que_cell(j, r_flag, que_cell, que_end)
          end if
        end do
      end do
      do i = 1, st_bcnd%well_num
        n = 0
        do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
          n = max(n, r_flag(st_bcnd%well_conn(k)))
        end do
        if (n == 1) then
          do k = st_bcnd%well_index(i-1)+1, st_bcnd%well_index(i)
            call add_que_cell(st_bcnd%well_conn(k), r_flag, que_cell, que_end)
          end do
        end if
      end do
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Send and Receive neighbor value (neibval)
          call senrec_neibval(neib_mpi_totn, neib_num, send_cind, recv_cind, send_citem,&
                              recv_citem, r_flag, neib_flag)
        do i = 1, ncalc
          do k = off_index(i-1)+1, off_index(i)
            j = off_row(k)
            if (j > ncalc .and. st_hydr%sat_hydf(k)*st_hydr%area_dis(k) > DZERO) then
              if (neib_flag(j) == 1) then
                call add_que_cell(i, r_flag, que_cell, que_end)
              end if
            end if
          end do
        end do
      end if
#endif
      new_num = que_end - que_sta + 1
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Max value for MPI (val)
          call mpimax_val(new_num, "new reached cell number", all_num)
        new_num = all_num
      end if
#endif
    end do

    cutoff_num = 0 ; low_ijk = huge(low_ijk)
    do i = 1, ncalc
      n = 1
      if (st_sim%reg_neib == 0) then
        n = st_conn%calc2reg(i)
      end if
      if (n >= 1 .and. r_flag(i) == 0) then
        if (b_flag(n) == 1) then
          cutoff_num = cutoff_num + 1 ; low_ijk = min(low_ijk, st_conn%loc2glo_ijk(i))
        end if
      end if
    end do
#ifdef MPI_MSG
    if (st_mpi%totn /= 1) then
      ! -- Sum value for MPI (val)
        call mpisum_val(cutoff_num, "cut off cell number", all_num)
      cutoff_num = all_num
      ! -- Minimum value for MPI (val)
        call mpimin_val(low_ijk, "cut off cell position", all_num)
      low_ijk = all_num
    end if
    deallocate(neib_flag)
#endif

    if (cutoff_num > 0 .and. st_mpi%rank == 0) then
      nxy = st_grid%nx*st_grid%ny ; n = mod(low_ijk-1, nxy) + 1
      write(str_pos,'(3(a,i0))') "x = ", mod(n-1, st_grid%nx)+1, ", y = ", (n-1)/st_grid%nx+1,&
                                 ", layer ", (low_ijk-1)/nxy+1
      allocate(character(get_ilen(cutoff_num)) :: num_str)
      call conv_i2s(cutoff_num, num_str)
      err_mes = "Caution!! "//num_str//" calculated cell(s) have no connection to a sea "//&
                "level, river or lake boundary."
      if (st_sim%sim_type /= 1) then
        err_mes = err_mes//" Their heads can depend on the initial heads."
      end if
      call write_logf(err_mes//" The first is at "//trim(str_pos)//".")
      deallocate(num_str, err_mes)
    end if
    deallocate(que_cell)

  end subroutine check_cutoff_cell

  subroutine add_que_cell(cell_num, add_flag, add_cell, add_num)
  !*********************************************************************************************
  ! add_que_cell -- Add a new reached cell to the queue
  !*********************************************************************************************
    ! -- modules

    ! -- inout
    integer(I4), intent(in) :: cell_num
    integer(I4), intent(inout) :: add_flag(:), add_cell(:)
    integer(I4), intent(inout) :: add_num
    ! -- local

    !-------------------------------------------------------------------------------------------
    if (add_flag(cell_num) == 0) then
      add_flag(cell_num) = 1 ; add_num = add_num + 1 ; add_cell(add_num) = cell_num
    end if

  end subroutine add_que_cell

  subroutine set_seal_info()
  !*********************************************************************************************
  ! set_seal_info -- Set sea level information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_seal
    use open_file, only: open_in_sealf
    use assign_boundary, only: assign_sealv
#ifdef MPI_MSG
    use open_file, only: st_intse
    use mpi_set, only: surf_r4view, surf_r4hview, cell_r4view, cell_r4hview
#endif
    ! -- inout

    ! -- local
    integer(I4), allocatable :: all_seal_type(:)
    logical, allocatable :: all_seal_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_seal_type(7), all_seal_mask(7))
    all_seal_type(:) = [in_type(1:7)]
    all_seal_mask(:) = (st_in_type%seal == all_seal_type(:))

    if (any(all_seal_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%seal, st_in_unit%seal, "sea level")
      end if

      if (st_in_type%seal == in_type(4)) then
        if (len_trim(adjustl(st_in_unit%seal)) == 0) then
            bfview%seal = surf_r4view ; st_intse%type = 0
        else
            bfview%seal = surf_r4hview ; st_intse%type = st_in_type%seal
        end if
      else if (st_in_type%seal == in_type(6)) then
        if (len_trim(adjustl(st_in_unit%seal)) == 0) then
            bfview%seal = cell_r4view
        else
            bfview%seal = cell_r4hview
        end if
      end if

      ! -- Open input sea level file (in_sealf)
        call open_in_sealf(st_in_type%seal, st_in_path%seal, st_in_unit%seal, surf_r4view,&
                           cell_r4view, bfview%seal)
      if ((st_in_type%seal == in_type(4) .or. st_in_type%seal == in_type(6)) .and.&
          len_trim(adjustl(st_in_unit%seal)) /= 0) then
        st_intse%type = st_in_type%seal
      end if
#else
      ! -- Open input sea level file (in_sealf)
        call open_in_sealf(st_in_type%seal, st_in_path%seal, st_in_unit%seal)
#endif

    else
      st_seal%totn = 0
      if (st_mpi%rank == 0) then
        call write_logf("Set closed boundary problem.")
      end if
    end if

    ! -- Assign sea level value (sealv)
      call assign_sealv(st_in_type%seal)
    if (allocated(st_forc%read_seal)) then
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_seal, "sea level")
    end if

    deallocate(all_seal_type, all_seal_mask)

  end subroutine set_seal_info

  subroutine set_rech_info()
  !*********************************************************************************************
  ! set_rech_info -- Set recharge information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_rech
    use open_file, only: open_in_rechf, st_intre
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4), allocatable :: all_rech_type(:)
    logical, allocatable :: all_rech_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_rech_type(4), all_rech_mask(4))
    all_rech_type(:) = [in_type(1), in_type(3:4), in_type(7)]
    all_rech_mask(:) = (st_in_type%rech == all_rech_type(:))

    if (any(all_rech_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%rech, st_in_unit%rech, "recharge")
      end if

      if (st_in_type%rech == in_type(4)) then
        if (len_trim(adjustl(st_in_unit%rech)) == 0) then
          bfview%rech = cals_r4view ; st_intre%type = 0
        else
          bfview%rech = cals_r4hview ; st_intre%type = st_in_type%rech
        end if
      else if (st_in_type%rech == in_type(7)) then
        bfview%rech = cals_r4view
      end if

      ! -- Open input recharge file (in_rechf)
        call open_in_rechf(st_in_type%rech, st_in_path%rech, st_in_unit%rech, bfview%rech)

      if (st_in_type%rech == in_type(4) .and. len_trim(adjustl(st_in_unit%rech)) /= 0) then
        st_intre%type = st_in_type%rech
      end if
#else
      ! -- Open input recharge file (in_rechf)
        call open_in_rechf(st_in_type%rech, st_in_path%rech, st_in_unit%rech)
#endif
    end if

    if (any(all_rech_mask)) then
      allocate(st_bcnd%rech_cflag(ncals))
      allocate(st_forc%read_rech(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_bcnd%rech_cflag(i) = 0
        st_forc%read_rech(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign recharge value
        call assign_surfbv(st_in_type%rech, st_intre%type, st_rech, st_bcnd%rech_num,&
                           st_bcnd%rech_cflag, st_forc%read_rech)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_rech, "recharge")

      call conv_rech2calc(st_bcnd%rech_num)
    end if

    deallocate(all_rech_type, all_rech_mask)

  end subroutine set_rech_info

  subroutine set_well_info()
  !*********************************************************************************************
  ! set_well_info -- Set well information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_step_flag, st_weks, st_weke
    use open_file, only: open_in_wellf, open_in_wlayf, st_intwe
    use set_condition, only: read_wellscrn
    use assign_boundary, only: assign_wellv
#ifdef MPI_MSG
    use mpi_set, only: cals_i4view
#endif
    ! -- inout

    ! -- local
#ifdef MPI_MSG
    integer(I4) :: ks_view, ke_view
#endif
    integer(I4), allocatable :: all_well_type(:)
    logical, allocatable :: all_well_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_well_type(6), all_well_mask(6))
    all_well_type(:) = [in_type(2:7)]
    all_well_mask(:) = (st_in_type%well == all_well_type(:))

    if (any(all_well_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%well, st_in_unit%well, "well")
      end if

      if (st_in_type%well == in_type(4)) then
        if (len_trim(adjustl(st_in_unit%well)) == 0) then
          bfview%well = cals_r4view ; st_intwe%type = 0
        else
          bfview%well = cals_r4hview ; st_intwe%type = st_in_type%well
        end if
      else if (st_in_type%well == in_type(6)) then
        if (len_trim(adjustl(st_in_unit%well)) == 0) then
          bfview%well = calc_r4view ; st_intwe%type = 0
        else
          bfview%well = calc_r4hview ; st_intwe%type = st_in_type%well
        end if
      else if (st_in_type%well == in_type(7)) then
        bfview%well = calc_r4view
      end if

      ! -- Open input well file (in_wellf)
        call open_in_wellf(st_in_type%well, st_in_path%well, st_in_unit%well, cals_r4view,&
                           calc_r4view, bfview%well)
      if ((st_in_type%well == in_type(4) .or. st_in_type%well == in_type(6)) .and.&
          len_trim(adjustl(st_in_unit%well)) /= 0) then
        st_intwe%type = st_in_type%well
      end if
#else
      ! -- Open input well file (in_wellf)
        call open_in_wellf(st_in_type%well, st_in_path%well, st_in_unit%well)
#endif

      if (st_in_type%well == in_type(3) .or. st_in_type%well == in_type(4) .or.&
          st_intwe%type == in_type(3) .or. st_intwe%type == in_type(4)) then
        if (st_in_type%weks /= in_type(3) .and. st_in_type%weks /= in_type(4) .and.&
            st_mpi%rank == 0) then
          call write_err_stop("Specify correct number for well start in timeseries input file.")
        else if (st_in_type%weke /= in_type(3) .and. st_in_type%weke /= in_type(4) .and.&
                 st_mpi%rank == 0) then
          call write_err_stop("Specify correct number for well end in timeseries input file.")
        end if
#ifdef MPI_MSG
        if (st_mpi%totn /= 1) then
          ! -- Bcast file (file)
            call bcast_file(st_in_path%weks, st_in_unit%weks, "well 2d start layer")
            call bcast_file(st_in_path%weke, st_in_unit%weke, "well 2d end layer")
        end if
        ks_view = merge(cals_i4view, cals_r4hview, len_trim(adjustl(st_in_unit%weks)) == 0)
        ke_view = merge(cals_i4view, cals_r4hview, len_trim(adjustl(st_in_unit%weke)) == 0)
        ! -- Open input well layer file (in_wlayf)
          call open_in_wlayf(st_in_type%weks, "well 2d start layer", st_in_path%weks,&
                             st_in_unit%weks, st_weks, ks_view)
          call open_in_wlayf(st_in_type%weke, "well 2d end layer", st_in_path%weke,&
                             st_in_unit%weke, st_weke, ke_view)
#else
        ! -- Open input well layer file (in_wlayf)
          call open_in_wlayf(st_in_type%weks, "well 2d start layer", st_in_path%weks,&
                             st_in_unit%weks, st_weks)
          call open_in_wlayf(st_in_type%weke, "well 2d end layer", st_in_path%weke,&
                             st_in_unit%weke, st_weke)
#endif
      else if (st_in_type%weks > 0 .and. st_mpi%rank == 0) then
        call write_logf("Ignored well start in timeseries input file.")
      else if (st_in_type%weke > 0 .and. st_mpi%rank == 0) then
        call write_logf("Ignored well end in timeseries input file.")
      end if
    end if

    if (st_in_type%scrn == 1) then
      ! -- Read well screen file (wellscrn)
        call read_wellscrn(st_in_path%scrn)
    end if

    st_bcnd%well_num = 0
    st_step_flag%well = 1 ; st_step_flag%weks = 1 ; st_step_flag%weke = 1
    ! -- Assign well value (wellv)
      call assign_wellv(st_in_type%well, st_in_type%weks, st_in_type%weke, st_bcnd%well_num)
    st_step_flag%well = 0 ; st_step_flag%weks = 0 ; st_step_flag%weke = 0
    if (allocated(st_forc%read_well)) then
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_well, "well")
    end if

    deallocate(all_well_type, all_well_mask)

  end subroutine set_well_info

  subroutine set_prec_info()
  !*********************************************************************************************
  ! set_prec_info -- Set precipitation information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_prec
    use open_file, only: open_in_precf, st_intpr
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4), allocatable :: all_prec_type(:)
    logical, allocatable :: all_prec_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_prec_type(4), all_prec_mask(4))
    all_prec_type(:) = [in_type(1), in_type(3:4), in_type(7)]
    all_prec_mask(:) = (st_in_type%prec == all_prec_type(:))

    if (any(all_prec_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%prec, st_in_unit%prec, "precipitation")
      end if

      if (st_in_type%prec == in_type(4)) then
        if (len_trim(adjustl(st_in_unit%prec)) == 0) then
          bfview%prec = cals_r4view ; st_intpr%type = 0
        else
          bfview%prec = cals_r4hview ; st_intpr%type = st_in_type%prec
        end if
      else if (st_in_type%prec == in_type(7)) then
        bfview%prec = cals_r4view
      end if

      ! -- Open input precipitation file (in_precf)
        call open_in_precf(st_in_type%prec, st_in_path%prec, st_in_unit%prec, bfview%prec)
      if (st_in_type%prec == in_type(4) .and. len_trim(adjustl(st_in_unit%prec)) /= 0) then
        st_intpr%type = st_in_type%prec
      end if
#else
      ! -- Open input precipitation file (in_precf)
        call open_in_precf(st_in_type%prec, st_in_path%prec, st_in_unit%prec)
#endif
    end if

    if (any(all_prec_mask)) then
      allocate(st_bcnd%prec_cflag(ncals))
      allocate(st_forc%read_prec(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_bcnd%prec_cflag(i) = 0
        st_forc%read_prec(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign precipitation value
        call assign_surfbv(st_in_type%prec, st_intpr%type, st_prec, st_bcnd%prec_num,&
                           st_bcnd%prec_cflag, st_forc%read_prec)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_prec, "precipitation")
      deallocate(st_bcnd%prec_cflag)
    end if

    deallocate(all_prec_type, all_prec_mask)

  end subroutine set_prec_info

  subroutine set_evap_info()
  !*********************************************************************************************
  ! set_evap_info -- Set evapotranspiration information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_evap
    use open_file, only: open_in_evapf, st_intev
    ! -- inout

    ! -- local
    integer(I4) :: i
    integer(I4), allocatable :: all_evap_type(:)
    logical, allocatable :: all_evap_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_evap_type(4), all_evap_mask(4))
    all_evap_type(:) = [in_type(1), in_type(3:4), in_type(7)]
    all_evap_mask(:) = (st_in_type%evap == all_evap_type(:))

    if (any(all_evap_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%evap, st_in_unit%evap, "evapotranspiration")
      end if

      if (st_in_type%evap == in_type(4)) then
        if (len_trim(adjustl(st_in_unit%evap)) == 0) then
          bfview%evap = cals_r4view ; st_intev%type = 0
        else
          bfview%evap = cals_r4hview ; st_intev%type = st_in_type%evap
        end if
      else if (st_in_type%evap == in_type(7)) then
        bfview%evap = cals_r4view
      end if

      ! -- Open input evapotranspiration file (in_evapf)
        call open_in_evapf(st_in_type%evap, st_in_path%evap, st_in_unit%evap, bfview%evap)
      if (st_in_type%evap == in_type(4) .and. len_trim(adjustl(st_in_unit%evap)) /= 0) then
        st_intev%type = st_in_type%evap
      end if
#else
      ! -- Open input evapotranspiration file (in_evapf)
        call open_in_evapf(st_in_type%evap, st_in_path%evap, st_in_unit%evap)
#endif
    end if

    if (any(all_evap_mask)) then
      allocate(st_bcnd%evap_cflag(ncals))
      allocate(st_forc%read_evap(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_bcnd%evap_cflag(i) = 0
        st_forc%read_evap(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign evapotranspiration value
        call assign_surfbv(st_in_type%evap, st_intev%type, st_evap, st_bcnd%evap_num,&
                           st_bcnd%evap_cflag, st_forc%read_evap)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_forc%read_evap, "evapotranspiration")
      deallocate(st_bcnd%evap_cflag)
    end if

    deallocate(all_evap_type, all_evap_mask)

  end subroutine set_evap_info

  subroutine set_rfra_info()
  !*********************************************************************************************
  ! set_rfra_info -- Set root fraction information
  !*********************************************************************************************
    ! -- modules
    use open_file, only: open_in_rfraf
    use assign_boundary, only: assign_rfrav
    ! -- inout

    ! -- local
    integer(I4), allocatable :: all_rfra_type(:)
    logical, allocatable :: all_rfra_mask(:)
    !-------------------------------------------------------------------------------------------
    allocate(all_rfra_type(3), all_rfra_mask(3))
    all_rfra_type(:) = [in_type(5:7)]
    all_rfra_mask(:) = (st_in_type%rfra == all_rfra_type(:))

    if (any(all_rfra_mask)) then
#ifdef MPI_MSG
      if (st_mpi%totn /= 1) then
        ! -- Bcast file (file)
          call bcast_file(st_in_path%rfra, st_in_unit%rfra, "root fraction")
      end if

      if (st_in_type%rfra == in_type(6) .and. len_trim(adjustl(st_in_unit%rfra)) /= 0) then
        bfview%rfra = calc_r4hview
      else
        bfview%rfra = calc_r4view
      end if

      ! -- Open input root fraction file (in_rfraf)
        call open_in_rfraf(st_in_type%rfra, st_in_path%rfra, st_in_unit%rfra, bfview%rfra)
#else
      ! -- Open input root fraction file (in_rfraf)
        call open_in_rfraf(st_in_type%rfra, st_in_path%rfra, st_in_unit%rfra)
#endif
      ! -- Assign root fraction value (rfrav)
        call assign_rfrav(st_in_type%rfra)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_hydr%read_rfra, "root fraction")
    end if

    deallocate(all_rfra_type, all_rfra_mask)

  end subroutine set_rfra_info

  subroutine set_riwl_info()
  !*********************************************************************************************
  ! set_riwl_info -- Set river water level information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_riwl
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_rive%cflag%wl(ncals))
    allocate(st_rive%calc%wl(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      st_rive%cflag%wl(i) = 0
      st_rive%calc%wl(i) = SNOVAL
    end do
    !$omp end parallel do
    ! -- Assign river water level value
      call assign_rilav(st_rivf_type%wlev, 2, st_riwl, st_rive%num%wl, st_rive%cflag%wl,&
                        st_rive%calc%wl)
    ! -- Check input nan (input_nan)
      call check_input_nan(st_rive%calc%wl, "river water level")

  end subroutine set_riwl_info

  subroutine set_ribl_info()
  !*********************************************************************************************
  ! set_ribl_info -- Set river bottom level information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_ribl
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_rive%cflag%bl(ncals))
    allocate(st_rive%calc%bl(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      st_rive%cflag%bl(i) = 0
      st_rive%calc%bl(i) = SNOVAL
    end do
    !$omp end parallel do
    ! -- Assign river bottom level value
      call assign_rilav(st_rivf_type%blev, 2, st_ribl, st_rive%num%bl, st_rive%cflag%bl,&
                        st_rive%calc%bl)
    ! -- Check input nan (input_nan)
      call check_input_nan(st_rive%calc%bl, "river bottom level")

  end subroutine set_ribl_info

  subroutine set_riwd_info()
  !*********************************************************************************************
  ! set_riwd_info -- Set river water depth information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_riwd
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%wdep > 0) then
      allocate(st_rive%cflag%wd(ncals))
      allocate(st_rive%calc%wd(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%wd(i) = 0
        st_rive%calc%wd(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river water depth value
        call assign_rilav(st_rivf_type%wdep, 0, st_riwd, st_rive%num%wd, st_rive%cflag%wd,&
                          st_rive%calc%wd)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%wd, "river water depth")
    end if

  end subroutine set_riwd_info

  subroutine set_ride_info()
  !*********************************************************************************************
  ! set_ride_info -- Set river depth information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_ride
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%dept > 0) then
      allocate(st_rive%cflag%de(ncals))
      allocate(st_rive%calc%de(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%de(i) = 0
        st_rive%calc%de(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river depth value
        call assign_rilav(st_rivf_type%dept, 0, st_ride, st_rive%num%de, st_rive%cflag%de,&
                          st_rive%calc%de)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%de, "river depth")
    end if

  end subroutine set_ride_info

  subroutine set_riwi_info()
  !*********************************************************************************************
  ! set_riwi_info -- Set river width information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_riwi
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%widt > 0) then
      allocate(st_rive%cflag%wi(ncals))
      allocate(st_rive%calc%wi(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%wi(i) = 0
        st_rive%calc%wi(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river width value
        call assign_rilav(st_rivf_type%widt, 0, st_riwi, st_rive%num%wi, st_rive%cflag%wi,&
                          st_rive%calc%wi)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%wi, "river width")
    end if

  end subroutine set_riwi_info

  subroutine set_rile_info()
  !*********************************************************************************************
  ! set_rile_info -- Set river length information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_rile
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%leng > 0) then
      allocate(st_rive%cflag%le(ncals))
      allocate(st_rive%calc%le(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%le(i) = 0
        st_rive%calc%le(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river length value
        call assign_rilav(st_rivf_type%leng, 0, st_rile, st_rive%num%le, st_rive%cflag%le,&
                          st_rive%calc%le)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%le, "river length")
    end if

  end subroutine set_rile_info

  subroutine set_ribk_info()
  !*********************************************************************************************
  ! set_ribk_info -- Set river bed conductivity information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_ribk
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%bedk > 0) then
      allocate(st_rive%cflag%bk(ncals))
      allocate(st_rive%calc%bk(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%bk(i) = 0
        st_rive%calc%bk(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river bed conductivity value
        call assign_rilav(st_rivf_type%bedk, 0, st_ribk, st_rive%num%bk, st_rive%cflag%bk,&
                          st_rive%calc%bk)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%bk, "river bed conductivity")
    end if

  end subroutine set_ribk_info

  subroutine set_ribt_info()
  !*********************************************************************************************
  ! set_ribt_info -- Set river bed thickness information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_ribt
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_rivf_type%bedt > 0) then
      allocate(st_rive%cflag%bt(ncals))
      allocate(st_rive%calc%bt(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_rive%cflag%bt(i) = 0
        st_rive%calc%bt(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign river bed thickness value
        call assign_rilav(st_rivf_type%bedt, 0, st_ribt, st_rive%num%bt, st_rive%cflag%bt,&
                          st_rive%calc%bt)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_rive%calc%bt, "river bed thickness")
    end if

  end subroutine set_ribt_info

  subroutine set_rive_bed()
  !*********************************************************************************************
  ! set_rive_bed -- Set river bed conductivity and thickness
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i, s, c, miss_num, bad_num, sum_missn, sum_badn
    integer(I4) :: low_num, sum_lown, low_ij, min_ij
    real(DP) :: bed_bot, low_z(2), sum_z(2)
    character(200) :: low_mes
    logical :: bed_flag
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
    if (allocated(st_forc%rive_hydk)) then
      deallocate(st_forc%rive_hydk)
    end if
    if (allocated(st_forc%rive_bedt)) then
      deallocate(st_forc%rive_bedt)
    end if
    allocate(st_forc%rive_hydk(st_bcnd%rive_num), st_forc%rive_bedt(st_bcnd%rive_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rive_num
      st_forc%rive_hydk(i) = st_hydr%hydf_surf(st_bcnd%rive2cals(i))
      st_forc%rive_bedt(i) = DZERO
    end do
    !$omp end parallel do

    if (st_rivf_type%bedk > 0) then
      bed_flag = allocated(st_rive%cflag%bk) .and. allocated(st_rive%cflag%bt)
      miss_num = 0 ; bad_num = 0
      !$omp parallel do private(i, s) reduction(+:miss_num, bad_num)
      do i = 1, st_bcnd%rive_num
        s = st_bcnd%rive2cals(i)
        if (.not. bed_flag) then
          miss_num = miss_num + 1
        else if (st_rive%cflag%bk(s) /= 1 .or. st_rive%cflag%bt(s) /= 1) then
          miss_num = miss_num + 1
        else if (st_rive%calc%bk(s) < DZERO .or. st_rive%calc%bt(s) <= DZERO) then
          bad_num = bad_num + 1
        else
          st_forc%rive_hydk(i) = st_rive%calc%bk(s)
          st_forc%rive_bedt(i) = st_rive%calc%bt(s)
        end if
      end do
      !$omp end parallel do
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(miss_num, "river cell without river bed", sum_missn)
        call mpisum_val(bad_num, "river cell with invalid river bed", sum_badn)
#else
      sum_missn = miss_num ; sum_badn = bad_num
#endif
      if (st_mpi%rank == 0) then
        if (sum_badn > 0) then
          call write_err_stop("Input a non-negative river bed conductivity and a positive "//&
                              "river bed thickness.")
        else if (sum_missn > 0) then
          allocate(character(get_ilen(sum_missn)) :: num_str)
          allocate(character(0) :: err_mes)
          call conv_i2s(sum_missn, num_str)
          if (st_schm%rbed_type == 0) then
            err_mes = "River bed conductivity or thickness is missing at "//num_str//&
                      " river cells."
            call write_err_stop(err_mes)
          else
            err_mes = "Used aquifer conductance at "//num_str//" river cells without river bed."
            call write_logf(err_mes)
          end if
          deallocate(num_str, err_mes)
        end if
      end if
    end if

    if (allocated(st_bcnd%rive2calc)) then
      deallocate(st_bcnd%rive2calc)
    end if
    allocate(st_bcnd%rive2calc(st_bcnd%rive_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rive_num
      st_bcnd%rive2calc(i) = st_bcnd%rive2cals(i)
    end do
    !$omp end parallel do

    if (st_rivf_type%bedk > 0) then
      ! -- Check the column partition (col_part)
        call check_col_part()
      low_num = 0 ; low_ij = huge(low_ij) ; low_z(:) = DZERO
      do i = 1, st_bcnd%rive_num
        s = st_bcnd%rive2cals(i) ; c = s
        if (st_forc%rive_bedt(i) > DZERO) then
          bed_bot = st_forc%rive_bott(i) - st_forc%rive_bedt(i)
          do while (bed_bot <= st_geom%cell_bot(c) .and. st_geom%cell_down(c) > 0)
            c = st_geom%cell_down(c)
          end do
          if (bed_bot <= st_geom%cell_bot(c)) then
            low_num = low_num + 1
            if (st_conn%loc2glo_ij(s) < low_ij) then
              low_ij = st_conn%loc2glo_ij(s)
              low_z(1) = bed_bot*len_scal + z_base
              low_z(2) = st_geom%cell_bot(c)*len_scal + z_base
            end if
          end if
        end if
        st_bcnd%rive2calc(i) = c
      end do
#ifdef MPI_MSG
      ! -- Minimum value for MPI (val)
        call mpimin_val(low_ij, "river bed below the cells", min_ij)
      if (low_ij /= min_ij) then
        low_z(:) = DZERO
      end if
      ! -- Sum value for MPI (val)
        call mpisum_val(low_num, "river bed below the cells", sum_lown)
        call mpisum_val(low_z, "river bed below the cells", sum_z)
#else
      sum_lown = low_num ; min_ij = low_ij ; sum_z(:) = low_z(:)
#endif
      if (st_mpi%rank == 0 .and. sum_lown > 0) then
        write(low_mes,'(a,i0,a,2(i0,a),2(g0.6,a))') "River bed bottom is below the lowest "//&
          "cell at ", sum_lown, " river cells, first at (", mod(min_ij-1, st_grid%nx)+1, ",",&
          (min_ij-1)/st_grid%nx+1, "): bed bottom ", sum_z(1), " m, cell bottom ", sum_z(2),&
          " m."
        call write_err_stop(trim(low_mes))
      end if
    end if

  end subroutine set_rive_bed

  subroutine set_lawl_info()
  !*********************************************************************************************
  ! set_lawl_info -- Set lake water level information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_lawl
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_lake%cflag%wl(ncals))
    allocate(st_lake%calc%wl(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      st_lake%cflag%wl(i) = 0
      st_lake%calc%wl(i) = SNOVAL
    end do
    !$omp end parallel do
    ! -- Assign lake water level value
      call assign_rilav(st_lakf_type%wlev, 2, st_lawl, st_lake%num%wl, st_lake%cflag%wl,&
                        st_lake%calc%wl)
    ! -- Check input nan (input_nan)
      call check_input_nan(st_lake%calc%wl, "lake water level")

  end subroutine set_lawl_info

  subroutine set_labl_info()
  !*********************************************************************************************
  ! set_labl_info -- Set lake bottom level information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_labl
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_lake%cflag%bl(ncals))
    allocate(st_lake%calc%bl(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      st_lake%cflag%bl(i) = 0
      st_lake%calc%bl(i) = SNOVAL
    end do
    !$omp end parallel do
    ! -- Assign lake bottom level value
      call assign_rilav(st_lakf_type%blev, 2, st_labl, st_lake%num%bl, st_lake%cflag%bl,&
                        st_lake%calc%bl)
    ! -- Check input nan (input_nan)
      call check_input_nan(st_lake%calc%bl, "lake bottom level")

  end subroutine set_labl_info

  subroutine set_lawd_info()
  !*********************************************************************************************
  ! set_lawd_info -- Set lake water depth information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_lawd
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_lakf_type%wdep > 0) then
      allocate(st_lake%cflag%wd(ncals))
      allocate(st_lake%calc%wd(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_lake%cflag%wd(i) = 0
        st_lake%calc%wd(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign lake water depth value
        call assign_rilav(st_lakf_type%wdep, 0, st_lawd, st_lake%num%wd, st_lake%cflag%wd,&
                          st_lake%calc%wd)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%wd, "lake water depth")
    end if

  end subroutine set_lawd_info

  subroutine set_laar_info()
  !*********************************************************************************************
  ! set_laar_info -- Set lake area information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_laar
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_lakf_type%area > 0) then
      allocate(st_lake%cflag%ar(ncals))
      allocate(st_lake%calc%ar(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_lake%cflag%ar(i) = 0
        st_lake%calc%ar(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign lake area value
        call assign_rilav(st_lakf_type%area, 1, st_laar, st_lake%num%ar, st_lake%cflag%ar,&
                          st_lake%calc%ar)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%ar, "lake area")
    end if

  end subroutine set_laar_info

  subroutine set_labk_info()
  !*********************************************************************************************
  ! set_labk_info -- Set lake bed conductivity information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_labk
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_lakf_type%bedk > 0) then
      allocate(st_lake%cflag%bk(ncals))
      allocate(st_lake%calc%bk(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_lake%cflag%bk(i) = 0
        st_lake%calc%bk(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign lake bed conductivity value
        call assign_rilav(st_lakf_type%bedk, 0, st_labk, st_lake%num%bk, st_lake%cflag%bk,&
                          st_lake%calc%bk)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%bk, "lake bed conductivity")
    end if

  end subroutine set_labk_info

  subroutine set_labt_info()
  !*********************************************************************************************
  ! set_labt_info -- Set lake bed thickness information
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: st_labt
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    if (st_lakf_type%bedt > 0) then
      allocate(st_lake%cflag%bt(ncals))
      allocate(st_lake%calc%bt(ncals))
      !$omp parallel do private(i)
      do i = 1, ncals
        st_lake%cflag%bt(i) = 0
        st_lake%calc%bt(i) = SNOVAL
      end do
      !$omp end parallel do
      ! -- Assign lake bed thickness value
        call assign_rilav(st_lakf_type%bedt, 0, st_labt, st_lake%num%bt, st_lake%cflag%bt,&
                          st_lake%calc%bt)
      ! -- Check input nan (input_nan)
        call check_input_nan(st_lake%calc%bt, "lake bed thickness")
    end if

  end subroutine set_labt_info

  subroutine set_lake_bed()
  !*********************************************************************************************
  ! set_lake_bed -- Set lake bed conductivity and thickness
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i, s, c, miss_num, bad_num, sum_missn, sum_badn
    integer(I4) :: low_num, sum_lown, low_ij, min_ij
    real(DP) :: bed_bot, low_z(2), sum_z(2)
    character(200) :: low_mes
    logical :: bed_flag
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
    if (allocated(st_forc%lake_hydk)) then
      deallocate(st_forc%lake_hydk)
    end if
    if (allocated(st_forc%lake_bedt)) then
      deallocate(st_forc%lake_bedt)
    end if
    allocate(st_forc%lake_hydk(st_bcnd%lake_num), st_forc%lake_bedt(st_bcnd%lake_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%lake_num
      st_forc%lake_hydk(i) = st_hydr%hydf_surf(st_bcnd%lake2cals(i))
      st_forc%lake_bedt(i) = DZERO
    end do
    !$omp end parallel do

    if (st_lakf_type%bedk > 0) then
      bed_flag = allocated(st_lake%cflag%bk) .and. allocated(st_lake%cflag%bt)
      miss_num = 0 ; bad_num = 0
      !$omp parallel do private(i, s) reduction(+:miss_num, bad_num)
      do i = 1, st_bcnd%lake_num
        s = st_bcnd%lake2cals(i)
        if (.not. bed_flag) then
          miss_num = miss_num + 1
        else if (st_lake%cflag%bk(s) /= 1 .or. st_lake%cflag%bt(s) /= 1) then
          miss_num = miss_num + 1
        else if (st_lake%calc%bk(s) < DZERO .or. st_lake%calc%bt(s) <= DZERO) then
          bad_num = bad_num + 1
        else
          st_forc%lake_hydk(i) = st_lake%calc%bk(s)
          st_forc%lake_bedt(i) = st_lake%calc%bt(s)
        end if
      end do
      !$omp end parallel do
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(miss_num, "lake cell without lake bed", sum_missn)
        call mpisum_val(bad_num, "lake cell with invalid lake bed", sum_badn)
#else
      sum_missn = miss_num ; sum_badn = bad_num
#endif
      if (st_mpi%rank == 0) then
        if (sum_badn > 0) then
          call write_err_stop("Input a non-negative lake bed conductivity and a positive "//&
                              "lake bed thickness.")
        else if (sum_missn > 0) then
          allocate(character(get_ilen(sum_missn)) :: num_str)
          allocate(character(0) :: err_mes)
          call conv_i2s(sum_missn, num_str)
          if (st_schm%lbed_type == 0) then
            err_mes = "Lake bed conductivity or thickness is missing at "//num_str//&
                      " lake cells."
            call write_err_stop(err_mes)
          else
            err_mes = "Used aquifer conductance at "//num_str//" lake cells without lake bed."
            call write_logf(err_mes)
          end if
          deallocate(num_str, err_mes)
        end if
      end if
    end if

    if (allocated(st_bcnd%lake2calc)) then
      deallocate(st_bcnd%lake2calc)
    end if
    allocate(st_bcnd%lake2calc(st_bcnd%lake_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%lake_num
      st_bcnd%lake2calc(i) = st_bcnd%lake2cals(i)
    end do
    !$omp end parallel do

    if (st_lakf_type%bedk > 0) then
      ! -- Check the column partition (col_part)
        call check_col_part()
      low_num = 0 ; low_ij = huge(low_ij) ; low_z(:) = DZERO
      do i = 1, st_bcnd%lake_num
        s = st_bcnd%lake2cals(i) ; c = s
        if (st_forc%lake_bedt(i) > DZERO) then
          bed_bot = st_forc%lake_bott(i) - st_forc%lake_bedt(i)
          do while (bed_bot <= st_geom%cell_bot(c) .and. st_geom%cell_down(c) > 0)
            c = st_geom%cell_down(c)
          end do
          if (bed_bot <= st_geom%cell_bot(c)) then
            low_num = low_num + 1
            if (st_conn%loc2glo_ij(s) < low_ij) then
              low_ij = st_conn%loc2glo_ij(s)
              low_z(1) = bed_bot*len_scal + z_base
              low_z(2) = st_geom%cell_bot(c)*len_scal + z_base
            end if
          end if
        end if
        st_bcnd%lake2calc(i) = c
      end do
#ifdef MPI_MSG
      ! -- Minimum value for MPI (val)
        call mpimin_val(low_ij, "lake bed below the cells", min_ij)
      if (low_ij /= min_ij) then
        low_z(:) = DZERO
      end if
      ! -- Sum value for MPI (val)
        call mpisum_val(low_num, "lake bed below the cells", sum_lown)
        call mpisum_val(low_z, "lake bed below the cells", sum_z)
#else
      sum_lown = low_num ; min_ij = low_ij ; sum_z(:) = low_z(:)
#endif
      if (st_mpi%rank == 0 .and. sum_lown > 0) then
        write(low_mes,'(a,i0,a,2(i0,a),2(g0.6,a))') "Lake bed bottom is below the lowest "//&
          "cell at ", sum_lown, " lake cells, first at (", mod(min_ij-1, st_grid%nx)+1, ",",&
          (min_ij-1)/st_grid%nx+1, "): bed bottom ", sum_z(1), " m, cell bottom ", sum_z(2),&
          " m."
        call write_err_stop(trim(low_mes))
      end if
    end if

  end subroutine set_lake_bed

  subroutine set_rech_root(in_time)
  !*********************************************************************************************
  ! set_rech_root -- Set recharge root cells
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: DONE
    ! -- inout
    real(DP), intent(in), optional :: in_time
    ! -- local
    integer(I4) :: i, s, c, k, neg_num, bad_num, sum_negn, sum_badn, bad_ij, min_ij
    real(DP), parameter :: RFRA_TOL = 1.00E-05_DP
    real(DP) :: sum_rfra, bad_sum, sum_bads
    character(32) :: str_time
    character(200) :: bad_mes
    !-------------------------------------------------------------------------------------------
    ! -- Check the column partition (col_part)
      call check_col_part()

    if (allocated(st_bcnd%root_num)) then
      deallocate(st_bcnd%root_num)
    end if
    allocate(st_bcnd%root_num(ncals))
    neg_num = 0
    !$omp parallel do private(s, c, k) reduction(+:neg_num)
    do s = 1, ncals
      st_bcnd%root_num(s) = 0 ; c = s ; k = 0
      do while (c > 0)
        k = k + 1
        if (st_hydr%read_rfra(c) < DZERO) then
          neg_num = neg_num + 1
        else if (st_hydr%read_rfra(c) > DZERO) then
          st_bcnd%root_num(s) = k
        end if
        c = st_geom%cell_down(c)
      end do
    end do
    !$omp end parallel do

    bad_num = 0 ; bad_ij = huge(bad_ij) ; bad_sum = DZERO
    do i = 1, st_bcnd%rech_num
      s = st_bcnd%rech2cals(i) ; c = s ; sum_rfra = DZERO
      do k = 1, st_bcnd%root_num(s)
        sum_rfra = sum_rfra + st_hydr%read_rfra(c) ; c = st_geom%cell_down(c)
      end do
      if (abs(sum_rfra-DONE) > RFRA_TOL) then
        bad_num = bad_num + 1
        if (st_conn%loc2glo_ij(s) < bad_ij) then
          bad_ij = st_conn%loc2glo_ij(s) ; bad_sum = sum_rfra
        end if
      end if
    end do
#ifdef MPI_MSG
    ! -- Sum value for MPI (val)
      call mpisum_val(neg_num, "negative root fraction", sum_negn)
    ! -- Minimum value for MPI (val)
      call mpimin_val(bad_ij, "root fraction sum", min_ij)
    if (bad_ij /= min_ij) then
      bad_sum = DZERO
    end if
    ! -- Sum value for MPI (val)
      call mpisum_val(bad_num, "root fraction sum", sum_badn)
      call mpisum_val(bad_sum, "root fraction sum", sum_bads)
#else
    sum_negn = neg_num ; sum_badn = bad_num ; min_ij = bad_ij ; sum_bads = bad_sum
#endif
    if (st_mpi%rank == 0) then
      str_time = ""
      if (present(in_time)) then
        write(str_time,'(f0.3)') in_time
        str_time = " at "//trim(str_time)//trim(st_sim%cal_unit)
      end if
      if (sum_negn > 0) then
        call write_err_stop("Input a non-negative root fraction"//trim(str_time)//".")
      else if (sum_badn > 0) then
        write(bad_mes,'(a,i0,a,2(i0,a),g0.6,a)') "Root fraction does not sum to one at ",&
          sum_badn, " columns, first at (", mod(min_ij-1, st_grid%nx)+1, ",",&
          (min_ij-1)/st_grid%nx+1, "): sum ", sum_bads, trim(str_time)//"."
        call write_err_stop(trim(bad_mes))
      end if
    end if

  end subroutine set_rech_root

  subroutine set_rive_bott()
  !*********************************************************************************************
  ! set_rive_bott -- Set river bottom
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    character(:), allocatable :: err_mes
    !-------------------------------------------------------------------------------------------
    if (ride_given) then
      ! -- Calculate bottom level from surface level (blsl)
        call calc_blsl(st_rive%cflag%de, st_rive%calc%de, st_rive%cflag%bl, st_rive%num%bl,&
                       st_rive%calc%bl)
      rive_blev_dept = .true.
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "River bottom level is calculated from surface elevation and river depth."
        call write_logf(err_mes)
      end if
    else if (riwl_given .and. riwd_given) then
      ! -- Calculate bottom level from water level and water depth (blld)
        call calc_blld(st_rive%cflag%wl, st_rive%cflag%wd, st_rive%calc%wl, st_rive%calc%wd,&
                       st_rive%cflag%bl, st_rive%num%bl, st_rive%calc%bl)
      rive_blev_wdep = .true.
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "River bottom level is calculated from water level and water depth."
        call write_logf(err_mes)
      end if
    else if (riwl_given .and. .not. riwd_given) then
      ! -- Calculate level from surface (lsurf)
        call calc_lsurf(st_rive%cflag%wl, st_rive%cflag%bl, st_rive%num%bl, st_rive%calc%bl)
      rive_blev_surf = .true.
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "River bottom level is setted to surface elevation."
        call write_logf(err_mes)
      end if
    else if (.not. riwl_given .and. riwd_given .and. st_mpi%rank == 0) then
      allocate(character(0) :: err_mes)
      err_mes = "Only specified river water depth."
      call write_err_stop(err_mes)
    end if

    if (allocated(err_mes)) then
      deallocate(err_mes)
    end if

  end subroutine set_rive_bott

  subroutine set_rive_wlevel()
  !*********************************************************************************************
  ! set_rive_wlevel -- Set river water level
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
    if (.not. riwl_given .and. (ribl_given .or. rive_blev_dept) .and. riwd_given) then
      ! -- Calculate water level from bottom level and water depth (wlbd)
        call calc_wlbd(st_rive%cflag%bl, st_rive%cflag%wd, st_rive%calc%bl, st_rive%calc%wd,&
                       st_rive%cflag%wl, st_rive%num%wl, st_rive%calc%wl)
      rive_wlev_wdep = .true.
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_rive%num%wl, "river water level", sum_riwln)
#else
      sum_riwln = st_rive%num%wl
#endif
      if (st_mpi%rank == 0) then
        call write_logf("River water level is calculated from bottom level.")
        allocate(character(get_ilen(sum_riwln)) :: num_str)
        allocate(character(0) :: err_mes)
        call conv_i2s(sum_riwln, num_str)
        err_mes = "Set "//num_str//" river water level."
        call write_logf(err_mes)
      end if
    else if (.not. riwl_given .and. (ribl_given .or. rive_blev_dept) .and. ride_given) then
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "Not calculated river water level from river bottom level and river depth."
        call write_err_stop(err_mes)
      end if
    else if (.not. riwl_given .and. ribl_given .and. .not. ride_given) then
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "Not calculated river water level from only river bottom level."
        call write_err_stop(err_mes)
      end if
    end if

    if (allocated(err_mes)) then
      deallocate(err_mes)
    end if

    if (allocated(num_str)) then
      deallocate(num_str)
    end if

  end subroutine set_rive_wlevel

  subroutine set_lake_wblevel()
  !*********************************************************************************************
  ! set_lake_wblevel -- Set lake water or bottom level
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    character(:), allocatable :: num_str, err_mes
    !-------------------------------------------------------------------------------------------
    if (.not. lawl_given .and. labl_given .and. lawd_given) then
      ! -- Calculate water level from bottom level and water depth (wlbd)
        call calc_wlbd(st_lake%cflag%bl, st_lake%cflag%wd, st_lake%calc%bl, st_lake%calc%wd,&
                       st_lake%cflag%wl, st_lake%num%wl, st_lake%calc%wl)
      lake_wlev_wdep = .true.
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_lake%num%wl, "lake water level", sum_lawln)
#else
      sum_lawln = st_lake%num%wl
#endif
      if (st_mpi%rank == 0) then
        call write_logf("Lake water level is calculated from bottom level.")
        allocate(character(get_ilen(sum_lawln)) :: num_str)
        allocate(character(0) :: err_mes)
        call conv_i2s(sum_lawln, num_str)
        err_mes = "Set "//num_str//" lake water level."
        call write_logf(err_mes)
      end if
    else if (lawl_given .and. .not. labl_given .and. lawd_given) then
      ! -- Calculate bottom level from water level and water depth (blld)
        call calc_blld(st_lake%cflag%wl, st_lake%cflag%wd, st_lake%calc%wl, st_lake%calc%wd,&
                       st_lake%cflag%bl, st_lake%num%bl, st_lake%calc%bl)
      lake_blev_wdep = .true.
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_lake%num%bl, "lake bottom level", sum_labln)
#else
      sum_labln = st_lake%num%bl
#endif
      if (st_mpi%rank == 0) then
        call write_logf("Lake bottom level is calculated from water level and water depth.")
        allocate(character(get_ilen(sum_labln)) :: num_str)
        allocate(character(0) :: err_mes)
        call conv_i2s(sum_labln, num_str)
        err_mes = "Set "//num_str//" lake bottom level."
        call write_logf(err_mes)
      end if
    else if (.not. lawl_given .and. .not. labl_given .and. lawd_given) then
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "Only specified lake water depth."
        call write_err_stop(err_mes)
      end if
    else if (.not. lawl_given .and. labl_given .and. .not. lawd_given) then
      ! -- Set level from surface (levsurf)
        call calc_lsurf(st_lake%cflag%bl, st_lake%cflag%wl, st_lake%num%wl, st_lake%calc%wl)
      lake_wlev_surf = .true.
#ifdef MPI_MSG
      ! -- Sum value for MPI (val)
        call mpisum_val(st_lake%num%wl, "lake water level", sum_lawln)
#else
      sum_lawln = st_lake%num%wl
#endif
      if (st_mpi%rank == 0) then
        call write_logf("Lake water level is setted to surface elevation.")
        allocate(character(get_ilen(sum_lawln)) :: num_str)
        allocate(character(0) :: err_mes)
        call conv_i2s(sum_lawln, num_str)
        err_mes = "Set "//num_str//" lake water level."
        call write_logf(err_mes)
      end if
    else if (lawl_given .and. .not. labl_given .and. .not. lawd_given) then
      if (st_mpi%rank == 0) then
        allocate(character(0) :: err_mes)
        err_mes = "Not calculated lake bottom level."
        call write_err_stop(err_mes)
      end if
    end if

    if (allocated(err_mes)) then
      deallocate(err_mes)
    end if

    if (allocated(num_str)) then
      deallocate(num_str)
    end if

  end subroutine set_lake_wblevel

  subroutine update_rive_wblevel()
  !*********************************************************************************************
  ! update_rive_wblevel -- Update river water and bottom level
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    if (rive_blev_dept) then
      ! -- Calculate bottom level from surface level (blsl)
        call calc_blsl(st_rive%cflag%de, st_rive%calc%de, st_rive%cflag%bl, st_rive%num%bl,&
                       st_rive%calc%bl)
    else if (rive_blev_wdep) then
      ! -- Calculate bottom level from water level and water depth (blld)
        call calc_blld(st_rive%cflag%wl, st_rive%cflag%wd, st_rive%calc%wl, st_rive%calc%wd,&
                       st_rive%cflag%bl, st_rive%num%bl, st_rive%calc%bl)
    else if (rive_blev_surf) then
      ! -- Calculate level from surface (lsurf)
        call calc_lsurf(st_rive%cflag%wl, st_rive%cflag%bl, st_rive%num%bl, st_rive%calc%bl)
    end if

    if (rive_wlev_wdep) then
      ! -- Calculate water level from bottom level and water depth (wlbd)
        call calc_wlbd(st_rive%cflag%bl, st_rive%cflag%wd, st_rive%calc%bl, st_rive%calc%wd,&
                       st_rive%cflag%wl, st_rive%num%wl, st_rive%calc%wl)
    end if

  end subroutine update_rive_wblevel

  subroutine update_lake_wblevel()
  !*********************************************************************************************
  ! update_lake_wblevel -- Update lake water and bottom level
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    if (lake_blev_wdep) then
      ! -- Calculate bottom level from water level and water depth (blld)
        call calc_blld(st_lake%cflag%wl, st_lake%cflag%wd, st_lake%calc%wl, st_lake%calc%wd,&
                       st_lake%cflag%bl, st_lake%num%bl, st_lake%calc%bl)
    end if

    if (lake_wlev_wdep) then
      ! -- Calculate water level from bottom level and water depth (wlbd)
        call calc_wlbd(st_lake%cflag%bl, st_lake%cflag%wd, st_lake%calc%bl, st_lake%calc%wd,&
                       st_lake%cflag%wl, st_lake%num%wl, st_lake%calc%wl)
    else if (lake_wlev_surf) then
      ! -- Set level from surface (levsurf)
        call calc_lsurf(st_lake%cflag%bl, st_lake%cflag%wl, st_lake%num%wl, st_lake%calc%wl)
    end if

  end subroutine update_lake_wblevel

end module set_boundary

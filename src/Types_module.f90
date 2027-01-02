module types_module
  ! -- modules
  use kind_module, only: I4, SP, DP
  use constval_module, only: VARLEN

  implicit none
  private
  public :: mpi_set, sim_set, ctrl_set, schm_set, geom_set, time_set, grid_set, ftype_in
  public :: retn_in
  public :: parm_in, geog_in, rive_in, lake_in, path_in, retn_path, parm_path, geog_path
  public :: retn_fnum, parm_fnum, geog_fnum, unit_in, clas_set, retn_set, parm_set, init_set
  public :: seal_set, surfb_set, well_set, surfw_set, step_flag, ftype_out, path_out, unit_out
  public :: out_time, out_step, msout_set, hydr_set, bcnd_set, forc_set, bflag_set, bcalc_set
  public :: bcount_set, rlbc_set, bfview_set, bound_fview
  public :: sol_set, kryl_set, amgt_set, coef_set, conn_set, gmap_set
  public :: matrix_int, matrix_real, prolo_vec, restr_vec, matrix_set

  type :: mpi_set
    integer(I4) :: totn, rank, comm
  end type mpi_set

  type :: sim_set
    integer(I4) :: sim_type, res_type, reg_type, reg_neib
    integer(I4) :: calen_type, sta_date(6), end_date(6)
    character(:), allocatable :: sim_name, cal_unit, reg_name, inact_name
    real(DP) :: end_time, ini_step, min_step, max_step, inc_fact, dec_fact, cal_fact
  end type sim_set

  type :: ctrl_set
    integer(I4) :: tstep_type, maxout_iter, picard_iter, maxinn_iter, precon_type, expd_type
    integer(I4) :: incr_iter, decr_iter, maxbeta_iter
    integer(I4) :: conv_type, noconv_type, datum_type, picard_btr, outstep_type
    integer(I4) :: nlevel, maxvcy_iter, amg_nlevel, max_sweep
    integer(I4) :: dilu_type, color_num, column_type
    integer(I4) :: noclas_flag = 0
    real(DP) :: criteria, errtol, res_abs_tol, res_rel_tol
    real(DP) :: dilu_shift, dsat_max, dstor_max
    real(DP) :: picard_btol, picard_bfact, picard_blim
    real(SP) :: jac_omega, amg_theta
  end type ctrl_set

  type :: schm_set
    integer(I4) :: krpos_type = 0
    integer(I4) :: stor_type = 1
    integer(I4) :: stor_avg_type = 0
    integer(I4) :: abyd_type = 0
    integer(I4) :: surfw_type = 2
    integer(I4) :: rbed_type = 0
    integer(I4) :: lbed_type = 0
    integer(I4) :: rech_dreg_type = 0
    integer(I4) :: rech_hort_type = 0
    integer(I4) :: rech_hort_form = 0
    integer(I4) :: rech_dunn_type = 0
    integer(I4) :: rech_geog_type = 0
    integer(I4) :: geog_flow_type = 0
    integer(I4) :: rech_root_type = 0
    integer(I4) :: well_head_type = 2
    integer(I4) :: well_bott_type = 1
    real(DP) :: abyd_ratio = 0.00_DP
    real(DP) :: krlin_head = 2.00E-03_DP
    real(DP) :: rech_dreg_hmin = 0.00_DP
    real(DP) :: rech_dreg_hwid = 0.00_DP
    real(DP) :: rech_hort_rwid = 0.00_DP
    real(DP) :: rech_dunn_hwid = 0.00_DP
    real(DP) :: rech_geog_hwid = 0.10_DP
  end type schm_set

  type :: geom_set
    real(DP), allocatable :: cell_vol(:)
    real(DP), allocatable :: surf_elev(:)
    real(DP), allocatable :: cell_top(:)
    real(DP), allocatable :: cell_cent(:)
    real(DP), allocatable :: cell_bot(:)
    integer(I4), allocatable :: cell_down(:), cell_next(:), cell_prev(:)
    real(DP), allocatable :: dis2face(:,:), face_area(:,:), area_r(:)
    real(DP), allocatable :: cell_lenx(:), cell_leny(:)
  end type geom_set

  type :: time_set
    integer(I4) :: now_date(6), out_iter, form_switch
    real(DP) :: current_t, inter_time, now_time
    real(DP) :: delt, delt_inv
    logical :: conv_flag
  end type time_set

  type :: grid_set
    integer(I4) :: nx, ny, nz, nxyz
    integer(I4) :: fnum
  end type grid_set

  type :: ftype_in
    integer(I4) :: grid, retn, parm, geog, init
    integer(I4) :: seal, rech, well, weks, weke, rive, lake
    integer(I4) :: prec, evap, mass, rfra, scrn
  end type ftype_in

  type :: retn_in
    integer(I4) :: vana, vann, resi
  end type retn_in

  type :: parm_in
    integer(I4) :: pakx, paky, pakz, pass, pats, rfra
  end type parm_in

  type :: geog_in
    integer(I4) :: geoz, geor, geoa, geob, geop, geoe
  end type geog_in

  type :: rive_in
    integer(I4) :: wlev, wdep, blev, dept, widt, leng, bedk, bedt
  end type rive_in

  type :: lake_in
    integer(I4) :: wlev, wdep, blev, area, bedk, bedt
  end type lake_in

  type :: path_in
    character(:), allocatable :: grid, retn, parm, geog, init
    character(:), allocatable :: seal, rech, well, weks, weke, rive, lake
    character(:), allocatable :: prec, evap, mass, rfra, scrn
  end type path_in

  type :: retn_path
    character(:), allocatable :: vana, vann, resi
  end type retn_path

  type :: parm_path
    character(:), allocatable :: pakx, paky, pakz, pass, pats, rfra
  end type parm_path

  type :: geog_path
    character(:), allocatable :: geoz, geor, geoa, geob, geop, geoe
  end type geog_path

  type :: retn_fnum
    integer(I4) :: vana, vann, resi
  end type retn_fnum

  type :: parm_fnum
    integer(I4) :: pakx, paky, pakz, pass, pats, rfra
  end type parm_fnum

  type :: geog_fnum
    integer(I4) :: geoz, geor, geoa, geob, geop, geoe
  end type geog_fnum

  type :: unit_in
    character(:), allocatable :: init, seal, rech, well, weks, weke, prec, evap, rfra
  end type unit_in

  type :: clas_set
    integer(I4) :: totn, fnum
    character(VARLEN), allocatable :: name(:)
    integer(I4), allocatable :: num(:)
    integer(I4), allocatable :: i(:,:), j(:,:), k(:,:)
  end type clas_set

  type :: retn_set
    integer(I4) :: totn, fnum
    character(VARLEN), allocatable :: name(:)
    real(SP), allocatable :: a(:), n(:), r(:)
  end type retn_set

  type :: parm_set
    integer(I4) :: totn, fnum
    character(VARLEN), allocatable :: name(:)
    real(SP), allocatable :: ksx(:), ksy(:), ksz(:), ss(:), ts(:)
  end type parm_set

  type :: init_set
    integer(I4) :: fnum
    real(SP) :: depth
    real(DP) :: multi, rest_time, rest_delt
  end type init_set

  type :: seal_set
    integer(I4) :: totn, fnum
    real(DP) :: etime, multi
    character(VARLEN), allocatable :: name(:)
    integer(I4), allocatable :: i(:), j(:), k(:)
    real(DP), allocatable :: value(:)
  end type seal_set

  type :: surfb_set
    integer(I4) :: totn, fnum
    real(SP) :: uni_conv
    real(DP) :: etime, multi
    character(VARLEN), allocatable :: name(:)
    real(SP), allocatable :: value(:)
  end type surfb_set

  type :: well_set
    integer(I4) :: totn, fnum
    real(SP) :: uni_conv
    real(DP) :: etime, multi
    integer(I4), allocatable :: i(:), j(:), k(:), ij(:), ks(:), ke(:)
    real(SP), allocatable :: value(:)
  end type well_set

  type :: surfw_set
    integer(I4) :: totn, fnum, inttype, intfnum
    real(DP) :: etime, multi, intstep
    character(VARLEN), allocatable :: name(:)
    integer(I4), allocatable :: i(:), j(:)
    real(DP), allocatable :: value(:)
    character(:), allocatable :: intpath
  end type surfw_set

  type :: step_flag
    integer(I4) :: seal, rech, well, prec, evap, riwl, riwd, ribl, ride, riwi, rile, ribk, ribt
    integer(I4) :: lawl, lawd, labl, laar, labk, labt, rfra, weks, weke
  end type step_flag

  type :: ftype_out
    integer(I4) :: srat, wtab, mass, velc, rivr, lakr, sufr, dunr, horr, seal, rech, well, calg
    integer(I4) :: wrat
  end type ftype_out

  type :: path_out
    character(:), allocatable :: conv, head, rest, srat, wtab, mass, velx, vely, velz
    character(:), allocatable :: rivr, lakr, sufr, dunr, horr
    character(:), allocatable :: seal, well, rech, calg, wrat
  end type path_out

  type :: unit_out
    character(:), allocatable :: head, rest, srat, wtab, mass, velc
    character(:), allocatable :: rivr, lakr, sufr, dunr, horr
    character(:), allocatable :: seal, well, rech, wrat
  end type unit_out

  type :: out_time
    integer(I4) :: head, rest, srat, wtab, mass, velc, rivr, lakr, sufr, dunr, horr
    integer(I4) :: seal, well, rech, wrat
  end type out_time

  type :: out_step
    real(DP) :: head, rest, srat, wtab, mass, velc, rivr, lakr, sufr, dunr, horr
    real(DP) :: seal, well, rech, wrat
  end type out_step

  type :: msout_set
    real(DP), allocatable :: sto(:), con(:), sea(:), wel(:), rec(:), sur(:), riv(:)
    real(DP), allocatable :: lak(:), tot(:)
  end type msout_set

  type :: hydr_set
    real(SP), allocatable :: read_vana(:), read_vann(:), read_resi(:)
    real(SP), allocatable :: read_hydx(:), read_hydy(:), read_hydz(:)
    real(SP), allocatable :: read_spst(:), read_pors(:), read_rfra(:)
    real(DP), allocatable :: read_init(:)
    real(DP), allocatable :: surf_bott(:), surf_reli(:), surf_parm(:)
    real(DP), allocatable :: surf_parb(:), surf_drain(:), wet_bott_rati(:), wet_cell_head(:)
    real(DP), allocatable :: surf_mean(:), bott_loss(:), loss_rati(:)
    real(DP), allocatable :: sat_hydf(:), hydf_surf(:), abyd_surf(:), abyd_well(:)
    real(DP), allocatable :: well_rati(:), deri_well(:)
    real(DP), allocatable :: open_top(:), open_bott(:), wcell_bott(:)
    real(DP), allocatable :: area_dis(:), conn_dis(:), surf_area(:), rech_area(:)
    real(DP), allocatable :: surf_net(:), rech_net(:)
    real(DP), allocatable :: sea_hydf(:), sea_dis(:), sea_abyd(:), sea_krpos(:)
    real(DP), allocatable :: surf_top(:)
    real(DP), allocatable :: abyd_conn(:), hydf_conn(:), inv_dis(:)
    real(DP), allocatable :: abyd_seal(:), hydf_seal(:), dis_seal(:), krpos_seal(:)
  end type hydr_set

  type :: bcnd_set
    integer(I4) :: rech_num = 0, well_num = 0, prec_num = 0
    integer(I4) :: evap_num = 0, rive_num = 0, lake_num = 0
    integer(I4) :: seal_num, surf_num = 0
    integer(I4), allocatable :: rech2cals(:), rive2cals(:), lake2cals(:), rive2calc(:)
    integer(I4), allocatable :: lake2calc(:), root_num(:)
    integer(I4), allocatable :: rech_cflag(:), prec_cflag(:), evap_cflag(:)
    integer(I4), allocatable :: well_index(:), well_conn(:)
    integer(I4), allocatable :: sea2cal(:), sea2sea(:)
    integer(I4), allocatable :: seal2calc(:), seal2seal(:)
  end type bcnd_set

  type :: forc_set
    real(DP), allocatable :: read_head(:), abyd_rive(:), abyd_lake(:)
    real(DP), allocatable :: calc_rech(:), dunn_rati(:), hort_fcap(:)
    real(DP), allocatable :: rive_head(:), rive_bott(:), rive_area(:)
    real(DP), allocatable :: rive_hydk(:), rive_bedt(:)
    real(DP), allocatable :: lake_head(:), lake_bott(:), lake_area(:)
    real(DP), allocatable :: lake_hydk(:), lake_bedt(:)
    real(DP), allocatable :: read_seal(:)
    real(SP), allocatable :: read_rech(:), read_well(:)
    real(SP), allocatable :: read_prec(:), read_evap(:)
    real(DP), allocatable :: well_top(:), well_bott(:), calc_well(:)
  end type forc_set

  type :: bflag_set
    integer(I4), allocatable :: wl(:), wd(:), bl(:), de(:), wi(:), le(:), ar(:), bk(:), bt(:)
  end type bflag_set

  type :: bcalc_set
    real(DP), allocatable :: wl(:), wd(:), bl(:), de(:), wi(:), le(:), ar(:), bk(:), bt(:)
  end type bcalc_set

  type :: bcount_set
    integer(I4) :: wl = 0, wd = 0, bl = 0, de = 0, wi = 0, le = 0, ar = 0, bk = 0, bt = 0
  end type bcount_set

  type :: rlbc_set
    type(bflag_set) :: cflag
    type(bcalc_set) :: calc
    type(bcount_set) :: num
  end type rlbc_set

  type :: bfview_set
    integer(I4) :: wl = 0, wd = 0, bl = 0, de = 0, wi = 0, le = 0, ar = 0, bk = 0, bt = 0
  end type bfview_set

  type :: bound_fview
    integer(I4) :: seal = 0, rech = 0, well = 0, prec = 0, evap = 0, rfra = 0
  end type bound_fview

  type :: sol_set
    real(DP), allocatable :: head_old(:)
    real(DP), allocatable :: surf_head(:), surf_old(:), surf_rati(:)
    real(DP), allocatable :: head_new(:), head_pre(:), head_change(:)
    real(DP), allocatable :: srat_new(:), rel_perm(:)
    real(DP), allocatable :: stor_old(:), stor_new(:)
  end type sol_set

  type :: kryl_set
    real(DP), allocatable :: resi(:)
    real(DP), allocatable :: d(:), z(:), p(:), q(:)
    real(DP), allocatable :: v(:), rs(:), t(:), x_rmin(:)
  end type kryl_set

  type :: amgt_set
    real(DP), allocatable :: tmp_diag(:), tmp_x(:), tmp_rhs(:), tmp_resi(:)
    real(DP), allocatable :: tmp_rhs_coa(:), tmp_corr(:), tmp_lumat(:)
    real(DP), allocatable :: smth_resi(:), smth_corr(:)
    real(DP), allocatable :: save_rhs(:), dilu_d(:)
  end type amgt_set

  type :: coef_set
    real(DP), allocatable :: dkr_dpsi(:), dstor_dpsi(:)
    real(DP), allocatable :: temp_rhs(:)
    real(DP), allocatable :: stod(:), cond(:), sead(:), dmats(:)
    real(DP), allocatable :: rivd(:), lakd(:), surd(:), recd(:), weld(:)
    real(DP), allocatable :: over_riv(:), deri_r(:), deri_ks_riv(:), delh_r(:)
    real(DP), allocatable :: rel_riv(:), tran_riv(:), dkr_riv(:)
    real(DP), allocatable :: over_lak(:), deri_l(:), deri_ks_lak(:), delh_l(:)
    real(DP), allocatable :: rel_lak(:), tran_lak(:), dkr_lak(:)
    real(DP), allocatable :: over_sur(:), deri_s(:), deri_ks_sur(:), delh_s(:), tran_sur(:)
    real(DP), allocatable :: deri_sea(:), deri_ks_sea(:), delh_sea(:)
    real(DP), allocatable :: rel_sea(:), tran_sea(:), deri_wrat(:)
  end type coef_set

  type :: matrix_int
    integer(I4) :: unknow
    integer(I4) :: lunum
    integer(I4), allocatable :: offrow(:)
    integer(I4), allocatable :: offind(:)
  end type matrix_int

  type :: matrix_real
    real(DP), allocatable :: dmat(:)
    real(DP), allocatable :: lumat(:)
    real(DP), allocatable :: x(:)
    real(DP), allocatable :: rhs(:)
  end type matrix_real

  type :: prolo_vec
    integer(I4), allocatable :: pindex(:)
    integer(I4), allocatable :: poffrow(:)
    real(DP), allocatable :: pval(:)
  end type prolo_vec

  type :: restr_vec
    integer(I4), allocatable :: rindex(:)
    integer(I4), allocatable :: roffrow(:)
    real(DP), allocatable :: rval(:)
  end type restr_vec

  type :: matrix_set
    integer(I4) :: nreg_num = 0
    integer(I4) :: ncolor = 1
    integer(I4), allocatable :: dir_conn(:), dir_seal(:)
    integer(I4), allocatable :: left_offr(:), right_offr(:)
    integer(I4), allocatable :: pos_cell(:), cell_pos(:), color_ind(:), column_ind(:)
    integer(I4), allocatable :: low_ind(:), low_row(:), low_lupos(:), low_pair(:)
    integer(I4), allocatable :: upp_ind(:), upp_row(:), upp_lupos(:)
    type(matrix_int), allocatable :: crs_index(:)
    type(matrix_real), allocatable :: array_var(:)
    type(prolo_vec), allocatable :: pro_var(:)
    type(restr_vec), allocatable :: res_var(:)
  end type matrix_set

  type :: gmap_set
    integer(I4) :: table_num = 0
    integer(I4), allocatable :: table_key(:), table_val(:)
  end type gmap_set

  type :: conn_set
    integer(I4), allocatable :: clas_flag(:,:)
    integer(I4), allocatable :: calc2reg(:)
    integer(I4), allocatable :: loc2glo_ijk(:), loc2glo_ij(:)
    type(gmap_set) :: glo2loc_map
  end type conn_set

end module types_module

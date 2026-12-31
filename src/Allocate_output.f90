module allocate_output
  ! -- modules
  use kind_module, only: I4, DP
  use constval_module, only: DZERO
  use types_module, only: msout_set
  use utility_module, only: gpu_run
  use set_cell, only: ncalc, ncals
  use set_condition, only: st_bcnd
  use assign_calc, only: msout_tnum

  implicit none
  private
  public :: allocate_outvar, enter_gpu_outvar
  public :: allocate_wtab, allocate_mass, allocate_velc, allocate_rivr, allocate_lakr
  public :: allocate_sufr, allocate_dunr, allocate_horr, allocate_sear, allocate_recr
  public :: allocate_welr, allocate_wrat

  integer(I4), allocatable, public :: res_snum(:), res_rnum(:), res_wnum(:)
  real(DP), public :: rive_sumtime, lake_sumtime, surf_sumtime, dunn_sumtime, hort_sumtime
  real(DP), allocatable, public :: wtable(:), wratio(:)
  real(DP), allocatable, public :: pointv(:,:), facev(:,:)
  real(DP), allocatable, public :: roff_rive(:), roff_lake(:), roff_surf(:), roff_dunn(:)
  real(DP), allocatable, public :: roff_hort(:)
  real(DP), allocatable, public :: res_seal(:), res_rech(:), res_well(:)
  character(:), allocatable, public :: ms_head
  type(msout_set), public :: st_msloc, st_msglo

  contains

  subroutine allocate_outvar()
  !*********************************************************************************************
  ! allocate_outvar -- Allocate output variable
  !*********************************************************************************************
    ! -- modules
    use initial_module, only: in_type, out_type, st_in_type, st_out_type
    use assign_calc, only: massout_name
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    ! water table file
    if (st_out_type%wtab == out_type(2)) then
      ! -- Allocate water table (wtab)
        call allocate_wtab()
    end if

    ! massbalance file
    if (st_out_type%mass == out_type(1)) then
      if (st_in_type%mass /= in_type(7) .and. st_in_type%mass /= in_type(1)) then
        allocate(massout_name(msout_tnum))
        !$omp parallel
        !$omp do private(i)
        do i = 1, msout_tnum
          massout_name(i) = ""
        end do
        !$omp end do
        !$omp do private(i)
        do i = 1, msout_tnum
          write(massout_name(i),*) i
        end do
        !$omp end do
        !$omp end parallel
      else if (st_in_type%mass == in_type(7)) then
        allocate(massout_name(1))
        massout_name(1) = "whole area"
      end if

      do i = 1, msout_tnum
        if (i == 1) then
          ms_head = trim(adjustl(massout_name(i)))
        else
          ms_head = trim(adjustl(ms_head))//",,,,,,,,,"//trim(adjustl(massout_name(i)))
        end if
      end do
      ! -- Allocate massbalance (mass)
        call allocate_mass()
    end if

    ! velocity file
    if (st_out_type%velc == out_type(3)) then
      ! -- Allocate velocity (velc)
        call allocate_velc()
    end if

    ! river runoff file
    if (st_out_type%rivr == out_type(2)) then
      ! -- Allocate river runoff (rivr)
        call allocate_rivr()
    end if

    ! lake runoff file
    if (st_out_type%lakr == out_type(2)) then
      ! -- Allocate lake runoff (lakr)
        call allocate_lakr()
    end if

    ! surface runoff file
    if (st_out_type%sufr == out_type(2)) then
      ! -- Allocate surface runoff (sufr)
        call allocate_sufr()
    end if

    ! dunne runoff file
    if (st_out_type%dunr == out_type(2)) then
      ! -- Allocate dunne runoff (dunr)
        call allocate_dunr()
    end if

    ! horton runoff file
    if (st_out_type%horr == out_type(2)) then
      ! -- Allocate horton runoff (horr)
        call allocate_horr()
    end if

    ! sea results file
    if (st_out_type%seal == out_type(3)) then
      ! -- Allocate seal results (sear)
        call allocate_sear()
    end if

    ! rech results file
    if (st_out_type%rech == out_type(2)) then
      ! -- Allocate recharge results (recr)
        call allocate_recr()
    end if

    ! well pumping results file
    if (st_out_type%well == out_type(3)) then
      ! -- Allocate well results (welr)
        call allocate_welr()
    end if

    ! wet part of the ground file
    if (st_out_type%wrat == out_type(2)) then
      ! -- Allocate wet part of the ground (wrat)
        call allocate_wrat()
    end if

  end subroutine allocate_outvar

  subroutine enter_gpu_outvar()
  !*********************************************************************************************
  ! enter_gpu_outvar -- Enter output variable on the GPU
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local

    !-------------------------------------------------------------------------------------------
    !$acc enter data copyin(st_msloc) if(gpu_run .and. allocated(st_msloc%sto))
    !$acc enter data copyin(st_msloc%sto, st_msloc%con, st_msloc%sea, st_msloc%wel,&
    !$acc   st_msloc%rec, st_msloc%sur, st_msloc%riv, st_msloc%lak)&
    !$acc   if(gpu_run .and. allocated(st_msloc%sto))
    !$acc enter data copyin(roff_rive) if(gpu_run .and. allocated(roff_rive))
    !$acc enter data copyin(roff_lake) if(gpu_run .and. allocated(roff_lake))
    !$acc enter data copyin(roff_surf) if(gpu_run .and. allocated(roff_surf))
    !$acc enter data copyin(roff_dunn) if(gpu_run .and. allocated(roff_dunn))
    !$acc enter data copyin(roff_hort) if(gpu_run .and. allocated(roff_hort))
    !$acc enter data copyin(res_seal, res_snum) if(gpu_run .and. allocated(res_seal))
    !$acc enter data copyin(res_rech, res_rnum) if(gpu_run .and. allocated(res_rech))
    !$acc enter data copyin(res_well, res_wnum) if(gpu_run .and. allocated(res_well))

  end subroutine enter_gpu_outvar

  subroutine allocate_wtab()
  !*********************************************************************************************
  ! allocate_wtab -- Allocate water table
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(wtable(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      wtable(i) = DZERO
    end do
    !$omp end parallel do

  end subroutine allocate_wtab

  subroutine allocate_mass()
  !*********************************************************************************************
  ! allocate_mass -- Allocate massbalance
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(st_msloc%sto(ncalc), st_msloc%con(ncalc), st_msloc%sea(ncalc))
    allocate(st_msloc%wel(ncalc), st_msloc%rec(ncals), st_msloc%sur(ncals))
    allocate(st_msloc%riv(ncals), st_msloc%lak(ncals))
    allocate(st_msglo%sto(msout_tnum), st_msglo%con(msout_tnum), st_msglo%sea(msout_tnum))
    allocate(st_msglo%wel(msout_tnum), st_msglo%rec(msout_tnum), st_msglo%sur(msout_tnum))
    allocate(st_msglo%riv(msout_tnum), st_msglo%lak(msout_tnum), st_msglo%tot(msout_tnum))
    !$omp parallel
    !$omp do private(i)
    do i = 1, ncalc
      st_msloc%sto(i) = DZERO ; st_msloc%con(i) = DZERO
      st_msloc%sea(i) = DZERO ; st_msloc%wel(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, ncals
      st_msloc%rec(i) = DZERO ; st_msloc%sur(i) = DZERO
      st_msloc%riv(i) = DZERO ; st_msloc%lak(i) = DZERO
    end do
    !$omp end do
    !$omp do private(i)
    do i = 1, msout_tnum
      st_msglo%sto(i) = DZERO ; st_msglo%con(i) = DZERO
      st_msglo%sea(i) = DZERO ; st_msglo%wel(i) = DZERO
      st_msglo%rec(i) = DZERO ; st_msglo%sur(i) = DZERO
      st_msglo%riv(i) = DZERO ; st_msglo%lak(i) = DZERO ; st_msglo%tot(i) = DZERO
    end do
    !$omp end do
    !$omp end parallel

  end subroutine allocate_mass

  subroutine allocate_velc()
  !*********************************************************************************************
  ! allocate_velc -- Allocate velocity
  !*********************************************************************************************
    ! -- modules
    use constval_module, only: FACE
    ! -- inout

    ! -- local
    integer(I4) :: j
    !-------------------------------------------------------------------------------------------
    allocate(pointv(ncalc,3), facev(ncalc,FACE))
    !$omp parallel
    !$omp do private(j)
    do j = 1, 3
      pointv(:,j) = DZERO
    end do
    !$omp end do
    !$omp do private(j)
    do j = 1, FACE
      facev(:,j) = DZERO
    end do
    !$omp end do
    !$omp end parallel

  end subroutine allocate_velc

  subroutine allocate_rivr()
  !*********************************************************************************************
  ! allocate_rivr -- Allocate river runoff
  !*********************************************************************************************
    ! -- modules
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(roff_rive(st_bcnd%rive_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rive_num
      roff_rive(i) = DZERO
    end do
    !$omp end parallel do

    rive_sumtime = DZERO

  end subroutine allocate_rivr

  subroutine allocate_lakr()
  !*********************************************************************************************
  ! allocate_lakr -- Allocate lake runoff
  !*********************************************************************************************
    ! -- modules
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(roff_lake(st_bcnd%lake_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%lake_num
      roff_lake(i) = DZERO
    end do
    !$omp end parallel do

    lake_sumtime = DZERO

  end subroutine allocate_lakr

  subroutine allocate_sufr()
  !*********************************************************************************************
  ! allocate_sufr -- Allocate surface runoff
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(roff_surf(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      roff_surf(i) = DZERO
    end do
    !$omp end parallel do

    surf_sumtime = DZERO

  end subroutine allocate_sufr

  subroutine allocate_dunr()
  !*********************************************************************************************
  ! allocate_dunr -- Allocate dunne runoff
  !*********************************************************************************************
    ! -- modules
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(roff_dunn(st_bcnd%rech_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      roff_dunn(i) = DZERO
    end do
    !$omp end parallel do

    dunn_sumtime = DZERO

  end subroutine allocate_dunr

  subroutine allocate_horr()
  !*********************************************************************************************
  ! allocate_horr -- Allocate horton runoff
  !*********************************************************************************************
    ! -- modules
    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(roff_hort(st_bcnd%rech_num))
    !$omp parallel do private(i)
    do i = 1, st_bcnd%rech_num
      roff_hort(i) = DZERO
    end do
    !$omp end parallel do

    hort_sumtime = DZERO

  end subroutine allocate_horr

  subroutine allocate_sear()
  !*********************************************************************************************
  ! allocate_sear -- Allocate sea results
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(res_seal(ncalc), res_snum(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      res_seal(i) = DZERO
      res_snum(i) = 0
    end do
    !$omp end parallel do

  end subroutine allocate_sear

  subroutine allocate_recr()
  !*********************************************************************************************
  ! allocate_recr -- Allocate recharge results
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(res_rech(ncals), res_rnum(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      res_rech(i) = DZERO
      res_rnum(i) = 0
    end do
    !$omp end parallel do

  end subroutine allocate_recr

  subroutine allocate_welr()
  !*********************************************************************************************
  ! allocate_welr -- Allocate well results
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(res_well(ncalc), res_wnum(ncalc))
    !$omp parallel do private(i)
    do i = 1, ncalc
      res_well(i) = DZERO
      res_wnum(i) = 0
    end do
    !$omp end parallel do

  end subroutine allocate_welr

  subroutine allocate_wrat()
  !*********************************************************************************************
  ! allocate_wrat -- Allocate wet part of the ground
  !*********************************************************************************************
    ! -- modules

    ! -- inout

    ! -- local
    integer(I4) :: i
    !-------------------------------------------------------------------------------------------
    allocate(wratio(ncals))
    !$omp parallel do private(i)
    do i = 1, ncals
      wratio(i) = DZERO
    end do
    !$omp end parallel do

  end subroutine allocate_wrat

end module allocate_output

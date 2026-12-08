! SUMMA - Structure for Unifying Multiple Modeling Alternatives
! Copyright (C) 2014-2020 NCAR/RAL; University of Saskatchewan; University of Washington
!
! This file is part of SUMMA
!
! For more information see: http://www.ral.ucar.edu/projects/summa
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

module mf6_coupling
  ! ****************************************************************************************
  ! *** The MODFLOW 6 side of the SUMMA <-> MODFLOW 6 coupling.
  ! ****************************************************************************************
  !
  ! Talks only to libmf6 and to a grid: per-HRU arrays in, per-HRU arrays out, no SUMMA data
  ! structures.  Used by summa_modflow6.f90, summa_modflow6_mpi.f90 and summa_simulation.f90.
  !
  ! One exchange per SUMMA data step, explicit with a one-step lag.  The driver writes the
  ! previous head into SUMMA as lowerBoundHead and advances SUMMA; mf6_step scatters the soil
  ! drainage into UZF and RCH, advances MODFLOW one step, and gathers the new head and the feedback
  ! fluxes per HRU.
  !
  !   &coupler
  !     mf6_model_name     = 'MYMODEL' ! GWF model name, as in mfsim.nam (upper case)
  !     rch_package_name   = 'RCHA'    ! RCH package name (READASARRAYS), as in the GWF name file
  !     uzf_package_name   = 'UZF'     ! UZF package below the soil column, one landflag-1 cell per column
  !     uze_package_name   = ''        ! GWE UZE package carrying UZF's infiltration temperature
  !     uzf_hold_days      = 1.0       ! days of drainage UZF takes at a time, at a constant rate
  !     base_ghb_package_name = ''     ! GHB, one row per top cell, for the implicit base exchange
  !     base_drn_package_name = ''     ! DRN, one row per top cell, for the implicit base exchange
  !     bflow_package_name = 'CHD'     ! shorthand for a one-entry role='baseflow' table below
  !     bnd_package_names  = 'CHD','DRN'                      ! up to MAXBND boundary packages
  !     bnd_package_roles  = 'baseflow','surface_discharge'    ! baseflow | surface_discharge | gw_et
  !     evt_package_name   = ''        ! EVT package driven with SUMMA's aquifer transpiration demand
  !     gwe_model_name     = ''        ! GWE model whose water-table temperature is SUMMA's aquifer temperature
  !     esl_package_name   = ''        ! GWE ESL package loaded with SUMMA's conduction out the soil base
  !     head_restart_read  = ''        ! initial head field, in place of IC/STRT
  !     head_restart_write = ''        ! final head field, for a later restart
  !     map_file           = ''        ! HRU->cell weights; blank builds a nearest-cell map
  !     mf6_epsg           = 0         ! WGS84 UTM code for reprojecting HRU lon/lat; 0 = none
  !     feedback           = .true.    ! .false. => one-way (SUMMA drainage -> MODFLOW only)
  !     diverged_head      = 100.0     ! m above its cell top a non-converged head may reach before the run stops
  !   /
  !
  ! DIS/TOP must be the base of SUMMA's soil column, so the two models share no pore space:
  ! SUMMA owns the saturated zone within the column and MODFLOW everything below.
  ! Where a cell's water table is below its UZF top, positive drainage enters UZF, uzf_hold_days' worth at a
  ! time at a constant rate over the next, so hourly pulses do not each start a wave; elsewhere it
  ! enters RCH.  The head restart carries that store and UZF's waves; a restart file without them
  ! starts UZF from THTI with an empty store.
  ! UZF's ET, groundwater ET and seepage must be off: EVT takes groundwater ET and SUMMA's presHead
  ! flux is the discharge into the column.  Rejected infiltration returns to the column base, and
  ! is added back onto the next step's drainage, which SUMMA reports net of it.
  !
  ! With base_ghb_package_name and base_drn_package_name set, MODFLOW solves the base exchange's
  ! response to its own new head: C (h_prev - h) through the GHB where the last head was at or above
  ! the top, C (top - h) through the DRN where it was below, C being SUMMA's base conductance.  What
  ! they move returns to the column base next step with the rejected recharge.  Without them a
  ! confined-storage head above the top swings each step.
  !
  ! Roles are summed when several packages share one, and are how SUMMA consumes a returned flux:
  ! baseflow reaches routing, surface_discharge enters the top soil layer, gw_et is groundwater
  ! evapotranspiration.  Restart paths resolve against the process working directory, not run_dir.
  !
  ! With gwe_model_name set, SUMMA's drainage temperature goes into RCH's one auxiliary variable,
  ! which GWE's SSM names as the recharge temperature, and into UZE's infiltration temperature
  ! (uze_package_name, required with UZF), and GWE's temperature at the water table comes
  ! back per HRU.  GWE runs in degrees Celsius; every temperature exchanged here is in kelvin.
  ! With esl_package_name also set, SUMMA's conduction out the soil base (W m-2) loads that ESL
  ! package at each cell's water-table node (W), so the heat SUMMA loses below is the heat GWE gains.
  !
  ! map_file format: one "iHRU cell weight" triple per line, cell being the row-major horizontal
  ! index (irow-1)*ncol + icol, weights normalised per HRU, blank lines and '#' ignored.
  ! Weights proportional to the intersected area conserve recharge volume on any domain.
  !
  ! libmf6 reads mfsim.nam from the process working directory and writes its output there, so each
  ! concurrent instance is given its own run_dir and this module enters and leaves it around every
  ! libmf6 call; run_dir = '.' means no directory change at all.
  !
  ! mf6_init .. repeated mf6_step .. mf6_finalize is one MODFLOW simulation, and the object may be
  ! initialized again for the next.  libmf6 is process-global, so only one coupler can be live.

  use, intrinsic :: iso_c_binding
  use soilLiqFlux_module, only: compressionLimiter  ! SUMMA's closure of the infiltrating area
  implicit none
  private

  public :: mf6_coupler_type
  public :: mf6_prepare_run_dir

  integer, parameter :: BMI_OK = 0

  ! Boundary-package roles: how SUMMA consumes a returned flux, independent of which package
  ! supplied it.  baseflow reaches routing, surface_discharge enters the top soil layer, gw_et is
  ! groundwater evapotranspiration.
  integer, parameter :: ROLE_BASEFLOW      = 1
  integer, parameter :: ROLE_SURFACE_DISCH = 2
  integer, parameter :: ROLE_GW_ET         = 3
  integer, parameter :: MAXBND             = 8     ! max boundary packages in the &coupler table
  double precision, parameter :: TFREEZE_K = 273.15d0  ! degrees Celsius to kelvin
  double precision, parameter :: BASE_BLEND = 0.1d0    ! soilLiqFlux's baseBlend: below it the base flux ignores the head (m)

  character(len=20), parameter :: ROLE_NAME(3) = [ character(len=20) :: &
      'baseflow', 'surface_discharge', 'gw_et' ]

  ! One head-dependent boundary package whose simulated flow feeds back to SUMMA.
  type :: mf6_bnd_type
    character(len=256)      :: name  = ''
    integer                 :: role  = 0
    logical                 :: found = .false.
    real(c_double), pointer :: simvals(:)  => null()   ! <MODEL>/<PKG>/SIMVALS  (m3 s-1, + into aquifer)
    integer(c_int), pointer :: nodelist(:) => null()   ! <MODEL>/<PKG>/NODELIST (REDUCED node numbers)
  end type mf6_bnd_type

  ! ------------------------------------------------------------------------------------
  ! MODFLOW 6 shared library (libmf6): bind directly to the exported C entry points.
  ! ------------------------------------------------------------------------------------
  interface
    integer(c_int) function mf6_initialize() bind(C, name="initialize")
      import :: c_int
    end function mf6_initialize
    integer(c_int) function mf6_finalize() bind(C, name="finalize")
      import :: c_int
    end function mf6_finalize
    integer(c_int) function mf6_get_current_time(t) bind(C, name="get_current_time")
      import :: c_int, c_double
      real(c_double), intent(out) :: t
    end function mf6_get_current_time
    integer(c_int) function mf6_get_end_time(t) bind(C, name="get_end_time")
      import :: c_int, c_double
      real(c_double), intent(out) :: t
    end function mf6_get_end_time
    integer(c_int) function mf6_get_time_step(dt) bind(C, name="get_time_step")
      import :: c_int, c_double
      real(c_double), intent(out) :: dt
    end function mf6_get_time_step
    integer(c_int) function mf6_prepare_time_step(dt) bind(C, name="prepare_time_step")
      import :: c_int, c_double
      real(c_double), intent(in) :: dt
    end function mf6_prepare_time_step
    integer(c_int) function mf6_do_time_step() bind(C, name="do_time_step")
      import :: c_int
    end function mf6_do_time_step
    integer(c_int) function mf6_finalize_time_step() bind(C, name="finalize_time_step")
      import :: c_int
    end function mf6_finalize_time_step
    integer(c_int) function mf6_get_value_ptr_double(addr, cptr) bind(C, name="get_value_ptr_double")
      import :: c_int, c_char, c_ptr
      character(kind=c_char), intent(in)    :: addr(*)
      type(c_ptr),           intent(inout) :: cptr
    end function mf6_get_value_ptr_double
    integer(c_int) function mf6_get_value_ptr_int(addr, cptr) bind(C, name="get_value_ptr_int")
      import :: c_int, c_char, c_ptr
      character(kind=c_char), intent(in)    :: addr(*)
      type(c_ptr),           intent(inout) :: cptr
    end function mf6_get_value_ptr_int
    integer(c_int) function mf6_get_var_itemsize(addr, n) bind(C, name="get_var_itemsize")
      import :: c_int, c_char
      character(kind=c_char), intent(in)  :: addr(*)
      integer(c_int),         intent(out) :: n
    end function mf6_get_var_itemsize
    integer(c_int) function mf6_get_var_nbytes(addr, n) bind(C, name="get_var_nbytes")
      import :: c_int, c_char
      character(kind=c_char), intent(in)  :: addr(*)
      integer(c_int),         intent(out) :: n
    end function mf6_get_var_nbytes
  end interface

  ! ------------------------------------------------------------------------------------
  ! POSIX working-directory calls, for run_dir (see "the run directory" above).
  ! ------------------------------------------------------------------------------------
  interface
    integer(c_int) function c_chdir(path) bind(C, name="chdir")
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: path(*)
    end function c_chdir
    type(c_ptr) function c_getcwd(buf, bufsize) bind(C, name="getcwd")
      import :: c_ptr, c_char, c_size_t
      character(kind=c_char), intent(out) :: buf(*)
      integer(c_size_t), value            :: bufsize
    end function c_getcwd
    integer(c_int) function c_atexit(handler) bind(C, name="atexit")
      import :: c_int, c_funptr
      type(c_funptr), value :: handler
    end function c_atexit
  end interface

  ! libmf6 stops the process with exit() on an input or run error; while inside a libmf6 call
  ! these let an atexit handler print MODFLOW's error report, which it writes only to mfsim.stdout
  logical, save :: in_libmf6 = .false.
  logical, save :: exit_report_set = .false.

  ! ------------------------------------------------------------------------------------
  ! One coupled MODFLOW 6 model.
  ! ------------------------------------------------------------------------------------
  type :: mf6_coupler_type
    private

    ! ---- configuration, from the &coupler namelist ----
    character(len=256)  :: mf6_model_name     = ''
    character(len=256)  :: rch_package_name   = 'RCHA'
    character(len=256)  :: uzf_package_name   = 'UZF'   ! UZF package below the soil column
    character(len=256)  :: uze_package_name   = ''      ! GWE UZE package for UZF's infiltration temperature
    double precision    :: uzf_hold_days      = 1.d0    ! days of drainage UZF takes at a time
    character(len=256)  :: base_ghb_package_name = ''   ! GHB for the base exchange where the head is at or above the top
    character(len=256)  :: base_drn_package_name = ''   ! DRN for the base exchange where the head is below the top
    character(len=256)  :: bflow_package_name = 'CHD'   ! back-compatible alias for a single role=baseflow entry
    character(len=256)  :: evt_package_name   = ''      ! EVT package driven with SUMMA's aquifer transpiration demand
    character(len=256)  :: gwe_model_name     = ''      ! GWE model carrying the aquifer temperature; blank = none
    character(len=256)  :: esl_package_name   = ''      ! GWE ESL package taking SUMMA's basal conduction; blank = none
    character(len=256)  :: map_file           = ''
    character(len=1024) :: head_restart_read  = ''    ! read the initial head field from here, overriding IC/STRT
    character(len=1024) :: head_restart_write = ''    ! write the final head field here, for a later restart
    integer             :: mf6_epsg           = 0
    double precision    :: diverged_head      = 100.d0   ! m above its cell top a non-converged head may reach before the run stops
    integer             :: n_noconv           = 0        ! MODFLOW steps that did not converge in this run
    character(len=1024) :: run_dir            = '.'      ! directory holding mfsim.nam ('.' = process cwd)
    character(len=1024) :: saved_dir          = ''       ! cwd to return to, while inside run_dir

    ! ---- what the driver needs to know; set by mf6_init ----
    logical, public :: feedback     = .true.   ! .false. => one-way (SUMMA drainage -> MODFLOW only)
    logical, public :: have_sy      = .false.  ! STO/SY found, so aquifer storage can be fed back
    logical, public :: have_bflow   = .false.  ! a role=baseflow package was found
    logical, public :: have_surfdis = .false.  ! a role=surface_discharge package was found
    logical, public :: have_gwet    = .false.  ! a role=gw_et package was found
    logical, public :: have_evt     = .false.  ! an EVT package is available to drive with SUMMA demand
    logical, public :: have_gwe     = .false.  ! a GWE model carries the aquifer temperature
    logical, public :: have_esl     = .false.  ! a GWE ESL package takes SUMMA's basal conduction
    logical, public :: have_base    = .false.  ! MODFLOW solves the base exchange, so the driver sends SUMMA's base conductance
    logical, public :: restarted    = .false.  ! heads came from head_restart_read, so step 1 has a known water table
    logical, public :: writes_restart = .false. ! head_restart_write is set; the driver writes SUMMA's restart to match

    ! ---- reprojection state for the built-in nearest-cell map (nHRU>1 only; see nearest_hru) ----
    integer :: utm_zone = 0
    logical :: utm_north = .true., use_utm = .false.

    ! ---- SUMMA-side geometry, kept because gather_head_to_hru needs it every step ----
    integer                       :: nHRU = 0
    double precision, allocatable :: hru_x(:), hru_y(:), hru_z(:)  ! HRU centroid lon/lat and surface elevation
    double precision, allocatable :: hru_area(:)                   ! per-HRU plan area from attributes.nc (m2)
    double precision, allocatable :: soil_thk(:)                   ! per-HRU SUMMA soil-column thickness (m)
    double precision, allocatable :: root_reach(:)                 ! per-HRU depth roots reach below the soil column (m)
    double precision, allocatable :: root_zone(:)                  ! per-HRU depth of SUMMA's infiltration-closure zone (m)
    real,             allocatable :: sy_hru(:)                     ! per-HRU MODFLOW specific yield (-), map-weighted
    logical,          allocatable :: blend_warned(:)               ! per-HRU: warned its mean head reached the blend

    integer :: nss_steps = 0                ! leading steady-state MODFLOW steps run before the coupled period
    real(c_double), allocatable :: head_rst(:)  ! restart heads, reapplied over a leading steady-state solve
    real(c_double), allocatable :: temp_rst(:)  ! restart temperatures, likewise

    ! ---- coupled budget diagnostic (see mf6_budget_report) ----
    logical          :: budget = .false.    ! report the per-step coupled budget
    double precision :: bud_sent = 0.d0     ! cumulative volume SUMMA sent as recharge (m3)
    double precision :: bud_taken = 0.d0    ! cumulative volume MODFLOW's RCH array and UZF received (m3)
    double precision :: bud_back(3) = 0.d0  ! cumulative volume returned, by role (m3)
    double precision :: bud_uzf = 0.d0      ! cumulative volume of that taken by UZF (m3)
    double precision :: bud_rej = 0.d0      ! cumulative volume UZF rejected, returned to the soil column (m3)
    double precision :: bud_base = 0.d0     ! cumulative volume the base exchange moved into the aquifer (m3)
    double precision :: bud_dt  = 0.d0      ! SUMMA data step (s)
    double precision :: bud_etdem = 0.d0    ! cumulative aquifer-transpiration demand sent (m3)
    double precision :: bud_heat_sent = 0.d0  ! cumulative heat SUMMA conducted out the soil base (J)
    double precision :: bud_heat_taken = 0.d0 ! cumulative heat GWE's ESL package received (J)
    double precision :: bud_held0 = 0.d0    ! UZF hold restored from the restart, not sent this run (m3)

    ! ---- MODFLOW 6 side ----
    real(c_double), pointer :: mf6_head(:) => null()      ! GWF dependent variable  <MODEL>/X       (REDUCED nodes)
    real(c_double), pointer :: mf6_rch(:)  => null()      ! RCH recharge array      <MODEL>/<RCH>/RECHARGE  (user cells, layer 1)
    integer(c_int), pointer :: mf6_mshape(:) => null()    ! DIS grid shape          <MODEL>/DIS/MSHAPE (nlay,nrow,ncol)
    integer(c_int), pointer :: mf6_nodered(:) => null()   ! DIS full->reduced node map <MODEL>/DIS/NODEREDUCED (present only when the grid is reduced)
    real(c_double), pointer :: mf6_sy(:) => null()        ! STO specific yield      <MODEL>/STO/SY  (REDUCED nodes)
    real(c_double), pointer :: mf6_evt(:) => null()       ! EVT max rate array      <MODEL>/<EVT>/RATE (user cells, READASARRAYS)
    real(c_double), pointer :: mf6_top(:) => null()       ! DIS top, soil-column base <MODEL>/DIS/TOP (REDUCED nodes)
    real(c_double), pointer :: mf6_temp(:) => null()      ! GWE temperature         <GWE>/X (degC, REDUCED nodes, then SFE reaches)
    real(c_double), pointer :: mf6_rch_temp(:) => null()  ! RCH recharge temperature __INPUT__/<MODEL>/<RCH>/AUXVAR (degC, user cells)
    real(c_double), pointer :: mf6_esl_rate(:) => null()  ! ESL energy loading      __INPUT__/<GWE>/<ESL>/SENERRATE (W, per list row)
    integer(c_int), pointer :: mf6_esl_node(:) => null()  ! ESL list nodes          <GWE>/<ESL>/NODELIST (REDUCED nodes)
    real(c_double), pointer :: bnrg_cell(:) => null()     ! basal conduction per horizontal cell (W m-2), owned here
    real(c_double), pointer :: uzf_sinf(:) => null()      ! UZF infiltration input    <MODEL>/<UZF>/SINF_PVAR (m s-1, per UZF cell)
    real(c_double), pointer :: uzf_celtop(:) => null()    ! UZF top                   <MODEL>/<UZF>/CELTOP (m, per UZF cell)
    real(c_double), pointer :: uzf_area(:) => null()      ! UZF plan area             <MODEL>/<UZF>/UZFAREA (m2, per UZF cell)
    real(c_double), pointer :: uzf_rejinf(:) => null()    ! UZF rejected infiltration <MODEL>/<UZF>/REJINF (m3 s-1, per UZF cell)
    real(c_double), pointer :: uze_temp(:) => null()      ! UZE infiltration temperature <GWE>/<UZE>/TEMPINFL (degC, per UZF cell)
    integer, allocatable    :: uzf_of_cell(:)             ! landflag-1 UZF cell of each horizontal cell, 0 if none
    real(c_double), allocatable :: uzf_held(:)            ! drainage held for UZF's next hold (m, per UZF cell)
    real(c_double), allocatable :: uzf_rate(:)            ! infiltration UZF takes over the current day (m s-1, per UZF cell)
    integer                 :: uzf_nbatch = 1             ! SUMMA steps in a UZF hold
    integer                 :: uzf_kstep  = 0             ! steps into the current UZF hold
    integer(c_int), pointer :: uzf_node(:) => null()      ! UZF cells' nodes          <MODEL>/<UZF>/NODELIST (REDUCED nodes)
    real(c_double), pointer :: uzf_celbot(:) => null()    ! UZF bottom                <MODEL>/<UZF>/CELBOT (m, per UZF cell)
    real(c_double), pointer :: uzf_watab(:) => null()     ! UZF water table           <MODEL>/<UZF>/WATAB (m, per UZF cell)
    real(c_double), pointer :: uzf_watabold(:) => null()  ! UZF last water table      <MODEL>/<UZF>/WATABOLD (m, per UZF cell)
    real(c_double), pointer :: uzf_wcnew(:) => null()     ! UZF mean water content    <MODEL>/<UZF>/WCNEW (-, per UZF cell)
    integer(c_int), pointer :: uzf_nwavst(:) => null()    ! UZF waves in use          <MODEL>/<UZF>/NWAVST (per UZF cell)
    real(c_double), pointer :: uzf_dpst(:) => null()      ! UZF wave depth            <MODEL>/<UZF>/UZDPST (m, nwav per UZF cell)
    real(c_double), pointer :: uzf_thst(:) => null()      ! UZF wave water content    <MODEL>/<UZF>/UZTHST (-, likewise)
    real(c_double), pointer :: uzf_flst(:) => null()      ! UZF wave flux             <MODEL>/<UZF>/UZFLST (m s-1, likewise)
    real(c_double), pointer :: uzf_spst(:) => null()      ! UZF wave speed            <MODEL>/<UZF>/UZSPST (m s-1, likewise)
    real(c_double), pointer :: uzf_thtr(:) => null()      ! UZF residual water content  <MODEL>/<UZF>/THTR (-, per UZF cell)
    real(c_double), pointer :: uzf_thts(:) => null()      ! UZF saturated water content <MODEL>/<UZF>/THTS (-, per UZF cell)
    real(c_double), allocatable :: uzf_rst(:)             ! restart UZF waves, water table, water content and hold
    integer, allocatable    :: uzf_rst_nwavst(:)          ! restart UZF waves in use
    integer                 :: uzf_rst_kstep = 0          ! restart steps into the UZF hold
    integer                 :: uzf_rst_nw = 0             ! restart waves per UZF cell, the most any cell uses
    real(c_double), allocatable :: uzf_rst_tht(:)         ! restart THTR then THTS, the range its water contents lie in
    logical                 :: grid_reduced = .false.

    ! ---- implicit base exchange: one GHB and one DRN row per top cell ----
    real(c_double), pointer :: ghb_bhead(:) => null()     ! GHB stage                 <MODEL>/<GHB>/BHEAD (m)
    real(c_double), pointer :: ghb_cond(:)  => null()     ! GHB conductance           <MODEL>/<GHB>/COND (m2 s-1)
    real(c_double), pointer :: ghb_q(:)     => null()     ! GHB flow                  <MODEL>/<GHB>/SIMVALS (m3 s-1, + into aquifer)
    integer(c_int), pointer :: ghb_node(:)  => null()     ! GHB rows' nodes           <MODEL>/<GHB>/NODELIST
    real(c_double), pointer :: drn_elev(:)  => null()     ! DRN elevation             <MODEL>/<DRN>/ELEV (m)
    real(c_double), pointer :: drn_cond(:)  => null()     ! DRN conductance           <MODEL>/<DRN>/COND (m2 s-1)
    real(c_double), pointer :: drn_q(:)     => null()     ! DRN flow                  <MODEL>/<DRN>/SIMVALS (m3 s-1, + into aquifer)
    integer(c_int), pointer :: drn_node(:)  => null()     ! DRN rows' nodes           <MODEL>/<DRN>/NODELIST
    integer, allocatable    :: ghb_cell(:), drn_cell(:)   ! horizontal cell of each row, 0 if none
    real(c_double), pointer :: cond_cell(:) => null()     ! base conductance per horizontal cell (s-1), owned here

    ! ---- head-dependent boundary packages fed back to SUMMA, by role ----
    integer              :: nbnd = 0
    type(mf6_bnd_type)   :: bnd(MAXBND)

    real(c_double), pointer :: cellx(:) => null(), celly(:) => null()
    real(c_double), pointer :: xorigin => null(), yorigin => null(), angrot => null()
    integer                 :: nlay = 0, nrow = 0, ncol = 0

    ! ---- HRU -> MODFLOW cell mapping (sparse) ----
    ! for HRU i, its contributing horizontal cells are map_cell(map_ptr(i):map_ptr(i+1)-1)
    ! with weights map_wgt(...) that sum to 1
    integer, allocatable        :: map_ptr(:)   ! size nHRU+1
    integer, allocatable        :: map_cell(:)  ! horizontal cell index  (irow-1)*ncol + icol
    real,    allocatable        :: map_wgt(:)
    real(c_double), allocatable :: cell_area(:) ! horizontal cell plan area (m2), for the recharge volume split

  contains
    procedure, public :: init       => mf6_init
    procedure, public :: step       => mf6_step
    procedure, public :: finalize   => mf6_finalize_coupler
    procedure, public :: grid_shape => mf6_grid_shape
    procedure, public :: restart_state => mf6_restart_state
    ! internals
    procedure, private :: read_config           => mf6_read_config
    procedure, private :: enter_run_dir         => mf6_enter_run_dir
    procedure, private :: leave_run_dir         => mf6_leave_run_dir
    procedure, private :: check_model           => mf6_check_model
    procedure, private :: check_hru_elevation   => mf6_check_hru_elevation
    procedure, private :: check_hru_area        => mf6_check_hru_area
    procedure, private :: share_area            => mf6_share_area
    procedure, private :: is_steady_state       => mf6_is_steady_state
    procedure, private :: head_restart_in       => mf6_head_restart_read
    procedure, private :: head_restart_out      => mf6_head_restart_write
    procedure, private :: uzf_restart_apply     => mf6_uzf_restart_apply
    procedure, private :: resolve_path          => mf6_resolve_path
    procedure, private :: budget_accumulate     => mf6_budget_accumulate
    procedure, private :: budget_report         => mf6_budget_report
    procedure, private :: build_map             => mf6_build_map
    procedure, private :: build_nearest_cell_map=> mf6_build_nearest_cell_map
    procedure, private :: read_map_file         => mf6_read_map_file
    procedure, private :: build_sy_hru          => mf6_build_sy_hru
    procedure, private :: scatter_drainage_to_rch => mf6_scatter_drainage_to_rch
    procedure, private :: init_uzf              => mf6_init_uzf
    procedure, private :: gather_reject_to_hru  => mf6_gather_reject_to_hru
    procedure, private :: init_base             => mf6_init_base
    procedure, private :: set_base_exchange     => mf6_set_base_exchange
    procedure, private :: gather_base_to_hru    => mf6_gather_base_to_hru
    procedure, private :: scatter_hru_to_array  => mf6_scatter_hru_to_array
    procedure, private :: gather_head_to_hru    => mf6_gather_head_to_hru
    procedure, private :: gather_aquifer_to_hru => mf6_gather_aquifer_to_hru
    procedure, private :: gather_boundary_to_hru=> mf6_gather_boundary_to_hru
    procedure, private :: gather_role_to_hru    => mf6_gather_role_to_hru
    procedure, private :: gather_gwet_limit    => mf6_gather_gwet_limit
    procedure, private :: gather_infil_limit    => mf6_gather_infil_limit
    procedure, private :: gather_temp_to_hru    => mf6_gather_temp_to_hru
    procedure, private :: scatter_nrg_to_esl    => mf6_scatter_nrg_to_esl
    procedure, private :: nearest_hru           => mf6_nearest_hru
    procedure, private :: top_active_node       => mf6_top_active_node
    procedure, private :: check_diverged        => mf6_check_diverged
    procedure, private :: to_reduced            => mf6_to_reduced
  end type mf6_coupler_type

contains

  ! ==================================================================================
  ! Read the &coupler namelist, start MODFLOW 6, and build the HRU -> cell map.
  !
  ! The HRU arrays are in the driver's own HRU order; everything handed back later by
  ! mf6_step is in that same order.
  ! ==================================================================================
  subroutine mf6_init(this, config_file, run_dir, nHRU, hru_x, hru_y, hru_z, soil_thk, &
                      nSummaSteps, summa_data_step, err, message, hru_area, &
                      restart_read, restart_write, root_reach, root_zone)
    class(mf6_coupler_type), intent(inout) :: this
    character(len=*),        intent(in)    :: config_file       ! &coupler namelist file
    character(len=*),        intent(in)    :: run_dir           ! directory holding mfsim.nam ('.' = process cwd)
    integer,                 intent(in)    :: nHRU
    double precision,        intent(in)    :: hru_x(:), hru_y(:), hru_z(:)  ! HRU lon/lat and surface elevation
    double precision,        intent(in)    :: soil_thk(:)       ! SUMMA soil-column depth per HRU (m)
    integer,                 intent(in)    :: nSummaSteps       ! number of SUMMA data steps in the run
    double precision,        intent(in)    :: summa_data_step   ! length of a SUMMA data step (s)
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    double precision, optional, intent(in) :: hru_area(:)       ! HRU plan area (m2); enables the area and budget checks
    double precision, optional, intent(in) :: root_reach(:)     ! how far roots reach below the soil column (m); tightens the elevation check when groundwater ET is on
    double precision, optional, intent(in) :: root_zone(:)      ! depth of SUMMA's infiltration-closure zone (m); enables gather_infil_limit
    ! head-restart paths set by the caller; a non-blank one overrides the &coupler namelist, so a
    ! driver can run the same config as a spin-up (write) and then as an evaluation run (read)
    character(len=*), optional, intent(in) :: restart_read, restart_write
    integer        :: nred_len, nvar, ib
    integer        :: istat
    real(c_double) :: tend_mf6

    err = 0; message = ''

    ! -- configuration --
    this%run_dir = run_dir
    call this%read_config(config_file, err, message)
    if (err /= 0) return
    if (present(restart_read)) then
      if (len_trim(restart_read) > 0) this%head_restart_read = restart_read
    end if
    if (present(restart_write)) then
      if (len_trim(restart_write) > 0) this%head_restart_write = restart_write
    end if
    this%writes_restart = len_trim(this%head_restart_write) > 0

    ! -- SUMMA-side geometry (kept: gather_head_to_hru needs hru_z and soil_thk every step) --
    this%nHRU = nHRU
    allocate(this%hru_x(nHRU), this%hru_y(nHRU), this%hru_z(nHRU), this%soil_thk(nHRU))
    this%hru_x    = hru_x(1:nHRU)
    this%hru_y    = hru_y(1:nHRU)
    this%hru_z    = hru_z(1:nHRU)
    this%soil_thk = soil_thk(1:nHRU)
    if (present(hru_area)) then
      allocate(this%hru_area(nHRU)); this%hru_area = hru_area(1:nHRU)
    end if
    if (present(root_reach)) then
      allocate(this%root_reach(nHRU)); this%root_reach = root_reach(1:nHRU)
    end if
    if (present(root_zone)) then
      allocate(this%root_zone(nHRU)); this%root_zone = root_zone(1:nHRU)
    end if

    if (.not. exit_report_set) then
      exit_report_set = c_atexit(c_funloc(mf6_exit_report)) == 0
    end if

    call this%enter_run_dir(err, message)
    if (err /= 0) return

    ! -- initialize MODFLOW 6 (reads mfsim.nam from the working directory) --
    istat = mf6_initialize()
    if (istat /= BMI_OK) then
      message = 'MODFLOW 6 initialize failed'; err = 20
      call this%leave_run_dir(); return
    end if

    ! -- DIS grid dimensions, then pointers to the MODFLOW 6 arrays we exchange --
    call this%check_model(err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    call mf6_ptr_int_arr(trim(this%mf6_model_name)//'/DIS/MSHAPE', this%mf6_mshape, 3, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    this%nlay = this%mf6_mshape(1); this%nrow = this%mf6_mshape(2); this%ncol = this%mf6_mshape(3)

    ! NB: the element count is taken into a local first - passing mf6_var_count(..., err, message)
    ! straight into a call that also passes err/message would alias those arguments
    nvar = mf6_var_count(trim(this%mf6_model_name)//'/X', err, message)
    call mf6_ptr_double(trim(this%mf6_model_name)//'/X', this%mf6_head, nvar, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    nvar = mf6_var_count(trim(this%mf6_model_name)//'/'//trim(this%rch_package_name)//'/RECHARGE', err, message)
    call mf6_ptr_double(trim(this%mf6_model_name)//'/'//trim(this%rch_package_name)//'/RECHARGE', &
                        this%mf6_rch, nvar, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    nvar = mf6_var_count(trim(this%mf6_model_name)//'/DIS/TOP', err, message)
    call mf6_ptr_double(trim(this%mf6_model_name)//'/DIS/TOP', this%mf6_top, nvar, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    call mf6_ptr_double(trim(this%mf6_model_name)//'/DIS/CELLX', this%cellx, this%ncol, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    call mf6_ptr_double(trim(this%mf6_model_name)//'/DIS/CELLY', this%celly, this%nrow, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    call mf6_ptr_scalar(trim(this%mf6_model_name)//'/DIS/XORIGIN', this%xorigin, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    call mf6_ptr_scalar(trim(this%mf6_model_name)//'/DIS/YORIGIN', this%yorigin, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    call mf6_ptr_scalar(trim(this%mf6_model_name)//'/DIS/ANGROT',  this%angrot, err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    ! -- full(user) -> reduced node map: DIS/NODEREDUCED has length nlay*nrow*ncol
    !    when IDOMAIN removes cells, else length 1 (grid not reduced; node == user node)
    nred_len = mf6_var_count(trim(this%mf6_model_name)//'/DIS/NODEREDUCED', err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if
    this%grid_reduced = (nred_len == this%nlay*this%nrow*this%ncol)
    if (this%grid_reduced) then
      call mf6_ptr_int_arr(trim(this%mf6_model_name)//'/DIS/NODEREDUCED', this%mf6_nodered, nred_len, err, message)
      if (err /= 0) then; call this%leave_run_dir(); return; end if
    end if

    ! -- optional groundwater-feedback pointers (only needed when feedback = .true.) --
    if (this%feedback) then
      allocate(this%sy_hru(nHRU)); this%sy_hru = 0.0
      this%have_sy = mf6_try_ptr_double(trim(this%mf6_model_name)//'/STO/SY', this%mf6_sy)

      ! every boundary package in the table: SIMVALS + NODELIST, or a warning and that role off
      do ib = 1, this%nbnd
        this%bnd(ib)%found = &
          mf6_try_ptr_double(trim(this%mf6_model_name)//'/'//trim(this%bnd(ib)%name)//'/SIMVALS',  this%bnd(ib)%simvals) .and. &
          mf6_try_ptr_int   (trim(this%mf6_model_name)//'/'//trim(this%bnd(ib)%name)//'/NODELIST', this%bnd(ib)%nodelist)
        if (.not. this%bnd(ib)%found) write(*,'(a)') 'summa_modflow6: WARNING - boundary package "'// &
          trim(this%bnd(ib)%name)//'" (role '//trim(ROLE_NAME(this%bnd(ib)%role))// &
          ') not found; that feedback is disabled'
      end do
      this%have_bflow   = any(this%bnd(1:this%nbnd)%found .and. this%bnd(1:this%nbnd)%role == ROLE_BASEFLOW)
      this%have_surfdis = any(this%bnd(1:this%nbnd)%found .and. this%bnd(1:this%nbnd)%role == ROLE_SURFACE_DISCH)
      this%have_gwet    = any(this%bnd(1:this%nbnd)%found .and. this%bnd(1:this%nbnd)%role == ROLE_GW_ET)
    end if

    ! -- EVT: the one package SUMMA writes into rather than reads from (Phase 3).  READASARRAYS,
    !    so RATE is one value per horizontal cell, exactly like RCH's RECHARGE.
    if (len_trim(this%evt_package_name) > 0) then
      this%have_evt = mf6_try_ptr_double(trim(this%mf6_model_name)//'/'// &
                                         trim(this%evt_package_name)//'/RATE', this%mf6_evt)
      if (this%have_evt) then
        if (size(this%mf6_evt) /= this%nrow*this%ncol) then
          write(message,'(a,i0,a,i0,a)') 'EVT package '//trim(this%evt_package_name)// &
                ' must be declared READASARRAYS: its RATE array has ', size(this%mf6_evt), &
                ' entries, not one per horizontal cell (', this%nrow*this%ncol, ')'
          err = 20; call this%leave_run_dir(); return
        end if
      else
        write(*,'(a)') 'summa_modflow6: WARNING - EVT package "'//trim(this%evt_package_name)// &
          '" not found; groundwater evapotranspiration is not driven from SUMMA'
      end if
    end if

    ! -- GWE: temperature on the GWF grid, and RCH's auxiliary array to carry the recharge temperature
    if (len_trim(this%gwe_model_name) > 0) then
      if (.not. mf6_try_ptr_double(trim(this%gwe_model_name)//'/X', this%mf6_temp)) then
        message = 'no GWE model '//trim(this%gwe_model_name)//' - check gwe_model_name in the config '// &
              '(upper case, as in mfsim.nam)'
        err = 20; call this%leave_run_dir(); return
      end if
      ! cells first, then any advanced package's own temperatures (SFE reaches)
      if (size(this%mf6_temp) < size(this%mf6_head)) then
        write(message,'(a,i0,a,i0,a)') 'GWE model '//trim(this%gwe_model_name)//' has ', size(this%mf6_temp), &
              ' nodes but GWF model '//trim(this%mf6_model_name)//' has ', size(this%mf6_head), &
              '; GWE must share the GWF grid'
        err = 20; call this%leave_run_dir(); return
      end if
      ! the input context owns the aux array; the RCH package and GWE's FMI both point at it
      if (.not. mf6_try_ptr_double('__INPUT__/'//trim(this%mf6_model_name)//'/'//trim(this%rch_package_name)// &
                                   '/AUXVAR', this%mf6_rch_temp)) this%mf6_rch_temp => null()
      if (.not. associated(this%mf6_rch_temp)) then
        message = 'RCH package '//trim(this%rch_package_name)//' needs AUXILIARY TEMPERATURE for GWE'
        err = 20; call this%leave_run_dir(); return
      end if
      if (size(this%mf6_rch_temp) /= this%nrow*this%ncol) then
        message = 'RCH package '//trim(this%rch_package_name)//' must have exactly one auxiliary '// &
              'variable, the recharge temperature GWE''s SSM reads'
        err = 20; call this%leave_run_dir(); return
      end if
      this%have_gwe = .true.
    end if

    ! -- ESL: one row per cell whose water-table node takes SUMMA's basal conduction
    if (len_trim(this%esl_package_name) > 0) then
      if (.not. this%have_gwe) then
        message = 'esl_package_name needs gwe_model_name'
        err = 20; call this%leave_run_dir(); return
      end if
      if (.not. (mf6_try_ptr_double('__INPUT__/'//trim(this%gwe_model_name)//'/'//trim(this%esl_package_name)// &
                                    '/SENERRATE', this%mf6_esl_rate) .and. &
                 mf6_try_ptr_int(trim(this%gwe_model_name)//'/'//trim(this%esl_package_name)//'/NODELIST', &
                                 this%mf6_esl_node))) then
        message = 'no ESL package '//trim(this%esl_package_name)//' in GWE model '//trim(this%gwe_model_name)
        err = 20; call this%leave_run_dir(); return
      end if
      allocate(this%bnrg_cell(this%nrow*this%ncol))
      this%have_esl = .true.
    end if

    ! -- UZF below the soil column, and UZE for its infiltration temperature
    call this%init_uzf(err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    ! -- GHB and DRN for the implicit base exchange
    call this%init_base(err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    ! -- coupling time-step consistency --
    ! NB: MODFLOW's delt is only set once the first time step is prepared, so it is
    ! not meaningful yet right after initialize(); the delt == data_step check is
    ! therefore deferred to the first call of mf6_step (see below).
    istat = mf6_get_end_time(tend_mf6)
    if (tend_mf6 < nSummaSteps*real(summa_data_step, c_double)*(1.0_c_double - 1.0e-6_c_double)) then
      write(*,'(a)') 'summa_modflow6: WARNING - MODFLOW simulation is shorter than the SUMMA simulation'
    end if

    ! -- build the HRU -> MODFLOW horizontal-cell weight map --
    call this%build_map(err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    ! -- coupled restart: overwrite STRT-derived heads with a previously saved field --
    call this%head_restart_in(err, message)
    if (err /= 0) then; call this%leave_run_dir(); return; end if

    ! -- HRU area vs mapped-cell area: the silent failure mode behind Equation (2) --
    call this%check_hru_area

    ! -- per-HRU specific yield (map-weighted), fixed for the run --
    if (this%feedback .and. this%have_sy) call this%build_sy_hru

    ! the coupled budget needs HRU areas to convert per-HRU fluxes to volumes
    this%budget = allocated(this%hru_area)
    this%bud_sent = 0.d0; this%bud_taken = 0.d0; this%bud_back = 0.d0; this%bud_etdem = 0.d0
    this%bud_uzf = 0.d0; this%bud_rej = 0.d0; this%bud_base = 0.d0
    this%bud_heat_sent = 0.d0; this%bud_heat_taken = 0.d0; this%bud_held0 = 0.d0

    call this%leave_run_dir()
  end subroutine mf6_init

  ! ==================================================================================
  ! One coupling step: steps 3 to 5 of the exchange described at the top of this module.
  ! The driver has already pushed the previous step's feedback into SUMMA and advanced it.
  !
  ! head_hru/stor_hru/bflow_hru are the driver's own lagged feedback arrays: they are read
  ! back here for the next step, and are left untouched when feedback is off.
  ! ==================================================================================
  subroutine mf6_step(this, istep, summa_data_step, drain_hru, head_hru, stor_hru, bflow_hru, err, message, &
                      surfdis_hru, gwet_demand_hru, gwet_hru, gwet_lim_hru, rtemp_hru, atemp_hru, bnrg_hru, infil_lim_hru, &
                      rej_hru, cond_hru)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(in)    :: istep             ! 1-based coupling step index
    double precision,        intent(in)    :: summa_data_step   ! length of a SUMMA data step (s)
    real,                    intent(in)    :: drain_hru(:)      ! per-HRU soil drainage (m s-1)
    real,                    intent(inout) :: head_hru(:)       ! per-HRU prescribed head (m, matric head at soil base)
    real,                    intent(inout) :: stor_hru(:)       ! per-HRU relative aquifer storage (m)
    real,                    intent(inout) :: bflow_hru(:)      ! per-HRU aquifer baseflow (m s-1, + = out of aquifer)
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    ! optional extra exchange channels; a driver that does not pass them behaves exactly as before
    real, optional,          intent(inout) :: surfdis_hru(:)      ! per-HRU groundwater discharge at land surface (m s-1, + = out)
    real, optional,          intent(in)    :: gwet_demand_hru(:)  ! per-HRU aquifer transpiration DEMAND from SUMMA (m s-1, + = out)
    real, optional,          intent(inout) :: gwet_hru(:)         ! per-HRU groundwater ET ACTUALLY taken by MODFLOW (m s-1, + = out)
    real, optional,          intent(inout) :: gwet_lim_hru(:)     ! per-HRU aquifer transpiration limiting factor (-), cell-wise mean
    real, optional,          intent(in)    :: rtemp_hru(:)        ! per-HRU drainage temperature from SUMMA (K)
    real, optional,          intent(inout) :: atemp_hru(:)        ! per-HRU aquifer temperature at the water table (K)
    real, optional,          intent(in)    :: bnrg_hru(:)         ! per-HRU conduction out the soil base (W m-2, + = into the aquifer)
    real, optional,          intent(inout) :: infil_lim_hru(:)    ! per-HRU aquifer control on the infiltrating area (-), cell-wise mean
    real, optional,          intent(inout) :: rej_hru(:)          ! per-HRU rejected recharge (m s-1, + = into the column): in, what SUMMA
                                                                  !   took back this step; out, what UZF rejected for the next
    real, optional,          intent(in)    :: cond_hru(:)         ! per-HRU base conductance (s-1), required with the base exchange
    integer        :: istat, c
    real(c_double) :: dt_mf6
    real, allocatable :: gross_hru(:)

    err = 0; message = ''

    call this%enter_run_dir(err, message)
    if (err /= 0) return

    ! 3. prepare the step, then solve out any leading steady-state stress periods
    do
      istat = mf6_prepare_time_step(real(summa_data_step, c_double))
      if (istep /= 1) exit                      ! only leading periods; later steps are transient
      if (.not. this%is_steady_state()) exit
      istat = mf6_do_time_step()
      istat = mf6_finalize_time_step()
      this%nss_steps = this%nss_steps + 1
    end do
    if (istep == 1 .and. this%nss_steps > 0) then
      write(*,'(a,i0,a)') 'summa_modflow6: ran ', this%nss_steps, &
            ' steady-state MODFLOW step(s) before the coupled period, to equilibrate the water table'
      ! a restart is the initial condition asked for; do_time_step copies X to XOLD, so this sets both
      if (this%restarted) then
        this%mf6_head = this%head_rst
        if (allocated(this%temp_rst)) this%mf6_temp = this%temp_rst
        write(*,'(a)') 'summa_modflow6: restart heads replace the steady-state solution'
      end if
    end if

    if (istep == 1) then
      ! one MODFLOW time step must equal one SUMMA data step
            istat = mf6_get_time_step(dt_mf6)
      if (abs(dt_mf6 - real(summa_data_step, c_double)) > 1.0e-6_c_double*real(summa_data_step, c_double)) then
        write(message,'(a,g0,a,g0,a)') 'MODFLOW time step (', dt_mf6, &
              ') must equal the SUMMA data step (', summa_data_step, ')'
        err = 20
        call this%leave_run_dir(); return
      end if
    end if

    ! 4. SUMMA soil drainage -> MODFLOW 6 UZF and RCH, gross of the recharge SUMMA has just taken back
    gross_hru = drain_hru
    if (present(rej_hru)) gross_hru = drain_hru + rej_hru
    if (istep == 1) this%uzf_nbatch = max(1, nint(this%uzf_hold_days*86400.d0/summa_data_step))
    this%bud_dt = summa_data_step
    if (istep == 1) call this%uzf_restart_apply
    call this%scatter_drainage_to_rch(gross_hru, summa_data_step)

    ! 4b. SUMMA aquifer transpiration demand -> MODFLOW 6 EVT rate array.  MODFLOW applies its
    !     own water-table-depth limiting, so what it actually takes comes back at step 5.
    if (this%have_evt .and. present(gwet_demand_hru)) &
      call this%scatter_hru_to_array(gwet_demand_hru, this%mf6_evt)

    ! 4c. SUMMA drainage temperature -> RCH's auxiliary array, the temperature of GWE's recharge source
    if (this%have_gwe .and. present(rtemp_hru)) then
      call this%scatter_hru_to_array(real(rtemp_hru - TFREEZE_K), this%mf6_rch_temp)
      if (associated(this%uze_temp)) then
        do c = 1, this%nrow*this%ncol
          if (this%uzf_of_cell(c) > 0) this%uze_temp(this%uzf_of_cell(c)) = this%mf6_rch_temp(c)
        end do
      end if
    end if

    ! 4d. SUMMA's conduction out the soil base -> GWE's ESL energy loading
    if (this%have_esl .and. present(bnrg_hru)) call this%scatter_nrg_to_esl(bnrg_hru, summa_data_step)

    ! 4e. the base exchange, about the head SUMMA has just seen
    if (this%have_base) then
      if (.not. present(cond_hru)) then
        message = 'the base exchange needs SUMMA''s base conductance from the driver'; err = 20
        call this%leave_run_dir(); return
      end if
      call this%set_base_exchange(cond_hru, err, message)
      if (err /= 0) then; call this%leave_run_dir(); return; end if
    end if

    ! 4f. solve; a step that did not converge is kept unless its heads have run away
    istat = mf6_do_time_step()
    istat = mf6_finalize_time_step()
    if (istat /= BMI_OK) then
      this%n_noconv = this%n_noconv + 1
      call this%check_diverged(istep, err, message)
      if (err /= 0) then; call this%leave_run_dir(); return; end if
    end if

    ! 5. read the new MODFLOW state, aggregate per HRU for the next iteration
    if (this%feedback) then
      call this%gather_head_to_hru(head_hru)
      call this%gather_aquifer_to_hru(head_hru, stor_hru, bflow_hru)
      if (this%have_surfdis .and. present(surfdis_hru)) &
        call this%gather_role_to_hru(ROLE_SURFACE_DISCH, surfdis_hru)
      if (this%have_gwet .and. present(gwet_hru)) &
        call this%gather_role_to_hru(ROLE_GW_ET, gwet_hru)
      ! the limiting factor SUMMA will apply next step, evaluated cell by cell here
      if (present(gwet_lim_hru)) call this%gather_gwet_limit(gwet_lim_hru)
      if (present(infil_lim_hru)) call this%gather_infil_limit(infil_lim_hru)
      if (this%have_gwe .and. present(atemp_hru)) call this%gather_temp_to_hru(atemp_hru)
    end if

    ! 6. accumulate the coupled budget, now that both sides of this step are known
    call this%budget_accumulate(summa_data_step, gross_hru, bflow_hru, surfdis_hru, gwet_hru, gwet_demand_hru)

    ! 7. UZF's rejected infiltration, for SUMMA to take back next step
    if (this%feedback .and. present(rej_hru)) then
      call this%gather_reject_to_hru(rej_hru)
      if (this%budget) this%bud_rej = this%bud_rej + sum(this%hru_area * dble(rej_hru)) * summa_data_step
      if (this%have_base) call this%gather_base_to_hru(rej_hru, summa_data_step)
    end if

    call this%leave_run_dir()
  end subroutine mf6_step

  ! ==================================================================================
  ! Shut MODFLOW 6 down and release this coupler's state, so the object can be
  ! initialized again for the next coupled run (one per calibration sample).
  ! ==================================================================================
  subroutine mf6_finalize_coupler(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer :: istat, ib

    err = 0; message = ''

    ! report before tearing anything down, so a failed finalize still leaves the budget visible
    if (this%n_noconv > 0) write(*,'(a,i0,a)') 'summa_modflow6: MODFLOW did not converge in ', this%n_noconv, &
          ' step(s); its listing file has each one'
    this%n_noconv = 0
    call this%budget_report

    call this%enter_run_dir(err, message)
    if (err == 0) then
      call this%head_restart_out          ! before finalize: libmf6 is about to free X
      istat = mf6_finalize()
      call this%leave_run_dir()
      if (istat /= BMI_OK) then; message = 'MODFLOW 6 finalize failed'; err = 20; end if
    end if

    ! release everything owned here; the MODFLOW-side pointers belong to libmf6, which has
    ! just freed them, so drop them rather than leave them dangling
    if (allocated(this%hru_x))     deallocate(this%hru_x)
    if (allocated(this%hru_y))     deallocate(this%hru_y)
    if (allocated(this%hru_z))     deallocate(this%hru_z)
    if (allocated(this%hru_area))  deallocate(this%hru_area)
    if (allocated(this%soil_thk))  deallocate(this%soil_thk)
    if (allocated(this%root_reach)) deallocate(this%root_reach)
    if (allocated(this%root_zone))  deallocate(this%root_zone)
    if (allocated(this%sy_hru))    deallocate(this%sy_hru)
    if (allocated(this%blend_warned)) deallocate(this%blend_warned)
    if (allocated(this%map_ptr))   deallocate(this%map_ptr)
    if (allocated(this%map_cell))  deallocate(this%map_cell)
    if (allocated(this%map_wgt))   deallocate(this%map_wgt)
    if (allocated(this%cell_area)) deallocate(this%cell_area)
    this%mf6_head     => null()
    this%mf6_rch      => null()
    this%mf6_evt      => null()
    this%mf6_top      => null()
    this%mf6_temp     => null()
    this%mf6_rch_temp => null()
    this%mf6_esl_rate => null()
    this%mf6_esl_node => null()
    this%uzf_sinf     => null()
    this%ghb_bhead => null(); this%ghb_cond => null(); this%ghb_q => null(); this%ghb_node => null()
    this%drn_elev  => null(); this%drn_cond => null(); this%drn_q => null(); this%drn_node => null()
    if (associated(this%cond_cell)) deallocate(this%cond_cell)
    if (allocated(this%ghb_cell)) deallocate(this%ghb_cell)
    if (allocated(this%drn_cell)) deallocate(this%drn_cell)
    this%have_base = .false.
    this%uzf_celtop   => null()
    this%uzf_area     => null()
    this%uzf_rejinf   => null()
    this%uze_temp     => null()
    this%uzf_node     => null()
    this%uzf_celbot   => null()
    this%uzf_watab    => null()
    this%uzf_watabold => null()
    this%uzf_wcnew    => null()
    this%uzf_nwavst   => null()
    this%uzf_dpst     => null()
    this%uzf_thst     => null()
    this%uzf_flst     => null()
    this%uzf_spst     => null()
    this%uzf_thtr     => null()
    this%uzf_thts     => null()
    if (allocated(this%uzf_of_cell)) deallocate(this%uzf_of_cell)
    if (allocated(this%uzf_held)) deallocate(this%uzf_held)
    if (allocated(this%uzf_rate)) deallocate(this%uzf_rate)
    if (allocated(this%uzf_rst)) deallocate(this%uzf_rst)
    if (allocated(this%uzf_rst_nwavst)) deallocate(this%uzf_rst_nwavst)
    if (allocated(this%uzf_rst_tht)) deallocate(this%uzf_rst_tht)
    if (associated(this%bnrg_cell)) deallocate(this%bnrg_cell)
    this%mf6_mshape   => null()
    this%mf6_nodered  => null()
    this%mf6_sy       => null()
    do ib = 1, MAXBND
      this%bnd(ib)%simvals  => null()
      this%bnd(ib)%nodelist => null()
      this%bnd(ib)%found    = .false.
    end do
    this%cellx        => null()
    this%celly        => null()
    this%xorigin      => null()
    this%yorigin      => null()
    this%angrot       => null()
    this%grid_reduced = .false.
    this%have_sy      = .false.
    this%have_bflow   = .false.
    this%have_surfdis = .false.
    this%have_gwet    = .false.
    this%have_evt     = .false.
    this%have_gwe     = .false.
    this%have_esl     = .false.
    this%restarted    = .false.
    this%writes_restart = .false.
    if (allocated(this%head_rst)) deallocate(this%head_rst)
    if (allocated(this%temp_rst)) deallocate(this%temp_rst)
    this%nss_steps    = 0
    this%budget       = .false.
    this%nHRU         = 0
  end subroutine mf6_finalize_coupler

  ! ==================================================================================
  ! Give one model instance its own copy of a MODFLOW 6 model directory, since libmf6 writes its
  ! output into the working directory.  Contents are copied rather than symlinked, because writing
  ! through a symlink would land back in the master directory.
  ! ==================================================================================
  subroutine mf6_prepare_run_dir(master_dir, run_dir, err, message)
    character(len=*), intent(in)  :: master_dir   ! directory holding the MODFLOW 6 mfsim.nam
    character(len=*), intent(in)  :: run_dir      ! this instance's own directory, created if absent
    integer,          intent(out) :: err
    character(len=*), intent(out) :: message
    logical :: ready
    integer :: rc

    err = 0; message = ''

    ! already populated by an earlier sample on this rank: nothing to do
    inquire(file=trim(run_dir)//'/mfsim.nam', exist=ready)
    if (ready) return

    inquire(file=trim(master_dir)//'/mfsim.nam', exist=ready)
    if (.not. ready) then
      message = 'no mfsim.nam in the MODFLOW run directory '//trim(master_dir); err = 20; return
    end if

    call execute_command_line('mkdir -p "'//trim(run_dir)//'"', exitstat=rc)
    if (rc /= 0) then
      message = 'cannot create the MODFLOW run directory '//trim(run_dir); err = 20; return
    end if

    ! -L so a master directory that is itself built from symlinks gives real files here
    call execute_command_line('cp -RL "'//trim(master_dir)//'"/. "'//trim(run_dir)//'"/', exitstat=rc)
    if (rc /= 0) then
      message = 'cannot copy the MODFLOW model from '//trim(master_dir)//' into '//trim(run_dir)
      err = 20; return
    end if
  end subroutine mf6_prepare_run_dir

  ! ==================================================================================
  ! The MODFLOW 6 DIS grid dimensions, for the driver's start-up report.
  ! ==================================================================================
  subroutine mf6_grid_shape(this, nlay, nrow, ncol)
    class(mf6_coupler_type), intent(in)  :: this
    integer,                 intent(out) :: nlay, nrow, ncol
    nlay = this%nlay; nrow = this%nrow; ncol = this%ncol
  end subroutine mf6_grid_shape

  ! ==================================================================================
  ! Read the &coupler namelist.  Namelist groups cannot name derived-type components,
  ! so it is read into locals and copied in.
  ! ==================================================================================
  subroutine mf6_read_config(this, config_file, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    character(len=*),        intent(in)    :: config_file
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer :: fu, rc, ib, ir
    character(len=256) :: mf6_model_name, rch_package_name, bflow_package_name, map_file
    character(len=256) :: uzf_package_name, uze_package_name, base_ghb_package_name, base_drn_package_name
    double precision   :: uzf_hold_days
    character(len=256) :: evt_package_name, gwe_model_name, esl_package_name
    character(len=1024):: head_restart_read, head_restart_write
    character(len=256) :: bnd_package_names(MAXBND)
    character(len=32)  :: bnd_package_roles(MAXBND)
    integer            :: mf6_epsg
    logical            :: feedback
    double precision   :: diverged_head
    namelist /coupler/ mf6_model_name, rch_package_name, uzf_package_name, uze_package_name, &
                       base_ghb_package_name, base_drn_package_name, uzf_hold_days, &
                       bflow_package_name, evt_package_name, &
                       bnd_package_names, bnd_package_roles, map_file, mf6_epsg, feedback, &
                       head_restart_read, head_restart_write, gwe_model_name, esl_package_name, &
                       diverged_head

    err = 0; message = ''

    ! namelist defaults
    mf6_model_name     = ''
    rch_package_name   = 'RCHA'
    uzf_package_name   = 'UZF'
    uze_package_name   = ''
    base_ghb_package_name = ''
    base_drn_package_name = ''
    uzf_hold_days      = 1.d0
    bflow_package_name = 'CHD'
    evt_package_name   = ''
    gwe_model_name     = ''
    esl_package_name   = ''
    bnd_package_names  = ''
    bnd_package_roles  = ''
    head_restart_read  = ''
    head_restart_write = ''
    map_file           = ''
    mf6_epsg           = 0
    feedback           = .true.
    diverged_head      = 100.d0

    open(action='read', file=trim(config_file), iostat=rc, newunit=fu)
    if (rc /= 0) then
      message = 'cannot open configuration file '//trim(config_file); err = 20; return
    end if
    read(nml=coupler, iostat=rc, unit=fu)
    close(fu)
    if (rc /= 0) then
      message = 'error reading &coupler namelist from '//trim(config_file); err = 20; return
    end if
    if (len_trim(mf6_model_name) == 0) then
      message = 'mf6_model_name must be set in '//trim(config_file); err = 20; return
    end if

    this%mf6_model_name     = mf6_model_name
    this%rch_package_name   = rch_package_name
    this%uzf_package_name   = uzf_package_name
    this%uze_package_name   = uze_package_name
    this%base_ghb_package_name = base_ghb_package_name
    this%base_drn_package_name = base_drn_package_name
    this%uzf_hold_days      = uzf_hold_days
    this%bflow_package_name = bflow_package_name
    this%evt_package_name   = evt_package_name
    this%gwe_model_name     = gwe_model_name
    this%esl_package_name   = esl_package_name
    this%head_restart_read  = head_restart_read
    this%head_restart_write = head_restart_write
    this%map_file           = map_file
    this%mf6_epsg           = mf6_epsg
    this%feedback           = feedback
    this%diverged_head      = diverged_head

    call to_upper(this%mf6_model_name)
    call to_upper(this%rch_package_name)
    call to_upper(this%uzf_package_name)
    call to_upper(this%uze_package_name)
    call to_upper(this%base_ghb_package_name)
    call to_upper(this%base_drn_package_name)
    call to_upper(this%bflow_package_name)
    call to_upper(this%evt_package_name)
    call to_upper(this%gwe_model_name)
    call to_upper(this%esl_package_name)

    ! boundary-package table; a blank bnd_package_names falls back to bflow_package_name as role=baseflow
        this%nbnd = 0
    if (len_trim(bnd_package_names(1)) > 0) then
      do ib = 1, MAXBND
        if (len_trim(bnd_package_names(ib)) == 0) cycle
        call to_upper(bnd_package_names(ib))
        call to_lower(bnd_package_roles(ib))
        ir = role_code(bnd_package_roles(ib))
        if (ir == 0) then
          message = 'unknown bnd_package_roles entry "'//trim(bnd_package_roles(ib))// &
                '" for package "'//trim(bnd_package_names(ib))//'" in '//trim(config_file)// &
                ' - expected one of: '//trim(ROLE_NAME(1))//', '//trim(ROLE_NAME(2))//', '//trim(ROLE_NAME(3))
          err = 20; return
        end if
        this%nbnd = this%nbnd + 1
        this%bnd(this%nbnd)%name = bnd_package_names(ib)
        this%bnd(this%nbnd)%role = ir
      end do
    else if (len_trim(this%bflow_package_name) > 0) then
      this%nbnd = 1
      this%bnd(1)%name = this%bflow_package_name
      this%bnd(1)%role = ROLE_BASEFLOW
    end if

    if (this%mf6_epsg /= 0) then
      this%use_utm = utm_zone_from_epsg(this%mf6_epsg, this%utm_zone, this%utm_north)
      if (.not. this%use_utm) write(*,'(a,i0,a)') 'summa_modflow6: WARNING - mf6_epsg=', this%mf6_epsg, &
        ' is not a supported WGS84 UTM code (32601-32660 N, 32701-32760 S); ignoring it.'
    end if

    ! NOTE: map_file is left as written.  It is read inside the run directory (see mf6_build_map,
    !       which runs between enter_run_dir and leave_run_dir), so a relative name resolves
    !       against the MODFLOW model's own directory either way - which is where it lives.
  end subroutine mf6_read_config

  ! ==================================================================================
  ! Enter/leave the MODFLOW run directory.  A run_dir of '.' means "wherever the process
  ! already is", and then nothing happens at all - which is what the standalone couplers
  ! pass, so their behaviour is exactly as it was before this module existed.
  ! ==================================================================================
  subroutine mf6_enter_run_dir(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    character(kind=c_char) :: buf(4096)
    integer :: i

    err = 0; message = ''
    in_libmf6 = .true.
    if (trim(this%run_dir) == '.') return

    ! remember where to come back to
    if (.not. c_associated(c_getcwd(buf, int(size(buf), c_size_t)))) then
      message = 'cannot determine the current working directory'; err = 20; return
    end if
    this%saved_dir = ''
    do i = 1, size(buf)
      if (buf(i) == c_null_char) exit
      this%saved_dir(i:i) = buf(i)
    end do

    if (c_chdir(cstr(trim(this%run_dir))) /= 0) then
      message = 'cannot change into the MODFLOW run directory '//trim(this%run_dir); err = 20; return
    end if
  end subroutine mf6_enter_run_dir

  subroutine mf6_leave_run_dir(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: rc
    in_libmf6 = .false.
    if (trim(this%run_dir) == '.') return
    if (len_trim(this%saved_dir) == 0) return
    rc = c_chdir(cstr(trim(this%saved_dir)))
  end subroutine mf6_leave_run_dir

  ! Called by exit(): if libmf6 stopped the run, print its error report from mfsim.stdout (or
  ! mfsim.lst) in the run directory, which is still the working directory.
  subroutine mf6_exit_report() bind(C)
    use, intrinsic :: iso_fortran_env, only: error_unit
    character(len=*), parameter :: files(2) = ['mfsim.stdout', 'mfsim.lst   ']
    character(len=1024) :: line
    logical :: there, inReport
    integer :: u, ios, k
    if (.not. in_libmf6) return
    do k = 1, size(files)
      inquire(file=trim(files(k)), exist=there)
      if (.not. there) cycle
      open(newunit=u, file=trim(files(k)), status='old', action='read', iostat=ios)
      if (ios /= 0) cycle
      inReport = .false.
      do
        read(u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        if (index(line, 'ERROR REPORT') > 0) then
          inReport = .true.
          write(error_unit, '(a)') 'summa_modflow6: MODFLOW 6 stopped the run; from '//trim(files(k))//':'
        end if
        if (inReport) write(error_unit, '(a)') trim(line)
      end do
      close(u)
      if (inReport) return
    end do
    write(error_unit, '(a)') 'summa_modflow6: MODFLOW 6 stopped the run; see mfsim.lst in its run directory'
  end subroutine mf6_exit_report

  ! ==================================================================================
  ! SUMMA drainage (m s-1, per HRU)  ->  MODFLOW RECHARGE array, then UZF (m s-1, per top cell).
  ! Each HRU's flux is spread over its mapped cells by weight; a cell that receives
  ! from several HRUs gets their mean flux weighted by the area each holds of it, so recharge
  ! volume is conserved when the HRUs cover their cells.  A positive flux on a cell whose last
  ! head is below its UZF top moves from RCH into that cell's UZF store; every uzf_hold_days the store
  ! becomes UZF's constant infiltration over the next, or RCH's while the water table is at the
  ! top.  It is written into UZF's period input, which do_time_step's advance hands to the UZF
  ! cells, so this must follow prepare_time_step.
  ! ==================================================================================
  subroutine mf6_scatter_drainage_to_rch(this, drain_hru, dt)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(in)    :: drain_hru(:)
    double precision,        intent(in)    :: dt              ! SUMMA data step (s)
    integer :: c, iuz, node

    call this%scatter_hru_to_array(drain_hru, this%mf6_rch)
    if (.not. allocated(this%uzf_of_cell)) return
    do c = 1, this%nrow*this%ncol
      iuz = this%uzf_of_cell(c)
      if (iuz < 1) cycle
      node = this%top_active_node(c)
      if (node < 1) cycle
      ! a water table at the top takes the hold's rate straight, rather than through UZF rejecting it
      if (this%mf6_head(node) >= this%uzf_celtop(iuz)) then
        this%uzf_sinf(iuz) = 0.0_c_double
        this%mf6_rch(c)    = this%mf6_rch(c) + this%uzf_rate(iuz) * this%uzf_area(iuz) / this%cell_area(c)
        cycle
      end if
      this%uzf_sinf(iuz) = this%uzf_rate(iuz)
      if (this%mf6_rch(c) <= 0.0_c_double) cycle
      this%uzf_held(iuz) = this%uzf_held(iuz) + this%mf6_rch(c) * dt
      this%mf6_rch(c)    = 0.0_c_double
    end do

    this%uzf_kstep = this%uzf_kstep + 1
    if (this%uzf_kstep == this%uzf_nbatch) then
      this%uzf_rate  = this%uzf_held / (this%uzf_nbatch * dt)
      this%uzf_held  = 0.0_c_double
      this%uzf_kstep = 0
    end if
  end subroutine mf6_scatter_drainage_to_rch

  ! ==================================================================================
  ! Find the UZF package and map each horizontal cell to its landflag-1 UZF cell.  UZF must
  ! simulate no ET, no groundwater ET and no seepage, which the coupling supplies otherwise.
  ! ==================================================================================
  subroutine mf6_init_uzf(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    character(len=512)      :: pkg
    integer(c_int), pointer :: nodelist(:) => null(), landflag(:) => null(), flag(:) => null()
    integer, allocatable    :: cell_of_node(:)
    integer :: c, iuz, node, k
    character(len=10), parameter :: offflag(4) = [character(len=10) :: 'IETFLAG', 'IGWETFLAG', 'ISEEPFLAG', 'IMOVER']
    character(len=30), parameter :: offname(4) = [character(len=30) :: 'SIMULATE_ET', &
                                                  'LINEAR_GWET or SQUARE_GWET', 'SIMULATE_GWSEEP', 'MOVER']

    err = 0; message = ''
    if (len_trim(this%uzf_package_name) == 0) then
      message = 'uzf_package_name must be set: drainage below the soil column enters MODFLOW through UZF'
      err = 20; return
    end if
    pkg = trim(this%mf6_model_name)//'/'//trim(this%uzf_package_name)
    if (.not. (mf6_try_ptr_int(trim(pkg)//'/NODELIST', nodelist) .and. &
               mf6_try_ptr_int(trim(pkg)//'/LANDFLAG', landflag) .and. &
               mf6_try_ptr_double(trim(pkg)//'/SINF_PVAR', this%uzf_sinf) .and. &
               mf6_try_ptr_double(trim(pkg)//'/CELTOP', this%uzf_celtop) .and. &
               mf6_try_ptr_double(trim(pkg)//'/UZFAREA', this%uzf_area) .and. &
               mf6_try_ptr_double(trim(pkg)//'/REJINF', this%uzf_rejinf))) then
      message = 'no UZF package '//trim(this%uzf_package_name)//' in GWF model '//trim(this%mf6_model_name)// &
            ' - check uzf_package_name in the config (upper case, as in the GWF name file)'
      err = 20; return
    end if
    ! UZF ET and groundwater ET are EVT's, seepage is SUMMA's, and rejected infiltration is the coupler's
    do k = 1, size(offflag)
      if (mf6_try_ptr_int(trim(pkg)//'/'//trim(offflag(k)), flag)) then
        if (flag(1) /= 0) then
          message = 'UZF package '//trim(this%uzf_package_name)//' must not set '//trim(offname(k))// &
                ': the coupling supplies that flux'
          err = 20; return
        end if
      end if
    end do

    ! horizontal cell of each reduced node, then of each landflag-1 UZF cell
    allocate(cell_of_node(size(this%mf6_head))); cell_of_node = 0
    do k = 1, this%nlay
      do c = 1, this%nrow*this%ncol
        node = this%to_reduced((k-1)*this%nrow*this%ncol + c)
        if (node >= 1 .and. node <= size(cell_of_node)) cell_of_node(node) = c
      end do
    end do
    allocate(this%uzf_of_cell(this%nrow*this%ncol)); this%uzf_of_cell = 0
    allocate(this%uzf_held(size(nodelist)), this%uzf_rate(size(nodelist)))
    this%uzf_held = 0.0_c_double; this%uzf_rate = 0.0_c_double; this%uzf_kstep = 0
    this%uzf_node => nodelist
    ! the waves and water table a restart carries; without them a restarted UZF starts from THTI
    if (.not. (mf6_try_ptr_double(trim(pkg)//'/CELBOT', this%uzf_celbot) .and. &
               mf6_try_ptr_double(trim(pkg)//'/WATAB', this%uzf_watab) .and. &
               mf6_try_ptr_double(trim(pkg)//'/WATABOLD', this%uzf_watabold) .and. &
               mf6_try_ptr_double(trim(pkg)//'/WCNEW', this%uzf_wcnew) .and. &
               mf6_try_ptr_int(trim(pkg)//'/NWAVST', this%uzf_nwavst) .and. &
               mf6_try_ptr_double(trim(pkg)//'/UZDPST', this%uzf_dpst) .and. &
               mf6_try_ptr_double(trim(pkg)//'/UZTHST', this%uzf_thst) .and. &
               mf6_try_ptr_double(trim(pkg)//'/UZFLST', this%uzf_flst) .and. &
               mf6_try_ptr_double(trim(pkg)//'/UZSPST', this%uzf_spst))) this%uzf_dpst => null()
    if (.not. (mf6_try_ptr_double(trim(pkg)//'/THTR', this%uzf_thtr) .and. &
               mf6_try_ptr_double(trim(pkg)//'/THTS', this%uzf_thts))) this%uzf_thtr => null()
    do iuz = 1, min(size(nodelist), size(landflag))
      if (landflag(iuz) /= 1) cycle
      node = nodelist(iuz)
      if (node < 1 .or. node > size(cell_of_node)) cycle
      if (cell_of_node(node) > 0) this%uzf_of_cell(cell_of_node(node)) = iuz
    end do
    deallocate(cell_of_node)

    ! UZE's infiltration temperature, one per UZF cell, when GWE carries the aquifer temperature
    if (this%have_gwe) then
      if (len_trim(this%uze_package_name) == 0) then
        message = 'uze_package_name must be set with gwe_model_name: UZF infiltration carries SUMMA''s drainage temperature'
        err = 20; return
      end if
      if (.not. mf6_try_ptr_double(trim(this%gwe_model_name)//'/'//trim(this%uze_package_name)//'/TEMPINFL', &
                                   this%uze_temp)) then
        message = 'no UZE package '//trim(this%uze_package_name)//' in GWE model '//trim(this%gwe_model_name)
        err = 20; return
      end if
      if (size(this%uze_temp) /= size(nodelist)) then
        message = 'UZE package '//trim(this%uze_package_name)//' must have one control volume per UZF cell'
        err = 20; return
      end if
    end if
  end subroutine mf6_init_uzf

  ! ==================================================================================
  ! UZF rejected infiltration (m3 s-1, per UZF cell)  ->  per-HRU flux back into the soil column
  ! (m s-1), over the HRU's mapped-cell area as gather_boundary_to_hru forms it.
  ! ==================================================================================
  subroutine mf6_gather_reject_to_hru(this, rej_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: rej_hru(:)
    integer :: i, k, c, iuz
    real(c_double) :: qsum, asum

    do i = 1, this%nHRU
      qsum = 0.0_c_double; asum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        iuz = this%uzf_of_cell(c)
        if (iuz > 0) qsum = qsum + real(this%map_wgt(k), c_double) * this%uzf_rejinf(iuz)
        asum = asum + real(this%map_wgt(k), c_double) * this%cell_area(c)
      end do
      rej_hru(i) = 0.0
      if (asum > 0.0_c_double) rej_hru(i) = real(qsum / asum)
    end do
  end subroutine mf6_gather_reject_to_hru

  ! ==================================================================================
  ! Find the base exchange's GHB and DRN.  Their rows' cells are mapped on the first step, once
  ! the period block has filled NODELIST.
  ! ==================================================================================
  subroutine mf6_init_base(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    character(len=512) :: ghb, drn

    err = 0; message = ''
    if (len_trim(this%base_ghb_package_name) == 0 .and. len_trim(this%base_drn_package_name) == 0) return
    if (len_trim(this%base_ghb_package_name) == 0 .or. len_trim(this%base_drn_package_name) == 0) then
      message = 'base_ghb_package_name and base_drn_package_name are set together'; err = 20; return
    end if
    if (.not. this%feedback) then
      message = 'the base exchange returns flow to SUMMA, so it needs feedback = .true.'; err = 20; return
    end if
    ghb = trim(this%mf6_model_name)//'/'//trim(this%base_ghb_package_name)
    drn = trim(this%mf6_model_name)//'/'//trim(this%base_drn_package_name)
    if (.not. (mf6_try_ptr_double(trim(ghb)//'/BHEAD', this%ghb_bhead) .and. &
               mf6_try_ptr_double(trim(ghb)//'/COND', this%ghb_cond) .and. &
               mf6_try_ptr_double(trim(ghb)//'/SIMVALS', this%ghb_q) .and. &
               mf6_try_ptr_int(trim(ghb)//'/NODELIST', this%ghb_node))) then
      message = 'no GHB package '//trim(this%base_ghb_package_name)//' in GWF model '//trim(this%mf6_model_name)
      err = 20; return
    end if
    if (.not. (mf6_try_ptr_double(trim(drn)//'/ELEV', this%drn_elev) .and. &
               mf6_try_ptr_double(trim(drn)//'/COND', this%drn_cond) .and. &
               mf6_try_ptr_double(trim(drn)//'/SIMVALS', this%drn_q) .and. &
               mf6_try_ptr_int(trim(drn)//'/NODELIST', this%drn_node))) then
      message = 'no DRN package '//trim(this%base_drn_package_name)//' in GWF model '//trim(this%mf6_model_name)
      err = 20; return
    end if
    allocate(this%cond_cell(this%nrow*this%ncol))
    this%have_base = .true.
  end subroutine mf6_init_base

  ! ==================================================================================
  ! SUMMA's base conductance (s-1, per HRU) -> GHB and DRN rows, before MODFLOW solves.  A cell whose
  ! last head is at or above its top exchanges C A (h_prev - h) through the GHB, one below it
  ! C A (top - h) through the DRN once it rises past the top; the other row of the cell is off.
  ! ==================================================================================
  subroutine mf6_set_base_exchange(this, cond_hru, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(in)    :: cond_hru(:)
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer :: r, c, node
    logical :: above

    err = 0; message = ''
    if (.not. allocated(this%ghb_cell)) then
      call base_rows(this%ghb_node, this%ghb_cell, this%base_ghb_package_name)
      if (err /= 0) return
      call base_rows(this%drn_node, this%drn_cell, this%base_drn_package_name)
      if (err /= 0) return
    end if
    call this%scatter_hru_to_array(cond_hru, this%cond_cell)

    do r = 1, size(this%ghb_cell)
      this%ghb_cond(r) = 0.0_c_double
      c = this%ghb_cell(r)
      if (c < 1) cycle
      node = this%top_active_node(c)
      above = this%mf6_head(node) >= this%mf6_top(node)
      this%ghb_bhead(r) = merge(this%mf6_head(node), this%mf6_top(node), above)
      if (above) this%ghb_cond(r) = this%cond_cell(c) * this%cell_area(c)
    end do
    do r = 1, size(this%drn_cell)
      this%drn_cond(r) = 0.0_c_double
      c = this%drn_cell(r)
      if (c < 1) cycle
      node = this%top_active_node(c)
      this%drn_elev(r) = this%mf6_top(node)
      if (this%mf6_head(node) < this%mf6_top(node)) this%drn_cond(r) = this%cond_cell(c) * this%cell_area(c)
    end do

  contains

    ! horizontal cell of each row; every row must sit at its cell's top active node
    subroutine base_rows(nodelist, cell, pkg)
      integer(c_int),       intent(in)  :: nodelist(:)
      integer, allocatable, intent(out) :: cell(:)
      character(len=*),     intent(in)  :: pkg
      integer, allocatable :: cell_of_node(:)
      integer :: k, cc

      allocate(cell_of_node(size(this%mf6_head))); cell_of_node = 0
      do cc = 1, this%nrow*this%ncol
        if (this%top_active_node(cc) >= 1) cell_of_node(this%top_active_node(cc)) = cc
      end do
      allocate(cell(size(nodelist))); cell = 0
      do k = 1, size(nodelist)
        if (nodelist(k) < 1) cycle
        if (nodelist(k) > size(cell_of_node)) cycle
        cell(k) = cell_of_node(nodelist(k))
        if (cell(k) < 1) then
          write(message,'(a,i0,a)') 'base-exchange package '//trim(pkg)//' row ', k, &
                ' is not at the top active node of its cell'
          err = 20; return
        end if
      end do
    end subroutine base_rows
  end subroutine mf6_set_base_exchange

  ! ==================================================================================
  ! What the base exchange moved into the aquifer (m3 s-1, per row) -> per-HRU flux returned to the
  ! column base (m s-1, + = into the column), added onto rej_hru and weighted as gather_reject_to_hru.
  ! ==================================================================================
  subroutine mf6_gather_base_to_hru(this, rej_hru, dt)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: rej_hru(:)
    double precision,        intent(in)    :: dt
    real(c_double), allocatable :: qcell(:)
    real(c_double) :: qsum, asum
    integer :: i, k, c, r

    allocate(qcell(this%nrow*this%ncol)); qcell = 0.0_c_double
    do r = 1, size(this%ghb_cell)
      if (this%ghb_cell(r) > 0) qcell(this%ghb_cell(r)) = qcell(this%ghb_cell(r)) + this%ghb_q(r)
    end do
    do r = 1, size(this%drn_cell)
      if (this%drn_cell(r) > 0) qcell(this%drn_cell(r)) = qcell(this%drn_cell(r)) + this%drn_q(r)
    end do
    if (this%budget) this%bud_base = this%bud_base + sum(qcell) * dt

    do i = 1, this%nHRU
      qsum = 0.0_c_double; asum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        qsum = qsum + real(this%map_wgt(k), c_double) * qcell(c)
        asum = asum + real(this%map_wgt(k), c_double) * this%cell_area(c)
      end do
      if (asum > 0.0_c_double) rej_hru(i) = rej_hru(i) - real(qsum / asum)
    end do
    deallocate(qcell)
  end subroutine mf6_gather_base_to_hru

  ! ==================================================================================
  ! The general version: a per-HRU flux (m s-1) onto a READASARRAYS per-horizontal-cell
  ! MODFLOW array.  RCH's RECHARGE and EVT's RATE are both shaped this way, so both go
  ! through here rather than repeating the weighting.  Cells with no mapped HRU get zero.
  ! ==================================================================================
  subroutine mf6_scatter_hru_to_array(this, flux_hru, arr)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(in)    :: flux_hru(:)
    real(c_double), pointer, intent(inout) :: arr(:)
    real(c_double), allocatable :: num(:), den(:)
    real(c_double) :: a
    integer :: i, k, c

    if (.not. associated(arr)) return

    allocate(num(this%nrow*this%ncol), den(this%nrow*this%ncol))
    num = 0.0_c_double
    den = 0.0_c_double
    do i = 1, this%nHRU
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        a = this%share_area(i, k)
        num(c) = num(c) + a * real(flux_hru(i), c_double)
        den(c) = den(c) + a
      end do
    end do

    ! the array is indexed by horizontal cell (row-major) for a READASARRAYS package
    do c = 1, min(size(arr), this%nrow*this%ncol)
      if (den(c) > 0.0_c_double) then
        arr(c) = num(c) / den(c)
      else
        arr(c) = 0.0_c_double
      end if
    end do
    deallocate(num, den)
  end subroutine mf6_scatter_hru_to_array

  ! ==================================================================================
  ! The area HRU i holds of map entry k's cell (m2): its per-HRU weight times the HRU's area,
  ! so area-intersection weights give the intersected area. Without HRU areas, weight times cell area.
  ! ==================================================================================
  real(c_double) function mf6_share_area(this, i, k)
    class(mf6_coupler_type), intent(in) :: this
    integer,                 intent(in) :: i, k
    if (allocated(this%hru_area)) then
      mf6_share_area = real(this%map_wgt(k), c_double) * this%hru_area(i)
    else
      mf6_share_area = real(this%map_wgt(k), c_double) * this%cell_area(this%map_cell(k))
    end if
  end function mf6_share_area

  ! ==================================================================================
  ! MODFLOW head (m, per node)  ->  SUMMA prescribed lower-BC matric head (m, per HRU).
  ! The head is sampled at the top-most active node of each mapped column and converted
  ! to a matric (pressure) head at the base of the SUMMA soil column:
  !     lowerBoundHead = h_mf6 - (z_surface_HRU - soil_thk(HRU))
  ! where soil_thk is SUMMA's own per-HRU soil-column depth.
  ! positive => saturated / positive pressure head at the soil base.
  ! ==================================================================================
  subroutine mf6_gather_head_to_hru(this, head_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: head_hru(:)
    integer :: i, k, c, node
    real(c_double) :: hsum, wsum, zbase

    if (.not. allocated(this%blend_warned)) allocate(this%blend_warned(this%nHRU), source=.false.)
    do i = 1, this%nHRU
      hsum = 0.0_c_double
      wsum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)                ! horizontal (row-major) cell index
        node = this%top_active_node(c)
        if (node > 0) then
          hsum = hsum + real(this%map_wgt(k), c_double) * this%mf6_head(node)
          wsum = wsum + real(this%map_wgt(k), c_double)
        end if
      end do
      if (wsum > 0.0_c_double) then
        zbase = real(this%hru_z(i), c_double) - real(this%soil_thk(i), c_double)
        head_hru(i) = real(hsum / wsum - zbase)
        ! over several cells the flux answers only their mean head, so the explicit exchange can bounce in the blend
        if (this%map_ptr(i+1) - this%map_ptr(i) > 1 .and. head_hru(i) > -BASE_BLEND) then
          if (.not. this%blend_warned(i)) write(*,'(a,i0,a,i0,a,f0.2,a)') 'summa_modflow6: WARNING - HRU ', i, &
            ' over ', this%map_ptr(i+1) - this%map_ptr(i), ' cells has its mean head ', head_hru(i), &
            ' m from its soil base, at or above the blend: the explicit base exchange may bounce; give its cells an HRU each'
          this%blend_warned(i) = .true.
        end if
      end if
    end do
  end subroutine mf6_gather_head_to_hru

  ! ==================================================================================
  ! The restarted water table per HRU, for the driver to hand SUMMA before step 1: head (m, matric
  ! head at the soil base), aquifer storage (m), the transpiration limiting factor (-) and the
  ! aquifer temperature (K).  No boundary flow is known until MODFLOW has solved a step, so
  ! baseflow is not returned.
  ! ==================================================================================
  subroutine mf6_restart_state(this, head_hru, stor_hru, lim_hru, atemp_hru, infil_lim_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: head_hru(:)
    real,                    intent(inout) :: stor_hru(:)
    real, optional,          intent(inout) :: lim_hru(:)
    real, optional,          intent(inout) :: atemp_hru(:)
    real, optional,          intent(inout) :: infil_lim_hru(:)
    integer :: i

    if (.not. (this%restarted .and. this%feedback)) return
    call this%gather_head_to_hru(head_hru)
    if (this%have_sy) then
      do i = 1, this%nHRU
        stor_hru(i) = this%sy_hru(i) * head_hru(i)
      end do
    end if
    if (present(lim_hru)) call this%gather_gwet_limit(lim_hru)
    if (present(infil_lim_hru)) call this%gather_infil_limit(infil_lim_hru)
    if (present(atemp_hru) .and. allocated(this%temp_rst)) call this%gather_temp_to_hru(atemp_hru)
  end subroutine mf6_restart_state

  ! ==================================================================================
  ! MODFLOW 6  ->  SUMMA aquifer bookkeeping (per HRU), only when feedback=.true.:
  !   scalarAquiferStorage  = Sy * (water table - soil-column base) = sy_hru * head_hru (m)
  !   scalarAquiferBaseflow = -(sum of <bflow_package> flow over the HRU's mapped cells)
  !                           divided by the mapped-cell area  (m s-1, + = out of aquifer)
  ! ==================================================================================
  subroutine mf6_gather_aquifer_to_hru(this, head_hru, stor_hru, bflow_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(in)    :: head_hru(:)
    real,                    intent(inout) :: stor_hru(:)
    real,                    intent(inout) :: bflow_hru(:)
    integer :: i

    if (this%have_sy) then
      do i = 1, this%nHRU
        stor_hru(i) = this%sy_hru(i) * head_hru(i)
      end do
    end if

    if (this%have_bflow) call this%gather_role_to_hru(ROLE_BASEFLOW, bflow_hru)
  end subroutine mf6_gather_aquifer_to_hru

  ! ==================================================================================
  ! Aquifer transpiration limiting factor per HRU: the clipped water-table ramp
  ! clamp(1 + psi/reach, 0, 1) evaluated at each mapped cell against that cell's own DIS/TOP and
  ! returned as the map-weighted mean.  reach is rootingDepth minus the soil-column depth.
  ! ==================================================================================
  subroutine mf6_gather_gwet_limit(this, lim_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: lim_hru(:)
    integer :: i, k, c, node
    real(c_double) :: fsum, wsum, psi, reach, fac

    if (.not. allocated(this%root_reach)) return
    if (.not. associated(this%mf6_top)) return

    do i = 1, this%nHRU
      reach = real(this%root_reach(i), c_double)
      if (reach <= 0.0_c_double) then; lim_hru(i) = 0.0; cycle; end if
      fsum = 0.0_c_double; wsum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        node = this%top_active_node(c)
        if (node < 1 .or. node > size(this%mf6_head)) cycle
        if (node > size(this%mf6_top)) cycle
        ! psi at the base of SUMMA's soil column, using THIS cell's top
        psi = this%mf6_head(node) - this%mf6_top(node)
        fac = 1.0_c_double + psi/reach
        if (fac < 0.0_c_double) fac = 0.0_c_double
        if (fac > 1.0_c_double) fac = 1.0_c_double
        fsum = fsum + real(this%map_wgt(k), c_double) * fac
        wsum = wsum + real(this%map_wgt(k), c_double)
      end do
      if (wsum > 0.0_c_double) lim_hru(i) = real(fsum / wsum)
    end do
  end subroutine mf6_gather_gwet_limit

  ! ==================================================================================
  ! Aquifer control on SUMMA's infiltrating area per HRU: SUMMA's compression closure evaluated at
  ! each mapped cell on the hydrostatic pressure its water table puts over the closure zone, and
  ! returned as the map-weighted mean.  With pressure a at the surface (m, head less land surface)
  ! the zone's mean squared positive head is ((a + z)^3 - a^3)/(3z), (a + z)^3/(3z) once the water
  ! table is inside it, or 0.
  ! ==================================================================================
  subroutine mf6_gather_infil_limit(this, lim_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: lim_hru(:)
    integer :: i, k, c, node
    real(c_double) :: fsum, wsum, zone, a, hmeanSq, fac, dfac

    if (.not. allocated(this%root_zone)) return

    do i = 1, this%nHRU
      zone = real(this%root_zone(i), c_double)
      if (zone <= 0.0_c_double) cycle
      fsum = 0.0_c_double; wsum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        node = this%top_active_node(c)
        if (node < 1 .or. node > size(this%mf6_head)) cycle
        if (node > size(this%mf6_top)) cycle
        a = this%mf6_head(node) - (this%mf6_top(node) + real(this%soil_thk(i), c_double))
        if (a >= 0.0_c_double) then
          hmeanSq = ((a + zone)**3 - a**3)/(3.0_c_double*zone)
        else if (a > -zone) then
          hmeanSq = (a + zone)**3/(3.0_c_double*zone)
        else
          hmeanSq = 0.0_c_double
        end if
        call compressionLimiter(hmeanSq, fac, dfac)
        fsum = fsum + real(this%map_wgt(k), c_double) * fac
        wsum = wsum + real(this%map_wgt(k), c_double)
      end do
      if (wsum > 0.0_c_double) lim_hru(i) = real(fsum / wsum)
    end do
  end subroutine mf6_gather_infil_limit

  ! ==================================================================================
  ! GWE temperature (degC, per node)  ->  SUMMA aquifer temperature (K, per HRU): the map-weighted
  ! mean over the HRU's cells, each sampled at the water table, the node gather_head_to_hru uses.
  ! ==================================================================================
  subroutine mf6_gather_temp_to_hru(this, temp_hru)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(inout) :: temp_hru(:)
    integer :: i, k, c, node
    real(c_double) :: tsum, wsum

    do i = 1, this%nHRU
      tsum = 0.0_c_double; wsum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        node = this%top_active_node(c)
        if (node < 1 .or. node > size(this%mf6_temp)) cycle
        tsum = tsum + real(this%map_wgt(k), c_double) * this%mf6_temp(node)
        wsum = wsum + real(this%map_wgt(k), c_double)
      end do
      if (wsum > 0.0_c_double) temp_hru(i) = real(tsum / wsum + TFREEZE_K)
    end do
  end subroutine mf6_gather_temp_to_hru

  ! ==================================================================================
  ! SUMMA conduction out the soil base (W m-2, per HRU)  ->  GWE ESL loading (W, per list row):
  ! spread over the mapped cells as scatter_hru_to_array does, then placed on the row whose node
  ! is that cell's water-table node.  Rows at any other node get nothing.
  ! ==================================================================================
  subroutine mf6_scatter_nrg_to_esl(this, bnrg_hru, dt)
    class(mf6_coupler_type), intent(inout) :: this
    real,                    intent(in)    :: bnrg_hru(:)
    double precision,        intent(in)    :: dt
    integer, allocatable :: cell_of_node(:)
    integer :: i, c, r, node

    call this%scatter_hru_to_array(bnrg_hru, this%bnrg_cell)
    allocate(cell_of_node(size(this%mf6_head))); cell_of_node = 0
    do c = 1, this%nrow*this%ncol
      node = this%top_active_node(c)
      if (node >= 1) cell_of_node(node) = c
    end do

    do r = 1, min(size(this%mf6_esl_rate), size(this%mf6_esl_node))
      this%mf6_esl_rate(r) = 0.0_c_double
      node = this%mf6_esl_node(r)
      if (node < 1 .or. node > size(cell_of_node)) cycle
      c = cell_of_node(node)
      if (c < 1) cycle
      this%mf6_esl_rate(r) = this%bnrg_cell(c) * this%cell_area(c)
      if (this%budget) this%bud_heat_taken = this%bud_heat_taken + this%mf6_esl_rate(r) * dt
    end do
    if (this%budget) then
      do i = 1, this%nHRU
        this%bud_heat_sent = this%bud_heat_sent + this%hru_area(i) * dble(bnrg_hru(i)) * dt
      end do
    end if
    deallocate(cell_of_node)
  end subroutine mf6_scatter_nrg_to_esl

  ! ==================================================================================
  ! Sum every found boundary package carrying the given role into one per-HRU flux.
  ! ==================================================================================
  subroutine mf6_gather_role_to_hru(this, role, out_hru)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(in)    :: role
    real,                    intent(inout) :: out_hru(:)
    integer :: ib
    logical :: first

    first = .true.
    do ib = 1, this%nbnd
      if (this%bnd(ib)%role /= role) cycle
      if (.not. this%bnd(ib)%found) cycle
      call this%gather_boundary_to_hru(ib, out_hru, accumulate = .not. first)
      first = .false.
    end do
  end subroutine mf6_gather_role_to_hru

  ! ==================================================================================
  ! One boundary package's simulated flow  ->  per-HRU flux (m s-1, + = out of aquifer):
  !     out_hru(i) = -( sum_k w_ik Q_k ) / ( sum_k w_ik A_k )
  ! MODFLOW reports boundary flow positive INTO the aquifer, hence the sign flip; NODELIST holds
  ! reduced node numbers, hence to_reduced.
  ! ==================================================================================
  subroutine mf6_gather_boundary_to_hru(this, ib, out_hru, accumulate)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(in)    :: ib           ! index into this%bnd
    real,                    intent(inout) :: out_hru(:)
    logical, optional,       intent(in)    :: accumulate   ! .true. => add to out_hru rather than overwrite
    integer :: i, k, c, kb, nr
    real(c_double), allocatable :: qnode(:)   ! this package's flow at each reduced node (m3 s-1)
    real(c_double) :: fnum, aden
    real           :: flux
    logical        :: add

    add = .false.
    if (present(accumulate)) add = accumulate

    allocate(qnode(size(this%mf6_head))); qnode = 0.0_c_double
    do kb = 1, size(this%bnd(ib)%simvals)
      nr = this%bnd(ib)%nodelist(kb)
      if (nr >= 1 .and. nr <= size(qnode)) qnode(nr) = qnode(nr) + this%bnd(ib)%simvals(kb)
    end do

    do i = 1, this%nHRU
      fnum = 0.0_c_double     ! signed boundary flow over the HRU's mapped cells (m3 s-1, + into aquifer)
      aden = 0.0_c_double     ! matching mapped-cell plan area (m2)
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        nr = this%to_reduced(c)                  ! boundary NODELIST holds reduced node numbers
        if (nr >= 1 .and. nr <= size(qnode)) fnum = fnum + real(this%map_wgt(k), c_double) * qnode(nr)
        aden = aden + real(this%map_wgt(k), c_double) * this%cell_area(c)
      end do
      if (aden > 0.0_c_double) then
        flux = real(-fnum / aden)
        if (add) then
          out_hru(i) = out_hru(i) + flux
        else
          out_hru(i) = flux
        end if
      end if
    end do
  end subroutine mf6_gather_boundary_to_hru

  ! Map-weighted MODFLOW specific yield per HRU (fixed for the run).
  subroutine mf6_build_sy_hru(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: i, k, c, nr
    real(c_double) :: wnum, wden
    do i = 1, this%nHRU
      wnum = 0.0_c_double; wden = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        nr = this%to_reduced(c)
        if (nr < 1 .or. nr > size(this%mf6_sy)) cycle
        wnum = wnum + real(this%map_wgt(k), c_double) * this%mf6_sy(nr)
        wden = wden + real(this%map_wgt(k), c_double)
      end do
      if (wden > 0.0_c_double) this%sy_hru(i) = real(wnum / wden)
    end do
  end subroutine mf6_build_sy_hru

  ! After a step MODFLOW did not converge in: err=20 if any column's top active head is more than
  ! diverged_head above its cell top, a solution that has run away rather than one slightly off.
  subroutine mf6_check_diverged(this, istep, err, message)
    class(mf6_coupler_type), intent(in)  :: this
    integer,                 intent(in)  :: istep     ! coupling step MODFLOW did not converge in
    integer,                 intent(out) :: err
    character(len=*),        intent(out) :: message
    integer :: c, node, cmax
    real(c_double) :: rise, rmax
    err = 0; message = ''
    if (.not. associated(this%mf6_top)) return
    rmax = -huge(1._c_double); cmax = 0
    do c = 1, this%nrow*this%ncol
      node = this%top_active_node(c)
      if (node < 1 .or. node > size(this%mf6_top)) cycle
      rise = this%mf6_head(node) - this%mf6_top(node)
      if (rise > rmax) then; rmax = rise; cmax = c; end if
    end do
    if (cmax > 0 .and. rmax > this%diverged_head) then
      write(message,'(a,i0,a,i0,a,i0,a,es10.3,a)') 'MODFLOW did not converge at coupling step ', istep, &
            ' and its head in row ', (cmax-1)/this%ncol+1, ', column ', mod(cmax-1,this%ncol)+1, ' is ', rmax, &
            ' m above the cell top (diverged_head in the &coupler namelist); run stopped'
      err = 20
    end if
  end subroutine mf6_check_diverged

  ! Walk down horizontal column choriz and return the REDUCED (solution) node number
  ! of the first layer with a usable head, or -1 if inactive/dry everywhere.
  integer function mf6_top_active_node(this, choriz) result(node)
    class(mf6_coupler_type), intent(in) :: this
    integer,                 intent(in) :: choriz    ! (irow-1)*ncol + icol
    integer :: ilay, nr
    node = -1
    do ilay = 1, this%nlay
      nr = this%to_reduced((ilay-1)*this%nrow*this%ncol + choriz)
      if (nr >= 1 .and. nr <= size(this%mf6_head)) then
        if (this%mf6_head(nr) > -1.0e29_c_double) then   ! HNOFLO / HDRY guard
          node = nr
          return
        end if
      end if
    end do
  end function mf6_top_active_node

  ! full (user) node number -> reduced (solution) node number; <= 0 if the cell is
  ! inactive.  Identity when IDOMAIN removes no cells (grid not reduced).
  integer function mf6_to_reduced(this, nfull) result(nred)
    class(mf6_coupler_type), intent(in) :: this
    integer,                 intent(in) :: nfull
    if (this%grid_reduced) then
      if (nfull >= 1 .and. nfull <= size(this%mf6_nodered)) then
        nred = this%mf6_nodered(nfull)
      else
        nred = -1
      end if
    else
      nred = nfull
    end if
  end function mf6_to_reduced

  ! ==================================================================================
  ! Build the HRU -> horizontal-cell weight map, either from an external weight file
  ! or, by default, as a nearest-cell assignment using the MODFLOW 6 DIS geometry.
  ! ==================================================================================
  subroutine mf6_build_map(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer :: i, j, c
    real(c_double) :: dx, dy

    err = 0; message = ''

    allocate(this%cell_area(this%nrow*this%ncol))
    do i = 1, this%nrow
      do j = 1, this%ncol
        c = (i-1)*this%ncol + j
        ! CELLX/CELLY are grid-local centres; DELR = spacing in x, DELC in y.
        ! Approximate the plan area from local centre spacing (uniform grids exact).
        dx = cell_spacing(this%cellx, j, this%ncol)
        dy = cell_spacing(this%celly, i, this%nrow)
        this%cell_area(c) = dx * dy
      end do
    end do

    if (len_trim(this%map_file) > 0) then
      call this%read_map_file(err, message)
    else
      call this%build_nearest_cell_map
    end if
    if (err /= 0) return

    call this%check_hru_elevation(err, message)
  end subroutine mf6_build_map

  ! The coupler makes a handful of assumptions about the MODFLOW 6 model it is handed, and every
  ! one of them fails silently rather than loudly if it is wrong: fluxes off by a fixed factor,
  ! a water table interpreted in the wrong units, recharge landing on the wrong cells.  Check
  ! them here, right after mf6_initialize, before any of it can be mistaken for a bad simulation.
  ! utils/test/test_mflow/README.md states the same requirements for whoever builds the MODFLOW model.
  subroutine mf6_check_model(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer(c_int), pointer :: itmuni(:) => null(), lenuni(:) => null(), mshape(:) => null()
    real(c_double), pointer :: rch(:) => null()
    integer(c_int) :: nbytes, isize
    integer :: ncpl
    character(len=12), parameter :: tunit(0:5) = [ character(len=12) :: &
        'undefined', 'seconds', 'minutes', 'hours', 'days', 'years' ]
    character(len=12), parameter :: lunit(0:3) = [ character(len=12) :: &
        'undefined', 'feet', 'meters', 'centimeters' ]

    err = 0; message = ''

    ! -- time unit: SUMMA's data_step and every flux exchanged here are per second --
    if (mf6_try_ptr_int('TDIS/ITMUNI', itmuni)) then
      if (itmuni(1) == 0) then
        write(*,'(a)') 'summa_modflow6: WARNING - TDIS has no TIME_UNITS; assuming SECONDS. '// &
              'The MODFLOW delt check below is then the only guard on the time unit.'
      else if (itmuni(1) /= 1) then
        message = 'TDIS TIME_UNITS must be SECONDS, not '//trim(tunit(min(max(itmuni(1),0),5)))
        err = 20; return
      end if
    end if

    ! -- length unit: heads, elevations and cell geometry are all read as metres --
    if (mf6_try_ptr_int(trim(this%mf6_model_name)//'/DIS/LENUNI', lenuni)) then
      if (lenuni(1) == 0) then
        write(*,'(a)') 'summa_modflow6: WARNING - DIS has no LENGTH_UNITS; assuming METERS. '// &
              'HRU elevations are checked against DIS TOP below, which will catch feet.'
      else if (lenuni(1) /= 2) then
        message = 'DIS LENGTH_UNITS must be METERS, not '//trim(lunit(min(max(lenuni(1),0),3)))
        err = 20; return
      end if
    end if

    ! -- a single GWF model: anything else in the simulation is simply not coupled --
    if (mf6_get_var_nbytes(cstr('__INPUT__/SIM/NAM/MTYPE'), nbytes) == BMI_OK .and. &
        mf6_get_var_itemsize(cstr('__INPUT__/SIM/NAM/MTYPE'), isize) == BMI_OK) then
      if (isize > 0 .and. nbytes/isize > merge(2, 1, len_trim(this%gwe_model_name) > 0)) &
        write(*,'(a,i0,a)') 'summa_modflow6: WARNING - mfsim.nam lists ', nbytes/isize, &
              ' models; only '//trim(this%mf6_model_name)//' and any gwe_model_name are coupled to SUMMA'
    end if

    ! -- discretised with DIS: MSHAPE is (nlay,nrow,ncol) for DIS, shorter for DISV/DISU, and
    !    the HRU->cell map, the nearest-cell map and the RCH array all index a structured grid
    if (.not. mf6_try_ptr_int(trim(this%mf6_model_name)//'/DIS/MSHAPE', mshape)) then
      message = 'no DIS grid found for GWF model '//trim(this%mf6_model_name)// &
            ' - check mf6_model_name in the config (upper case, as in mfsim.nam); the coupler '// &
            'requires a single GWF model discretised with DIS, not DISV or DISU'
      err = 20; return
    end if
    if (size(mshape) /= 3) then
      write(message,'(a,i0,a)') trim(this%mf6_model_name)//' is not a DIS grid '// &
            '(MSHAPE has ', size(mshape), ' entries, DIS has 3); DISV and DISU are not supported'
      err = 20; return
    end if
    ncpl = mshape(2) * mshape(3)

    ! -- RCH with READASARRAYS: RECHARGE is then one value per horizontal cell, which is what
    !    scatter_drainage_to_rch writes into; a list-based RCH gives one value per list entry
    if (.not. mf6_try_ptr_double(trim(this%mf6_model_name)//'/'//trim(this%rch_package_name)// &
                                 '/RECHARGE', rch)) then
      message = 'no RCH package '//trim(this%rch_package_name)//' in GWF model '// &
            trim(this%mf6_model_name)//' - check rch_package_name in the config (upper case, as in '// &
            'the GWF name file)'
      err = 20; return
    end if
    if (size(rch) /= ncpl) then
      write(message,'(a,i0,a,i0,a)') 'RCH package '//trim(this%rch_package_name)// &
            ' must be declared READASARRAYS: its RECHARGE array has ', size(rch), &
            ' entries, not one per horizontal cell (', ncpl, ')'
      err = 20; return
    end if
  end subroutine mf6_check_model

  ! Each HRU's soil-column base must be that of the MODFLOW cells it maps to, because
  ! gather_head_to_hru forms  lowerBoundHead = h_mf6 - (z_surface_HRU - soil_thickness).  If the two
  ! disagree the soil column is handed a water table that is metres above or below it, and SUMMA
  ! fails to converge with no indication of why, so check it up front rather than leave it to chance.
  ! The comparison is made at land surface, a cell's being its soil base plus the column depth.
  subroutine mf6_check_hru_elevation(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    real(c_double) :: zsum, wsum, ztop, dz, dz_worst, z_tol
    integer :: i, k, c, node, nbad, nvar, i_worst
    real(c_double), parameter :: z_tol_default = 10.0_c_double   ! m, generous: catches wrong-band mistakes

    err = 0; message = ''

    if (.not. associated(this%mf6_top)) return      ! nothing to check against

    ! tolerance serves lowerBoundHead, the prescribed head at the base of the soil column
    z_tol = z_tol_default

    nbad = 0; dz_worst = 0.0_c_double; i_worst = 0
    do i = 1, this%nHRU
      zsum = 0.0_c_double; wsum = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        node = this%top_active_node(c)       ! DIS/TOP is in reduced node numbering, as DIS/X is
        if (node < 1 .or. node > size(this%mf6_top)) cycle
        zsum = zsum + real(this%map_wgt(k), c_double) * (this%mf6_top(node) + real(this%soil_thk(i), c_double))
        wsum = wsum + real(this%map_wgt(k), c_double)
      end do
      if (wsum <= 0.0_c_double) cycle
      ztop = zsum / wsum
      dz = ztop - real(this%hru_z(i), c_double)
      if (abs(dz) > abs(dz_worst)) then; dz_worst = dz; i_worst = i; end if
      if (abs(dz) > z_tol) then
        nbad = nbad + 1
        write(*,'(a,i0,2(a,f10.2),a,f8.2,a)') 'summa_modflow6: HRU ', i, ' elevation ', this%hru_z(i), &
          ' m disagrees with the mean land surface of its MODFLOW cells, ', ztop, ' m (out by ', dz, ' m)'
      end if
    end do
    if (nbad > 0) then
      write(message,'(a,f0.2,a)') 'set each HRU elevation in attributes.nc to the mean land '// &
        'surface of the cells it maps to, or fix the map_file; lowerBoundHead is formed from the '// &
        'difference, so a mismatch puts the water table off the soil column. Tolerance in use: ', &
        z_tol, ' m'
      err = 20; return
    end if

    ! Report the offset even when it passes, because it is a SYSTEMATIC bias in psi rather than
    ! noise: every HRU's water table is shifted by it, in the same direction, for the whole run.
    if (i_worst > 0 .and. abs(dz_worst) > 0.25d0) &
      write(*,'(a,f0.2,a,i0,a)') 'summa_modflow6: NOTE - largest HRU elevation offset from mean cell land surface is ', &
        dz_worst, ' m (HRU ', i_worst, '); this shifts the water table SUMMA sees by that amount'
  end subroutine mf6_check_hru_elevation

  ! Is the stress period MODFLOW has just prepared a steady-state one?
  !
  ! <MODEL>/ISS is the GWF model's steady-state flag (gwf.f90 allocates it; gwf-sto.f90 points at
  ! it and sets it from each period's STO PERIOD block).  It is only meaningful once a step has
  ! been prepared, which is why callers prepare first and ask afterwards.  A model with no STO
  ! package, or one where the flag cannot be read, is treated as transient - the safe default,
  ! since that is exactly how the coupler behaved before steady-state periods were supported.
  logical function mf6_is_steady_state(this) result(ss)
    class(mf6_coupler_type), intent(in) :: this
    integer(c_int), pointer :: iss(:) => null()
    ss = .false.
    if (.not. mf6_try_ptr_int(trim(this%mf6_model_name)//'/ISS', iss)) return
    if (size(iss) < 1) return
    ss = (iss(1) /= 0)
  end function mf6_is_steady_state

  ! ==================================================================================
  ! Coupled restart of the MODFLOW head field: <MODEL>/X is written before finalize and read back
  ! over IC/STRT after initialize.  gwf_ad copies x into xold on every non-retry step, so writing X
  ! alone sets both the initial and the previous-step head.  The file carries a magic string, the
  ! grid shape and the reduced node count, then optional sections: GWE's temperatures, and UZF's
  ! waves, water table, water content and the coupler's hold, which replace the waves UZF builds
  ! from THTI at its first stress period.  Paths resolve against the process working directory.
  ! ==================================================================================
  subroutine mf6_head_restart_read(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    character(len=8)  :: magic
    integer           :: fu, rc, nlay, nrow, ncol, n, nwav, iuz
    logical           :: there
    character(len=1024) :: path

    err = 0; message = ''
    if (len_trim(this%head_restart_read) == 0) return

    path = this%resolve_path(this%head_restart_read)
    inquire(file=trim(path), exist=there)
    if (.not. there) then
      write(*,'(a)') 'summa_modflow6: WARNING - head_restart_read file "'//trim(path)// &
        '" does not exist; starting MODFLOW from IC/STRT instead'
      return
    end if

    open(newunit=fu, file=trim(path), form='unformatted', access='stream', &
         action='read', status='old', iostat=rc)
    if (rc /= 0) then
      message = 'cannot open head restart file '//trim(path); err = 20; return
    end if
    read(fu, iostat=rc) magic, nlay, nrow, ncol, n
    if (rc /= 0 .or. magic /= 'SUMMF6HD') then
      close(fu); message = trim(path)//' is not a SUMMA-MODFLOW head restart file'; err = 20; return
    end if
    if (nlay /= this%nlay .or. nrow /= this%nrow .or. ncol /= this%ncol .or. n /= size(this%mf6_head)) then
      close(fu)
      write(message,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') &
        'head restart file '//trim(path)//' was written for a different model: ', &
        nlay, 'x', nrow, 'x', ncol, ' with ', n, ' active nodes, but this model is ', &
        this%nlay, 'x', this%nrow, 'x', this%ncol, ' with ', size(this%mf6_head), ' active nodes'
      err = 20; return
    end if
    read(fu, iostat=rc) this%mf6_head
    if (rc /= 0) then
      close(fu); message = 'error reading heads from '//trim(path); err = 20; return
    end if
    this%head_rst  = this%mf6_head
    this%restarted = .true.
    write(*,'(a,i0,a)') 'summa_modflow6: restarted MODFLOW from ', n, ' heads in '//trim(path)

    ! UZF's water table is set from STRT at initialize; the waves MODFLOW builds at step 1 need the restart's
    if (associated(this%uzf_watab)) then
      do iuz = 1, size(this%uzf_watab)
        this%uzf_watab(iuz) = min(max(this%mf6_head(this%uzf_node(iuz)), this%uzf_celbot(iuz)), this%uzf_celtop(iuz))
      end do
      this%uzf_watabold = this%uzf_watab
    end if

    ! then GWE temperatures and UZF's state, each when the file was written with it
    do
      read(fu, iostat=rc) magic, n
      if (rc /= 0) exit
      if (magic == 'SUMMF6TE') then
        if (allocated(this%temp_rst)) deallocate(this%temp_rst)
        allocate(this%temp_rst(n))
        read(fu, iostat=rc) this%temp_rst
        if (rc /= 0) then
          close(fu); message = 'error reading temperatures from '//trim(path); err = 20; return
        end if
        if (.not. this%have_gwe .or. n /= size(this%mf6_temp)) then
          deallocate(this%temp_rst)
        else
          this%mf6_temp = this%temp_rst
          write(*,'(a,i0,a)') 'summa_modflow6: restarted GWE from ', n, ' temperatures in '//trim(path)
        end if
      else if (magic == 'SUMMF6UZ') then
        read(fu, iostat=rc) nwav
        if (rc == 0) then
          if (allocated(this%uzf_rst)) deallocate(this%uzf_rst, this%uzf_rst_nwavst)
          allocate(this%uzf_rst((4*nwav + 5)*n), this%uzf_rst_nwavst(n))
          read(fu, iostat=rc) this%uzf_rst, this%uzf_rst_nwavst, this%uzf_rst_kstep
          this%uzf_rst_nw = nwav
        end if
        if (rc /= 0) then
          close(fu); message = 'error reading the UZF state from '//trim(path); err = 20; return
        end if
        if (.not. associated(this%uzf_dpst)) then
          deallocate(this%uzf_rst, this%uzf_rst_nwavst)
        else if (n /= size(this%uzf_watab) .or. nwav*n > size(this%uzf_dpst)) then
          close(fu); message = trim(path)//' holds the state of a different UZF package'; err = 20; return
        else
          write(*,'(a,i0,a)') 'summa_modflow6: restarted UZF from the state of ', n, ' cells in '//trim(path)
        end if
      else if (magic == 'SUMMF6UT') then
        if (allocated(this%uzf_rst_tht)) deallocate(this%uzf_rst_tht)
        allocate(this%uzf_rst_tht(2*n))
        read(fu, iostat=rc) this%uzf_rst_tht
        if (rc /= 0) then
          close(fu); message = 'error reading the UZF water content range from '//trim(path); err = 20; return
        end if
        if (.not. associated(this%uzf_thtr)) then
          deallocate(this%uzf_rst_tht)
        else if (n /= size(this%uzf_thtr)) then
          close(fu); message = trim(path)//' holds the state of a different UZF package'; err = 20; return
        end if
      else
        exit
      end if
    end do
    close(fu)
    if (this%have_gwe .and. .not. allocated(this%temp_rst)) write(*,'(a)') 'summa_modflow6: WARNING - '// &
      trim(path)//' holds no GWE temperatures; GWE starts from its IC/STRT'
    if (associated(this%uzf_dpst) .and. .not. allocated(this%uzf_rst)) write(*,'(a)') 'summa_modflow6: WARNING - '// &
      trim(path)//' holds no UZF state; UZF starts from THTI'
  end subroutine mf6_head_restart_read

  ! The restart's UZF state over the waves MODFLOW has just built from THTI, and the coupler's hold.
  subroutine mf6_uzf_restart_apply(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: n, m, nw

    if (.not. allocated(this%uzf_rst)) return
    n = size(this%uzf_watab); nw = this%uzf_rst_nw; m = nw*n
    call put_waves(this%uzf_dpst, this%uzf_rst(1:m))
    call put_waves(this%uzf_thst, this%uzf_rst(m+1:2*m))
    call put_waves(this%uzf_flst, this%uzf_rst(2*m+1:3*m))
    call put_waves(this%uzf_spst, this%uzf_rst(3*m+1:4*m))
    this%uzf_watab    = this%uzf_rst(4*m+1:4*m+n)
    this%uzf_watabold = this%uzf_rst(4*m+n+1:4*m+2*n)
    this%uzf_wcnew    = this%uzf_rst(4*m+2*n+1:4*m+3*n)
    this%uzf_held     = this%uzf_rst(4*m+3*n+1:4*m+4*n)
    this%uzf_rate     = this%uzf_rst(4*m+4*n+1:4*m+5*n)
    this%uzf_nwavst   = this%uzf_rst_nwavst
    if (allocated(this%uzf_rst_tht)) call remap_waves()
    this%uzf_kstep    = min(this%uzf_rst_kstep, this%uzf_nbatch - 1)
    this%bud_held0    = sum(this%uzf_area * (this%uzf_held + &
                            this%uzf_rate * this%bud_dt * (this%uzf_nbatch - this%uzf_kstep)))
    deallocate(this%uzf_rst, this%uzf_rst_nwavst)
    if (allocated(this%uzf_rst_tht)) deallocate(this%uzf_rst_tht)
  contains
    ! water contents written for another THTR/THTS keep their place in it, so the fluxes are unchanged
    ! and the speeds, flux over water content, scale inversely
    subroutine remap_waves()
      real(c_double), pointer :: th(:,:), sp(:,:)
      real(c_double) :: r0, r
      integer :: i, k
      th(1:size(this%uzf_thst)/n, 1:n) => this%uzf_thst
      sp(1:size(this%uzf_spst)/n, 1:n) => this%uzf_spst
      do i = 1, n
        r0 = this%uzf_rst_tht(n+i) - this%uzf_rst_tht(i)
        r  = this%uzf_thts(i) - this%uzf_thtr(i)
        if (r0 <= 0._c_double .or. r <= 0._c_double) cycle
        if (r == r0 .and. this%uzf_thtr(i) == this%uzf_rst_tht(i)) cycle
        do k = 1, max(1, this%uzf_nwavst(i))
          th(k,i) = this%uzf_thtr(i) + (th(k,i) - this%uzf_rst_tht(i)) * (r/r0)
          sp(k,i) = sp(k,i) * (r0/r)
        end do
        this%uzf_wcnew(i) = this%uzf_thtr(i) + (this%uzf_wcnew(i) - this%uzf_rst_tht(i)) * (r/r0)
      end do
    end subroutine remap_waves
    ! the first nw of each cell's waves; those past them stay as UZF set them
    subroutine put_waves(flat, val)
      real(c_double), pointer, intent(in) :: flat(:)
      real(c_double),          intent(in) :: val(:)
      real(c_double), pointer :: w(:,:)
      w(1:size(flat)/n, 1:n) => flat
      w(1:nw, :) = reshape(val, [nw, n])
    end subroutine put_waves
  end subroutine mf6_uzf_restart_apply

  subroutine mf6_head_restart_write(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: fu, rc, n, nw
    real(c_double), pointer :: dpst(:,:), thst(:,:), flst(:,:), spst(:,:)
    character(len=1024) :: path

    if (len_trim(this%head_restart_write) == 0) return
    if (.not. associated(this%mf6_head)) return

    path = this%resolve_path(this%head_restart_write)
    open(newunit=fu, file=trim(path), form='unformatted', access='stream', &
         action='write', status='replace', iostat=rc)
    if (rc /= 0) then
      write(*,'(a)') 'summa_modflow6: WARNING - cannot write head restart file '//trim(path)
      return
    end if
    write(fu) 'SUMMF6HD', this%nlay, this%nrow, this%ncol, size(this%mf6_head)
    write(fu) this%mf6_head
    if (this%have_gwe) then
      write(fu) 'SUMMF6TE', size(this%mf6_temp)
      write(fu) this%mf6_temp
    end if
    if (associated(this%uzf_dpst)) then
      n = size(this%uzf_watab); nw = max(1, maxval(this%uzf_nwavst))
      dpst(1:size(this%uzf_dpst)/n, 1:n) => this%uzf_dpst
      thst(1:size(this%uzf_thst)/n, 1:n) => this%uzf_thst
      flst(1:size(this%uzf_flst)/n, 1:n) => this%uzf_flst
      spst(1:size(this%uzf_spst)/n, 1:n) => this%uzf_spst
      write(fu) 'SUMMF6UZ', n, nw
      write(fu) dpst(1:nw,:), thst(1:nw,:), flst(1:nw,:), spst(1:nw,:), this%uzf_watab, this%uzf_watabold, &
                this%uzf_wcnew, this%uzf_held, this%uzf_rate, this%uzf_nwavst, this%uzf_kstep
      if (associated(this%uzf_thtr)) then
        write(fu) 'SUMMF6UT', n
        write(fu) this%uzf_thtr, this%uzf_thts
      end if
    end if
    close(fu)
    write(*,'(a,i0,a)') 'summa_modflow6: wrote ', size(this%mf6_head), ' MODFLOW heads to '//trim(path)
    if (this%have_gwe) write(*,'(a,i0,a)') 'summa_modflow6: wrote ', size(this%mf6_temp), &
      ' GWE temperatures to '//trim(path)
    if (associated(this%uzf_dpst)) write(*,'(a,i0,a)') 'summa_modflow6: wrote the UZF state of ', &
      size(this%uzf_watab), ' cells to '//trim(path)
  end subroutine mf6_head_restart_write

  ! A relative path is taken relative to the process working directory, which while inside the
  ! run directory is remembered in saved_dir.  run_dir = '.' means no directory change happened
  ! at all, so the path is already correct as written.
  function mf6_resolve_path(this, path) result(full)
    class(mf6_coupler_type), intent(in) :: this
    character(len=*),        intent(in) :: path
    character(len=1024) :: full
    if (path(1:1) == '/' .or. len_trim(this%saved_dir) == 0) then
      full = path
    else
      full = trim(this%saved_dir)//'/'//trim(path)
    end if
  end function mf6_resolve_path

  ! ==================================================================================
  ! Warn where an HRU's area disagrees with its effective mapped cell area,
  ! sum_k (a_ik / sum_j a_jk) A_k with a_ik = w_ik A_i, the share the scatter uses.
  ! ==================================================================================
  subroutine mf6_check_hru_area(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: i, k, c, nbad
    real(c_double) :: amap, rel, worst
    real(c_double), allocatable :: wcell(:)
    integer :: iworst

    if (.not. allocated(this%hru_area)) return

    ! total weight on each cell, so a shared cell is apportioned between its owners
        allocate(wcell(this%nrow*this%ncol)); wcell = 0.0_c_double
    do i = 1, this%nHRU
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        wcell(c) = wcell(c) + this%share_area(i, k)
      end do
    end do

    nbad = 0; worst = 0.0_c_double; iworst = 0
    do i = 1, this%nHRU
      ! effective mapped area: sum_k (a_ik / sum_j a_jk) A_k
            amap = 0.0_c_double
      do k = this%map_ptr(i), this%map_ptr(i+1) - 1
        c = this%map_cell(k)
        if (c < 1 .or. c > this%nrow*this%ncol) cycle
        if (wcell(c) <= 0.0_c_double) cycle
        amap = amap + (this%share_area(i, k) / wcell(c)) * this%cell_area(c)
      end do
      if (this%hru_area(i) <= 0.0d0 .or. amap <= 0.0_c_double) cycle
      rel = abs(amap - this%hru_area(i)) / this%hru_area(i)
      if (rel > 0.01_c_double) then
        nbad = nbad + 1
        if (rel > worst) then; worst = rel; iworst = i; end if
        if (nbad <= 5) write(*,'(a,i0,a,g0,a,g0,a,f0.1,a)') &
          'summa_modflow6: WARNING - HRU ', i, ' area ', this%hru_area(i), &
          ' m2 but its mapped MODFLOW cells total ', amap, ' m2 (', 100.0_c_double*rel, '% out)'
      end if
    end do

    if (nbad > 0) then
      write(*,'(a,i0,a,i0,a,f0.1,a,i0,a)') 'summa_modflow6: WARNING - ', nbad, ' of ', this%nHRU, &
        ' HRUs disagree with their mapped cell area by more than 1% (worst ', &
        100.0_c_double*worst, '% at HRU ', iworst, '). Recharge VOLUME is not conserved for those '// &
        'HRUs: the scatter conserves rate, not volume. Supply a map_file with exact intersection '// &
        'weights, or correct HRUarea in attributes.nc.'
    end if
    deallocate(wcell)
  end subroutine mf6_check_hru_area

  ! ==================================================================================
  ! Coupled budget, accumulated per step and reported at finalize (m3):
  !   sent  = sum_i A_HRU,i q_i dt      what SUMMA handed over, gross of the recharge it took back
  !   taken = sum_c A_c R_c dt          what MODFLOW's RCH array and UZF received
  !   back  = sum_i A_HRU,i f_i dt      what came back, per role
  ! The residual sent - taken is the mapping error, separate from the one-step lag error.
  ! ==================================================================================
  subroutine mf6_budget_accumulate(this, dt, drain_hru, bflow_hru, surfdis_hru, gwet_hru, gwet_demand_hru)
    class(mf6_coupler_type), intent(inout) :: this
    double precision,        intent(in)    :: dt
    real,                    intent(in)    :: drain_hru(:)
    real,                    intent(in)    :: bflow_hru(:)
    real, optional,          intent(in)    :: surfdis_hru(:), gwet_hru(:), gwet_demand_hru(:)
    integer :: i, c

    if (.not. this%budget) return

    ! SUMMA side: per-HRU flux over the HRU's own area
    do i = 1, this%nHRU
      this%bud_sent = this%bud_sent + this%hru_area(i) * dble(drain_hru(i)) * dt
      if (this%have_bflow)   this%bud_back(ROLE_BASEFLOW) = &
        this%bud_back(ROLE_BASEFLOW) + this%hru_area(i) * dble(bflow_hru(i)) * dt
      if (present(surfdis_hru) .and. this%have_surfdis) this%bud_back(ROLE_SURFACE_DISCH) = &
        this%bud_back(ROLE_SURFACE_DISCH) + this%hru_area(i) * dble(surfdis_hru(i)) * dt
      if (present(gwet_hru) .and. this%have_gwet) this%bud_back(ROLE_GW_ET) = &
        this%bud_back(ROLE_GW_ET) + this%hru_area(i) * dble(gwet_hru(i)) * dt
      if (present(gwet_demand_hru)) &
        this%bud_etdem = this%bud_etdem + this%hru_area(i) * dble(gwet_demand_hru(i)) * dt
    end do

    ! MODFLOW side: the RCH array as it now stands, over the cells' own areas, and UZF's infiltration
    do c = 1, min(size(this%mf6_rch), this%nrow*this%ncol)
      this%bud_taken = this%bud_taken + this%cell_area(c) * this%mf6_rch(c) * dt
    end do
    if (associated(this%uzf_sinf)) then
      this%bud_uzf   = this%bud_uzf + sum(this%uzf_area * this%uzf_sinf) * dt
      this%bud_taken = this%bud_taken + sum(this%uzf_area * this%uzf_sinf) * dt
    end if
  end subroutine mf6_budget_accumulate

  subroutine mf6_budget_report(this)
    class(mf6_coupler_type), intent(in) :: this
    double precision :: resid, pct, held

    if (.not. this%budget) return

    ! the hold's store plus what the current hold's rate has still to deliver
    held = 0.d0
    if (allocated(this%uzf_held)) held = sum(this%uzf_area * (this%uzf_held + &
      this%uzf_rate * this%bud_dt * (this%uzf_nbatch - this%uzf_kstep)))
    resid = this%bud_sent + this%bud_held0 - this%bud_taken - held
    pct   = 0.d0
    if (abs(this%bud_sent) > 0.d0) pct = 100.d0 * resid / this%bud_sent

    write(*,'(a)')        'summa_modflow6: coupled water budget over the run (m3)'
    write(*,'(a,g0)')     '  SUMMA drainage sent      : ', this%bud_sent
    write(*,'(a,g0)')     '  MODFLOW recharge received: ', this%bud_taken
    if (associated(this%uzf_sinf)) then
      write(*,'(a,g0)')   '    of which into UZF      : ', this%bud_uzf
      if (this%bud_held0 > 0.d0) write(*,'(a,g0)') '  held for UZF at restart   : ', this%bud_held0
      write(*,'(a,g0)')   '  held for UZF, undelivered: ', held
      write(*,'(a,g0)')   '  UZF rejected, returned   : ', this%bud_rej
    end if
    if (this%have_base) write(*,'(a,g0)') '  base exchange into MODFLOW, returned from the column: ', this%bud_base
    write(*,'(a,g0,a,f0.3,a)') '  mapping residual         : ', resid, '  (', pct, '% of sent)'
    if (this%have_bflow)   write(*,'(a,g0)') '  returned as baseflow     : ', this%bud_back(ROLE_BASEFLOW)
    if (this%have_surfdis) write(*,'(a,g0)') '  returned at land surface : ', this%bud_back(ROLE_SURFACE_DISCH)
    if (this%have_gwet)    write(*,'(a,g0)') '  taken as groundwater ET  : ', this%bud_back(ROLE_GW_ET)
    if (this%have_evt)     write(*,'(a,g0)') '  ET demand sent           : ', this%bud_etdem
    if (this%have_esl) then
      write(*,'(a,g0)') '  soil-base conduction sent (J)    : ', this%bud_heat_sent
      write(*,'(a,g0)') '  GWE ESL loading received (J)     : ', this%bud_heat_taken
    end if
    if (abs(pct) > 1.d0) write(*,'(a)') '  NOTE: a non-zero mapping residual is the HRU/cell area mismatch, '// &
      'not the coupling lag; see the HRU area warnings at start-up.'

    ! the drain caps the water table; water the aquifer cannot hold should leave through the soil column
    if (this%have_surfdis .and. this%bud_sent > 1.d-3*sum(this%hru_area)) then
      if (abs(this%bud_back(ROLE_SURFACE_DISCH)) > 0.1d0*this%bud_sent) &
        write(*,'(a,f0.1,a)') '  WARNING: land-surface seepage is ', &
          100.d0*abs(this%bud_back(ROLE_SURFACE_DISCH)/this%bud_sent), &
          '% of the recharge sent. Low-relief basins can exceed 10% legitimately; otherwise the drain is '// &
          'a head cap, not a transport path: check that the aquifer can accept its recharge '// &
          '(conductivity, outlet capacity, STRT) rather than pinning the water table at land surface.'
    else if (this%have_surfdis .and. abs(this%bud_back(ROLE_SURFACE_DISCH)) > 0.d0) then
      ! under 1 mm of net recharge over the HRUs there is nothing to compare against: the seepage is the aquifer's own
      write(*,'(a)') '  NOTE: net recharge is upward or under 1 mm, so the land-surface seepage is the aquifer''s '// &
        'own discharge, not recharge passed through.'
    end if
  end subroutine mf6_budget_report

  real(c_double) function cell_spacing(centres, idx, ncell) result(d)
    real(c_double), intent(in) :: centres(:)
    integer,        intent(in) :: idx, ncell
    if (ncell == 1) then
      d = 1.0_c_double
    else if (idx == 1) then
      d = abs(centres(2) - centres(1))
    else if (idx == ncell) then
      d = abs(centres(ncell) - centres(ncell-1))
    else
      d = 0.5_c_double * abs(centres(idx+1) - centres(idx-1))
    end if
  end function cell_spacing

  ! Assign every active MODFLOW cell to its nearest SUMMA HRU centre, so every active cell has
  ! exactly one owner without needing a per-HRU cell count ahead of time.
  subroutine mf6_build_nearest_cell_map(this)
    class(mf6_coupler_type), intent(inout) :: this
    integer :: i, j, c, ih, nMapped
    integer, allocatable :: cell_count(:), fill(:)

    if (this%nHRU > 1 .and. .not. this%use_utm .and. &
        all(abs(this%hru_x) <= 180.0_c_double) .and. all(abs(this%hru_y) <= 90.0_c_double)) &
      write(*,'(a)') 'summa_modflow6: WARNING - nearest-cell auto-map with nHRU>1 and HRU '// &
        'coordinates that look like lon/lat: the MODFLOW grid is usually projected (metres), '// &
        'so this default cell assignment is unlikely to be meaningful. Set mf6_epsg (WGS84 UTM) '// &
        'or supply map_file instead.'

    allocate(cell_count(this%nHRU)); cell_count = 0
    nMapped = 0
    do i = 1, this%nrow
      do j = 1, this%ncol
        c = (i-1)*this%ncol + j
        if (this%to_reduced(c) <= 0) cycle   ! skip inactive cells (no HRU should collect from them)
        ih = this%nearest_hru(i, j)
        cell_count(ih) = cell_count(ih) + 1
        nMapped = nMapped + 1
      end do
    end do

    allocate(this%map_ptr(this%nHRU+1))
    this%map_ptr(1) = 1
    do ih = 1, this%nHRU
      this%map_ptr(ih+1) = this%map_ptr(ih) + cell_count(ih)
    end do
    allocate(this%map_cell(nMapped), this%map_wgt(nMapped))
    allocate(fill(this%nHRU)); fill = this%map_ptr(1:this%nHRU)

    do i = 1, this%nrow
      do j = 1, this%ncol
        c = (i-1)*this%ncol + j
        if (this%to_reduced(c) <= 0) cycle
        ih = this%nearest_hru(i, j)
        this%map_cell(fill(ih)) = c
        this%map_wgt(fill(ih))  = 1.0
        fill(ih) = fill(ih) + 1
      end do
    end do
  end subroutine mf6_build_nearest_cell_map

  ! Nearest SUMMA HRU centre to MODFLOW row i, col j (grid-local frame).  Trivially
  ! HRU 1 when there is only one HRU, so no coordinate comparison (and hence no CRS
  ! agreement) is needed in the common single-lumped-HRU case.  For nHRU>1, hru_x/
  ! hru_y (assumed WGS84 lon/lat) are reprojected to the grid's UTM zone first when
  ! mf6_epsg identifies one (use_utm); otherwise they are compared as-is.
  integer function mf6_nearest_hru(this, i, j) result(ibest)
    class(mf6_coupler_type), intent(in) :: this
    integer,                 intent(in) :: i, j
    integer :: ih
    real(c_double) :: wx, wy, gx, gy, ca, sa, lx, ly, dbest, dist
    if (this%nHRU == 1) then
      ibest = 1; return
    end if
    ca = cos(-real(this%angrot, c_double) * acos(-1.0_c_double) / 180.0_c_double)
    sa = sin(-real(this%angrot, c_double) * acos(-1.0_c_double) / 180.0_c_double)
    dbest = huge(dbest)
    ibest = 1
    do ih = 1, this%nHRU
      if (this%use_utm) then
        call lonlat_to_utm(this%hru_x(ih), this%hru_y(ih), this%utm_zone, this%utm_north, wx, wy)
      else
        wx = real(this%hru_x(ih), c_double); wy = real(this%hru_y(ih), c_double)
      end if
      ! world -> grid-local frame (translate by origin, rotate by -angrot)
      gx = wx - real(this%xorigin, c_double)
      gy = wy - real(this%yorigin, c_double)
      lx = ca*gx - sa*gy
      ly = sa*gx + ca*gy
      dist = (lx - this%cellx(j))**2 + (ly - this%celly(i))**2
      if (dist < dbest) then
        dbest = dist
        ibest = ih
      end if
    end do
  end function mf6_nearest_hru

  ! EPSG -> (UTM zone, hemisphere) for the WGS84 UTM series (32601-32660 N, 32701-32760 S).
  ! Returns .false. (zone/north undefined) for any other EPSG code.
  logical function utm_zone_from_epsg(epsg, zone, north) result(ok)
    integer, intent(in)  :: epsg
    integer, intent(out) :: zone
    logical, intent(out) :: north
    ok = .true.
    if (epsg >= 32601 .and. epsg <= 32660) then
      zone = epsg - 32600; north = .true.
    else if (epsg >= 32701 .and. epsg <= 32760) then
      zone = epsg - 32700; north = .false.
    else
      zone = 0; north = .true.; ok = .false.
    end if
  end function utm_zone_from_epsg

  ! WGS84 lon/lat (degrees) -> UTM easting/northing (m): the standard closed-form
  ! forward transverse-Mercator series (Snyder/USGS), accurate to well under a
  ! metre within a UTM zone - ample for nearest-cell matching.
  subroutine lonlat_to_utm(lon_deg, lat_deg, zone, north, easting, northing)
    double precision, intent(in) :: lon_deg, lat_deg
    integer,          intent(in) :: zone
    logical,          intent(in) :: north
    real(c_double),   intent(out) :: easting, northing
    real(c_double), parameter :: a  = 6378137.0_c_double              ! WGS84 semi-major axis (m)
    real(c_double), parameter :: f  = 1.0_c_double/298.257223563_c_double
    real(c_double), parameter :: k0 = 0.9996_c_double                 ! UTM scale factor
    real(c_double) :: pi, e2, ep2, lon0, phi, lam, rn, t, cc, am, m

    pi   = acos(-1.0_c_double)
    e2   = f*(2.0_c_double - f)
    ep2  = e2/(1.0_c_double - e2)
    lon0 = (real(zone, c_double) - 1.0_c_double)*6.0_c_double - 180.0_c_double + 3.0_c_double

    phi = real(lat_deg, c_double)*pi/180.0_c_double
    lam = (real(lon_deg, c_double) - lon0)*pi/180.0_c_double

    rn = a/sqrt(1.0_c_double - e2*sin(phi)**2)
    t  = tan(phi)**2
    cc = ep2*cos(phi)**2
    am = lam*cos(phi)

    m = a*( (1.0_c_double - e2/4.0_c_double - 3.0_c_double*e2**2/64.0_c_double - 5.0_c_double*e2**3/256.0_c_double)*phi &
           - (3.0_c_double*e2/8.0_c_double + 3.0_c_double*e2**2/32.0_c_double + 45.0_c_double*e2**3/1024.0_c_double)*sin(2.0_c_double*phi) &
           + (15.0_c_double*e2**2/256.0_c_double + 45.0_c_double*e2**3/1024.0_c_double)*sin(4.0_c_double*phi) &
           - (35.0_c_double*e2**3/3072.0_c_double)*sin(6.0_c_double*phi) )

    easting = k0*rn*( am + (1.0_c_double-t+cc)*am**3/6.0_c_double &
            + (5.0_c_double-18.0_c_double*t+t**2+72.0_c_double*cc-58.0_c_double*ep2)*am**5/120.0_c_double ) &
            + 500000.0_c_double
    northing = k0*( m + rn*tan(phi)*( am**2/2.0_c_double &
             + (5.0_c_double-t+9.0_c_double*cc+4.0_c_double*cc**2)*am**4/24.0_c_double &
             + (61.0_c_double-58.0_c_double*t+t**2+600.0_c_double*cc-330.0_c_double*ep2)*am**6/720.0_c_double ) )
    if (.not. north) northing = northing + 10000000.0_c_double
  end subroutine lonlat_to_utm

  ! Weight-file format: one  "iHRU  cell  weight"  triple per line (whitespace
  ! separated); blank lines and lines beginning with "#" are ignored.  A given HRU
  ! may span any number of lines.  cell is the row-major horizontal index
  ! (irow-1)*ncol + icol.  Weights are normalised per HRU, so they need only be
  ! relative (e.g. put 1.0 on every line to spread an HRU evenly over its cells).
  subroutine mf6_read_map_file(this, err, message)
    class(mf6_coupler_type), intent(inout) :: this
    integer,                 intent(out)   :: err
    character(len=*),        intent(out)   :: message
    integer :: fu, rc, i, ih, cel
    integer, allocatable :: cell_count(:), fill(:)
    real    :: wgt
    real(c_double) :: wsum
    character(len=256) :: line

    err = 0; message = ''

    open(action='read', file=trim(this%map_file), iostat=rc, newunit=fu)
    if (rc /= 0) then
      message = 'cannot open map_file '//trim(this%map_file); err = 20; return
    end if

    allocate(cell_count(this%nHRU)); cell_count = 0

    ! first pass: count triples per HRU
    do
      read(fu,'(a)',iostat=rc) line
      if (rc /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      read(line,*,iostat=rc) ih, cel, wgt
      if (rc /= 0) then
        close(fu)
        message = 'bad line in map_file: '//trim(line); err = 20; return
      end if
      if (ih < 1 .or. ih > this%nHRU) cycle
      cell_count(ih) = cell_count(ih) + 1
    end do
    rewind(fu)

    allocate(this%map_ptr(this%nHRU+1))
    this%map_ptr(1) = 1
    do i = 1, this%nHRU
      this%map_ptr(i+1) = this%map_ptr(i) + cell_count(i)
    end do
    allocate(this%map_cell(this%map_ptr(this%nHRU+1)-1), this%map_wgt(this%map_ptr(this%nHRU+1)-1))
    allocate(fill(this%nHRU)); fill = this%map_ptr(1:this%nHRU)

    ! second pass: fill
    do
      read(fu,'(a)',iostat=rc) line
      if (rc /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#') cycle
      read(line,*,iostat=rc) ih, cel, wgt
      if (rc /= 0 .or. ih < 1 .or. ih > this%nHRU) cycle
      this%map_cell(fill(ih)) = cel
      this%map_wgt(fill(ih))  = wgt
      fill(ih) = fill(ih) + 1
    end do
    close(fu)

    ! normalise weights per HRU (they are used as relative weights)
    do i = 1, this%nHRU
      wsum = sum(real(this%map_wgt(this%map_ptr(i):this%map_ptr(i+1)-1), c_double))
      if (wsum > 0.0_c_double) &
        this%map_wgt(this%map_ptr(i):this%map_ptr(i+1)-1) = &
          real(real(this%map_wgt(this%map_ptr(i):this%map_ptr(i+1)-1), c_double) / wsum)
    end do
  end subroutine mf6_read_map_file

  ! ==================================================================================
  ! small helpers
  ! ==================================================================================
  subroutine mf6_ptr_double(addr, fptr, n, err, message)
    character(len=*), intent(in) :: addr
    real(c_double), pointer, intent(out) :: fptr(:)
    integer, intent(in) :: n                     ! expected element count
    integer, intent(inout) :: err
    character(len=*), intent(inout) :: message
    type(c_ptr) :: cptr
    integer :: s
    if (err /= 0) return
    s = mf6_get_value_ptr_double(cstr(addr), cptr)
    if (s /= BMI_OK .or. .not. c_associated(cptr)) then
      message = 'MODFLOW variable not found: '//trim(addr); err = 20; return
    end if
    call c_f_pointer(cptr, fptr, [n])
  end subroutine mf6_ptr_double

  subroutine mf6_ptr_scalar(addr, fptr, err, message)
    character(len=*), intent(in) :: addr
    real(c_double), pointer, intent(out) :: fptr
    integer, intent(inout) :: err
    character(len=*), intent(inout) :: message
    type(c_ptr) :: cptr
    integer :: s
    if (err /= 0) return
    s = mf6_get_value_ptr_double(cstr(addr), cptr)
    if (s /= BMI_OK .or. .not. c_associated(cptr)) then
      message = 'MODFLOW scalar not found: '//trim(addr); err = 20; return
    end if
    call c_f_pointer(cptr, fptr)
  end subroutine mf6_ptr_scalar

  subroutine mf6_ptr_int_arr(addr, fptr, n, err, message)
    character(len=*), intent(in) :: addr
    integer(c_int), pointer, intent(out) :: fptr(:)
    integer, intent(in) :: n
    integer, intent(inout) :: err
    character(len=*), intent(inout) :: message
    type(c_ptr) :: cptr
    integer :: s
    if (err /= 0) return
    s = mf6_get_value_ptr_int(cstr(addr), cptr)
    if (s /= BMI_OK .or. .not. c_associated(cptr)) then
      message = 'MODFLOW variable not found: '//trim(addr); err = 20; return
    end if
    call c_f_pointer(cptr, fptr, [n])
  end subroutine mf6_ptr_int_arr

  ! Soft variants of mf6_ptr_double / mf6_ptr_int_arr: return .false. instead of
  ! failing when the MODFLOW variable is absent (used for optional feedback vars).
  ! The pointer is sized from the variable's own nbytes/itemsize.
  logical function mf6_try_ptr_double(addr, fptr) result(ok)
    character(len=*), intent(in) :: addr
    real(c_double), pointer, intent(out) :: fptr(:)
    type(c_ptr) :: cptr
    integer(c_int) :: nbytes, isize
    ok = .false.
    if (mf6_get_value_ptr_double(cstr(addr), cptr) /= BMI_OK) return
    if (.not. c_associated(cptr)) return
    if (mf6_get_var_nbytes(cstr(addr), nbytes) /= BMI_OK) return
    if (mf6_get_var_itemsize(cstr(addr), isize) /= BMI_OK .or. isize <= 0) return
    call c_f_pointer(cptr, fptr, [nbytes/isize])
    ok = .true.
  end function mf6_try_ptr_double

  logical function mf6_try_ptr_int(addr, fptr) result(ok)
    character(len=*), intent(in) :: addr
    integer(c_int), pointer, intent(out) :: fptr(:)
    type(c_ptr) :: cptr
    integer(c_int) :: nbytes, isize
    ok = .false.
    if (mf6_get_value_ptr_int(cstr(addr), cptr) /= BMI_OK) return
    if (.not. c_associated(cptr)) return
    if (mf6_get_var_nbytes(cstr(addr), nbytes) /= BMI_OK) return
    if (mf6_get_var_itemsize(cstr(addr), isize) /= BMI_OK .or. isize <= 0) return
    call c_f_pointer(cptr, fptr, [nbytes/isize])
    ok = .true.
  end function mf6_try_ptr_int

  ! number of elements of a MODFLOW variable = nbytes / itemsize
  integer function mf6_var_count(addr, err, message) result(n)
    character(len=*), intent(in) :: addr
    integer, intent(inout) :: err
    character(len=*), intent(inout) :: message
    integer(c_int) :: nbytes, isize
    integer :: s
    n = 0
    if (err /= 0) return
    s = mf6_get_var_nbytes(cstr(addr), nbytes)
    if (s /= BMI_OK) then
      message = 'MODFLOW variable not found: '//trim(addr); err = 20; return
    end if
    s = mf6_get_var_itemsize(cstr(addr), isize)
    if (s /= BMI_OK .or. isize <= 0) then
      message = 'bad itemsize for MODFLOW variable: '//trim(addr); err = 20; return
    end if
    n = nbytes / isize
  end function mf6_var_count

  ! Convert a Fortran string to a null-terminated C character array.
  function cstr(f) result(c)
    character(len=*), intent(in) :: f
    character(kind=c_char), allocatable :: c(:)
    integer :: i
    allocate(c(len_trim(f)+1))
    do i = 1, len_trim(f)
      c(i) = f(i:i)
    end do
    c(len_trim(f)+1) = c_null_char
  end function cstr

  subroutine to_upper(s)
    character(len=*), intent(inout) :: s
    integer :: i, k
    do i = 1, len_trim(s)
      k = iachar(s(i:i))
      if (k >= iachar('a') .and. k <= iachar('z')) s(i:i) = achar(k - 32)
    end do
  end subroutine to_upper

  subroutine to_lower(s)
    character(len=*), intent(inout) :: s
    integer :: i, k
    do i = 1, len_trim(s)
      k = iachar(s(i:i))
      if (k >= iachar('A') .and. k <= iachar('Z')) s(i:i) = achar(k + 32)
    end do
  end subroutine to_lower

  ! Boundary-package role name -> role code; 0 if the name is not one we know.
  integer function role_code(name) result(ir)
    character(len=*), intent(in) :: name
    integer :: i
    ir = 0
    do i = 1, size(ROLE_NAME)
      if (trim(name) == trim(ROLE_NAME(i))) then; ir = i; return; end if
    end do
  end function role_code

end module mf6_coupling

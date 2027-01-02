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

module run_oneGRU_module

! numerical recipes data types
USE nr_type

! physical constants
USE multiconst,only: iden_water         ! intrinsic density of water (kg m-3)
USE multiconst,only: Cp_water           ! specific heat of liquid water (J kg-1 K-1)
USE multiconst,only: Tfreeze            ! freezing point of pure water (K)
USE multiconst,only: iden_ice           ! intrinsic density of ice (kg m-3)
USE multiconst,only: LH_fus             ! latent heat of fusion (J kg-1)

! constants
USE globalData,only: yes,no             ! .true. and .false.
USE globalData,only: data_step          ! length of data step (s)
USE globalData,only: printCascadeNotes  ! flag to print the notes on HRUs draining out of a GRU

! define data types
USE data_types,only:&
                    ! GRU-to-HRU mapping
                    gru2hru_map,       & ! HRU info
                    ! no spatial dimension
                    var_i,             & ! x%var(:)            (i4b)
                    var_d,             & ! x%var(:)            (rkind)
                    var_ilength,       & ! x%var(:)%dat        (i4b)
                    var_dlength,       & ! x%var(:)%dat        (rkind)
                    ! no variable dimension
                    hru_i,             & ! x%hru(:)            (i4b)
                    hru_dom_d,         & ! x%hru(:)%dom(:)     (rkind)
                    ! hru dimension
                    hru_int,           & ! x%hru(:)%var(:)     (i4b)
                    hru_int8,          & ! x%hru(:)%var(:)     (i8b)
                    hru_double,        & ! x%hru(:)%var(:)     (rkind)
                    hru_intVec,        & ! x%hru(:)%var(:)%dat (i4b)
                    !hru+dom dimension
                    hru_dom_intVec,    & ! x%hru(:)%dom(:)%var(:)%dat (i4b)
                    hru_dom_double,    & ! x%hru(:)%dom(:)%var(:)     (rkind)
                    hru_dom_doubleVec, & ! x%hru(:)%dom(:)%var(:)%dat (rkind)
                    ! hru+dom+z dimension
                    hru_dom_z_vLookup, & ! x%hru(:)%z(:)%var(:)%lookup(:)
                    ! grid dimension
                    grid_double          ! x%grid(:)%var(:)%dat2(:,:) (dp)


! provide access to the named variables that describe elements of parameter structures
USE var_lookup,only:iLookTYPE          ! look-up values for classification of veg, soils etc.
USE var_lookup,only:iLookID            ! look-up values for hru and gru IDs
USE var_lookup,only:iLookATTR          ! look-up values for local attributes
USE var_lookup,only:iLookFLUX          ! look-up values for local column model fluxes
USE var_lookup,only:iLookDIAG          ! look-up values model diagnostic variables
USE var_lookup,only:iLookBPAR          ! look-up values for basin-average model parameters
USE var_lookup,only:iLookBVAR          ! look-up values for basin-average model variables
USE var_lookup,only:iLookTIME          ! look-up values for model time data
USE var_lookup,only:iLookPROG          ! look-up values for model prognostic (state) variables
USE var_lookup,only:iLookINDEX         ! look-up values for model index variables
USE var_lookup,only:iLookPARAM         ! look-up values for model parameters

! provide access to model decisions
USE globalData,only:model_decisions    ! model decision structure
USE var_lookup,only:iLookDECISIONS     ! look-up values for model decisions

! access missing values
USE globalData,only:realMissing        ! missing real number

! access domain types
USE globalData,only:upland             ! horizontal domain type for upland areas
USE globalData,only:glacCln1           ! first horizontal domain type for glacier clean areas
USE globalData,only:glacCln2           ! second horizontal domain type for glacier clean areas
USE globalData,only:glacDbr            ! horizontal domain type for glacier debris areas
USE globalData,only:wetland            ! horizontal domain type for wetland areas
USE globalData,only:mfAquiferBaseflow  ! MODFLOW 6 coupler: per-HRU aquifer baseflow (m s-1), indexed by hru_ix
USE globalData,only:mfSurfaceDischarge ! MODFLOW 6 coupler: per-HRU groundwater discharge at land surface (m s-1), indexed by hru_ix
USE globalData,only:mfAquiferTranspire ! MODFLOW 6 coupler: per-HRU groundwater ET actually taken by MODFLOW (m s-1), indexed by hru_ix
USE globalData,only:stream             ! horizontal domain type for stream reaches

! look-up values for the choice of groundwater parameterization
USE mDecisions_module,only:       &
 qbaseTopmodel,                   & ! TOPMODEL-ish baseflow parameterization
 modflowCpl,                      & ! MODFLOW coupled groundwater parameterization
 modLatflow,                      & ! as modflowCpl, plus lateral flow in the soil above
 bigBucket,                       & ! a big bucket (lumped aquifer model)
 noExplicit                         ! no explicit groundwater parameterization

! look-up values for the choice of method for the spatial representation of groundwater
USE mDecisions_module,only:       &
 localColumn,                     & ! separate groundwater representation in each local soil column
 singleBasin                        ! single groundwater store over the entire basin

! look-up values for the deep thermal state below the hydrologically active soil column
USE mDecisions_module,only:       &
 aquiferTempState                   ! a well-mixed temperature carried by the big-bucket aquifer store

 implicit none
private
public::run_oneGRU

contains

! ************************************************************************************************
! public subroutine run_oneGRU: simulation for a single GRU
! ************************************************************************************************
subroutine run_oneGRU(&
                      ! model control
                      gruInfo,            & ! intent(inout): HRU information for given GRU (# HRUs, #layers)
                      ixComputeVegFlux,   & ! intent(inout): flag to indicate if we are computing fluxes over vegetation (false=no, true=yes)
                      ! data structures (input)
                      timeVec,            & ! intent(in):    model time data
                      typeHRU,            & ! intent(in):    local classification of soil veg etc. for each HRU
                      idHRU,              & ! intent(in):    local values of hru and gru IDs
                      attrHRU,            & ! intent(in):    local attributes for each HRU
                      lookupHRU,          & ! intent(in):    local lookup tables for each HRU
                      ! data structures (input-output)
                      mparHRU,            & ! intent(in):    local model parameters
                      bparData,           & ! intent(in):    basin model parameters
                      indxHRU,            & ! intent(inout): model indices
                      forcHRU,            & ! intent(inout): model forcing data
                      progHRU,            & ! intent(inout): prognostic variables for a local HRU
                      diagHRU,            & ! intent(inout): diagnostic variables for a local HRU
                      fluxHRU,            & ! intent(inout): model fluxes for a local HRU
                      bvarData,           & ! intent(inout): basin-average variables
                      gridData,           & ! intent(inout): basin glacier grids, may be null
                      ! error control
                      elapsedUpdateArea,  & ! intent(inout): elapsed time for updating glacier and wetland area for all GRUs (s)
                      err,message)          ! intent(out):   error control
  ! ----- define downstream subroutines -----------------------------------------------------------------------------------
  USE run_oneHRU_module,only:run_oneHRU                       ! module to run for one HRU
  USE qTimeDelay_module,only:qGlacier                         ! route water through glacier (time lapse)
  USE qTimeDelay_module,only:qOverland                        ! route water through an "unresolved" river network
  USE glacAreaChange_module,only:time_updateGlacArea          ! check if glacier area needs to be updated
  USE glacAreaChange_module,only:glacAreaChange               ! change glacier area with ice flow model
  USE glacAreaChange_module,only:updateGlacDomain             ! change glacier domain area, elevation, layering
  USE glacAreaChange_module,only:startGlacDomain              ! start a glacier domain that has just gained area
  USE glacAreaChange_module,only:soilLayerEnthalpy            ! enthalpy of a soil layer from its state
  USE glacAreaChange_module,only:soilLayerFromEnthalpy        ! state of a soil layer from its water and enthalpy
  USE var_derive_module,only:calcHeight                       ! layer heights from layer depths
  USE convertEnthalpyTemp_module,only:T2enthTemp_snLaGl       ! temperature component of enthalpy, snow
  USE wetlandArea_module,only:wetlandFullArea                 ! area of a wetland filled to its outlet
  USE wetlandArea_module,only:wetlandUpdateArea               ! set the area of a wetland from the water it holds
  USE wetlandArea_module,only:reachOpenFraction               ! part of a reach the glacier has left
  USE wetlandArea_module,only:wetlandInfill                   ! full area and depth of a wetland whose basin holds sediment
  USE wetlandArea_module,only:terminusElev                    ! surface elevation of the lowest glacier ice
  USE mDecisions_module,only:enthalpyForm                     ! enthalpy with soil temperature-enthalpy lookup tables
  USE time_utils_module,only:elapsedSec                       ! calculate the elapsed time
  ! ----- define dummy variables ------------------------------------------------------------------------------------------
  implicit none
  ! model control
  type(gru2hru_map)       , intent(inout) :: gruInfo              ! HRU information for given GRU (# HRUs, #layers)
  type(hru_i)             , intent(inout) :: ixComputeVegFlux     ! flag to indicate if we are computing fluxes over vegetation (false=no, true=yes)
  ! data structures (input)
  type(var_i)             , intent(in)    :: timeVec              ! x%var(:)                               -- model time data
  type(hru_int)           , intent(in)    :: typeHRU              ! x%hru(:)%var(:)                        -- local classification of soil veg etc. for each HRU
  type(hru_int8)          , intent(in)    :: idHRU                ! x%hru(:)%var(:)                        -- local values of hru and gru IDs
  type(hru_double)        , intent(in)    :: attrHRU              ! x%hru(:)%var(:)                        -- local attributes for each HRU
  type(hru_dom_z_vLookup) , intent(in)    :: lookupHRU            ! x%hru(:)%dom(:)%z(:)%var(:)%lookup(:) -- lookup values for each HRU
  ! data structures (input-output)
  type(hru_dom_doubleVec) , intent(in)    :: mparHRU              ! x%hru(:)%dom(:)%var(:)%dat   -- local (HRU) model parameters
  type(var_d)             , intent(in)    :: bparData             ! x%var                        -- basin-average parameters
  type(hru_dom_intVec)    , intent(inout) :: indxHRU              ! x%hru(:)%dom(:)%var(:)%dat   -- model indices
  type(hru_double)        , intent(inout) :: forcHRU              ! x%hru(:)%dom(:)%var(:)       -- model forcing data
  type(hru_dom_doubleVec) , intent(inout) :: progHRU              ! x%hru(:)%dom(:)%var(:)%dat   -- model prognostic (state) variables
  type(hru_dom_doubleVec) , intent(inout) :: diagHRU              ! x%hru(:)%dom(:)%var(:)%dat   -- model diagnostic variables
  type(hru_dom_doubleVec) , intent(inout) :: fluxHRU              ! x%hru(:)%dom(:)%var(:)%dat   -- model fluxes
  type(var_dlength)       , intent(inout) :: bvarData             ! x%var(:)%dat                 -- basin-average variables
  type(grid_double)       , intent(inout) :: gridData             ! x%grid(:)%var(:)%dat2(:,:)   -- basin grids, currently used for glaciers only
  ! error control
  real(rkind)             , intent(inout) :: elapsedUpdateArea    ! time for updating glacier and wetland area for all GRUs (s)
  integer(i4b)            , intent(out)   :: err                  ! error code
  character(*)            , intent(out)   :: message              ! error message
  ! ----- define local variables ------------------------------------------------------------------------------------------
  character(len=512)                  :: cmessage                       ! error message
  integer(i4b)                        :: iHRU,jHRU,kHRU                 ! HRU indices
  integer(i4b)                        :: iDOM                           ! domain index
  integer(i4b)                        :: iUpland                        ! index of the upland domain in an HRU
  integer(i4b)                        :: iSeq                           ! position in the cascade processing order
  integer(i4b)                        :: nOrder                         ! number of HRUs placed in the processing order
  integer(i4b), allocatable           :: downIdx(:)                     ! index of the downslope HRU (0 = GRU outlet)
  integer(i4b), allocatable           :: inDegree(:)                    ! number of HRUs draining into a given HRU
  integer(i4b), allocatable           :: hruOrder(:)                    ! HRU indices in cascade order, upslope before downslope
  integer(i4b)                        :: nDangling                      ! HRUs whose downHRUindex names no HRU in this GRU
  integer(i4b)                        :: nInverted                      ! HRUs draining to a higher HRU
  integer(i4b)                        :: nOutlet                        ! HRUs with downHRUindex = 0
  integer(i4b)                        :: ixDangling                     ! first dangling HRU, for the message
  integer(i4b)                        :: ixInverted                     ! first inverted HRU, for the message
  logical(lgt)                        :: found                          ! the downslope HRU was found in this GRU
  logical(lgt)                        :: runHRU                         ! flag to run the HRU (it has area)
  logical(lgt)                        :: computeVegFluxFlag             ! flag to indicate if we are computing fluxes over vegetation (.false. means veg is buried with snow)
  real(rkind)                         :: fracDOM                        ! fractional area of a given HRU domain in GRU (-)
  real(rkind)                         :: fracDown                       ! fraction of the lateral soil outflow passed to the downslope HRU (-)
  real(rkind)                         :: ablMelt                        ! melt from the ablation part of a glacier domain (m s-1)
  real(rkind)                         :: glacIceMelt                    ! glacier ice reservoir melt (m s-1)
  real(rkind)                         :: glacSnowMelt                   ! glacier snow reservoir melt (m s-1)
  real(rkind)                         :: glacFirnMelt                   ! glacier firn reservoir melt (m s-1)
  ! stream temperature
  integer(i4b)                        :: ixStreamHRU                    ! index of the HRU holding the stream domain (0 = none)
  integer(i4b)                        :: ixWetHRU,ixWetDOM              ! HRU and domain of the wetland that takes the glacier runoff (0 = none)
  integer(i4b)                        :: nChain                         ! number of open wetlands in series
  real(rkind)                         :: lakeElev                       ! highest wetland surface, which the glacier's water cannot leave the ice below (m)
  integer(i4b), allocatable           :: chainHRU(:),chainDOM(:)        ! HRU and domain of each, in the order the water passes
  integer(i4b)                        :: iChain                         ! index in the series
  real(rkind)                         :: basinNrgFlux                   ! instantaneous energy flux carried by the runoff handed to the channel (W m-2)
  real(rkind)                         :: routedNrgFlux                  ! routed energy flux carried by the runoff (W m-2)
  real(rkind)                         :: notUsedNrgFlux                 ! instantaneous energy flux returned by the routing (W m-2)
  real(rkind)                         :: tempTop                        ! temperature of the water leaving the surface of a domain (K)
  real(rkind)                         :: rainIn, dripIn, sfcIn          ! throughfall rain, canopy drip, and all water reaching the surface (kg m-2 s-1)
  real(rkind)                         :: tempBot                        ! temperature of the water draining from the bottom of a domain (K)
  real(rkind)                         :: tempGW                         ! temperature of the groundwater reaching the channel (K)
  real(rkind)                         :: seepRun                        ! MODFLOW's land-surface seepage that runs off (m s-1)
  logical(lgt)                        :: seepToSoil                     ! MODFLOW's land-surface seepage enters the top soil layer
  ! glacier area update
  logical(lgt)                        :: updateGlacArea                 ! flag to update glacier area this time step
  logical(lgt)                        :: updateLakeArea                 ! flag to update wetland area this time step
  real(rkind)                         :: repay, repayNrg                ! water (m) and heat (J m-2) of the debt repaid this step
  real(rkind),allocatable             :: aOld(:,:)                      ! area of each domain before the area update (m2)
  real(rkind),allocatable             :: swe0(:,:),snowH0(:,:),snowD0(:,:) ! SWE (kg m-2), snow enthalpy (J m-2) and snow depth (m) before
  real(rkind),allocatable             :: canL0(:,:),canI0(:,:),aq0(:,:),aqH0(:,:) ! canopy liquid and ice (kg m-2), aquifer storage (m) and its heat above freezing (J m-2) before
  real(rkind),allocatable             :: soilW0(:,:,:),soilH0(:,:,:)    ! soil total water (-) and enthalpy (J m-3) of each layer before
  real(rkind)                         :: areaW(2),areaH(2)              ! water (m3) and heat (J) of the GRU's land stores before and after
  logical(lgt)                        :: wetChanged                     ! flag that a wetland changed its area
  logical(lgt)                        :: wetOpen                        ! flag that a wetland with area takes the glacier runoff
  real(rkind)                         :: availArea                      ! HRU area a wetland can take (m2)
  real(rkind)                         :: wetInflow                      ! water flowing into a wetland (m3 s-1)
  real(rkind)                         :: wetOutflow                     ! outflow of a wetland that reaches the channel (m3 s-1)
  logical(lgt)                        :: checkedUpdateTime              ! flag that the glacier update time has been checked for this GRU
  logical(lgt)                        :: hasGlacier                     ! flag that the current HRU has a glacier domain
  real(rkind)                         :: sec_since_last_update          ! seconds since last glacier area update
  integer(i4b)                        :: nglacDOM,iglacDOM              ! number of glacier domains in the GRU, and index
  integer(i4b)                        :: nglacHRU,iglacHRU              ! number of HRUs with a glacier domain in the GRU, and index
  integer(i4b), allocatable           :: nclean(:)                      ! number of clean glacier domains in each glacier HRU
  integer(i4b), allocatable           :: ndebris(:)                     ! number of debris glacier domains in each glacier HRU
  integer(i8b), allocatable           :: glac_hru(:)                    ! HRU index of each glacier domain
  real(rkind), allocatable            :: glac_area(:)                   ! area of each glacier domain (m2)
  real(rkind), allocatable            :: glac_elev(:)                   ! elevation of each glacier domain (m)
  real(rkind), allocatable            :: glac_tan_slope(:)              ! tan local ground surface slope of each glacier domain (m/m)
  real(rkind), allocatable            :: glac_aspect(:)                 ! azimuth in degrees East of North of each glacier domain (degrees)
  real(rkind), allocatable            :: glac_net_slope(:)              ! tan slope of the mean surface gradient of each glacier domain (m/m)
  real(rkind), allocatable            :: glac_contourLength(:)          ! length of contour at downslope edge of each glacier domain (m)
  real(rkind), allocatable            :: glac_debris_thick(:)           ! debris thickness of each glacier domain (m)
  real(rkind), allocatable            :: glac_ablFrac(:)                ! ablation fraction of each glacier domain (-)
  real(rkind), allocatable            :: massChange(:)                  ! glacier water equivalent change of each glacier domain since the last update (kg m-2)
  real(rkind), allocatable            :: iden_soil_mean(:)              ! depth-weighted mean debris density of each glacier domain (kg m-3)
  real(rkind), allocatable            :: theta_sat_mean(:)              ! depth-weighted mean debris porosity of each glacier domain (-)
  real(rkind)                         :: soil_thick                     ! debris (soil) thickness of a debris domain (m)
  logical(lgt), allocatable           :: newDOM(:,:)                    ! glacier domain that has just gained area, per HRU and domain
  integer(i4b)                        :: jDOM                           ! domain index
  integer(i4b)                        :: dnrHRU,dnrDOM                  ! HRU and domain of the donor to a new glacier domain
  integer(i4b)                        :: dbrHRU,dbrDOM                  ! HRU and domain of the debris donor to a new debris domain
  real(rkind)                         :: elevDiff,dbrDiff               ! elevation difference to the closest donor and debris donor (m)
  real(rkind)                         :: dElev                          ! elevation difference to a candidate donor (m)
  real(rkind)                         :: remaining_area                 ! HRU area not taken by glacier or wetland domains (m2)
  real(rkind)                         :: moved_area                     ! land that joined the upland less the land that left it (m2)
  real(rkind)                         :: moved_elev                     ! the same times its elevation (m3)
  real(rkind)                         :: lowElev,highElev               ! elevation range of the HRU's glacier grid cells and its upland (m)
  real(rkind)                         :: landChange(6,gruInfo%hruCount) ! land the ice left and took in each HRU, and its elevation range (glacAreaChange)
  integer(i4b),dimension(8)           :: startUpdateArea,endUpdateArea  ! time at start and end of updating glacier and wetland area
  ! ----------------------------------------------------------------------------------------------------------------------------------------------
  ! initialize error control
  err=0; write(message, '(A21,I0,A10,I0,A2)' ) 'run_oneGRU (gru_nc = ',gruInfo%gru_nc,', gruId = ',gruInfo%gru_id,')/'
  seepToSoil = allocated(mfSurfaceDischarge) .and. model_decisions(iLookDECISIONS%spatial_gw)%iDecision == localColumn .and. &
               (model_decisions(iLookDECISIONS%groundwatr)%iDecision == modLatflow .or. &
                model_decisions(iLookDECISIONS%groundwatr)%iDecision == modflowCpl)

  if(model_decisions(iLookDECISIONS%spatial_gw)%iDecision == singleBasin)then
    message=trim(message)//'multi_driver/bigBucket groundwater code not transferred from old code base yet'
    err=20; return
  endif

  ! ----- basin initialization --------------------------------------------------------------------------------------------
  associate(bvar => bvarData%var)
    ! runoff variables
    bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1)    = 0._rkind ! surface runoff (m s-1)
    bvar(iLookBVAR%basin__SoilDrainage)%dat(1)     = 0._rkind ! soil drainage (m s-1)
    bvar(iLookBVAR%basin__ColumnOutflow)%dat(1)    = 0._rkind ! outflow from all "outlet" HRUs (those with no downstream HRU)
    bvar(iLookBVAR%basin__TotalRunoff)%dat(1)      = 0._rkind ! total runoff to the channel from all active components (m s-1)
    ! baseflow variables
    bvar(iLookBVAR%basin__AquiferRecharge)%dat(1)  = 0._rkind ! recharge to the aquifer (m s-1)
    bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1)  = 0._rkind ! baseflow from the aquifer (m s-1)
    bvar(iLookBVAR%basin__AquiferTranspire)%dat(1) = 0._rkind ! transpiration loss from the aquifer (m s-1)
    ! storage change and glacier variables
    bvar(iLookBVAR%basin__StorageChange)%dat(1)    = 0._rkind ! change in total basin storage (kg m-2 s-1)
    bvar(iLookBVAR%basin__GlacierArea)%dat(1)      = 0._rkind ! glacier area (m2)
    bvar(iLookBVAR%basin__GlacierMassChange)%dat(1)= 0._rkind ! glacier mass change per unit glacier area (kg m-2 s-1)
  end associate
  glacIceMelt    = 0._rkind
  glacSnowMelt   = 0._rkind
  glacFirnMelt   = 0._rkind
  updateGlacArea = .false.
  updateLakeArea = .false.
  ixStreamHRU    = 0
  ixWetHRU       = 0
  ixWetDOM       = 0
  lakeElev       = realMissing
  nChain         = 0
  allocate(chainHRU(max(1, sum([(count(gruInfo%hruInfo(iHRU)%domInfo(:)%dom_type==wetland), iHRU=1,gruInfo%hruCount)]))))
  allocate(chainDOM(size(chainHRU)))
  basinNrgFlux   = 0._rkind

  ! ----- initialize the column inflows, find the stream and glacier domains, and check if the glacier area is updated ------
  nglacDOM = 0
  nglacHRU = 0
  checkedUpdateTime = .false.
  do iHRU=1,gruInfo%hruCount
    hasGlacier = .false.
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      associate(typeDOM => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type, &
                DOMarea => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1))
        if(typeDOM==wetland .and. DOMarea>0._rkind)then ! the open wetlands that feed the next, in order, and the first open one that does not
          if(mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandFeedsNext)%dat(1) > 0.5_rkind)then
            nChain = nChain + 1; chainHRU(nChain) = iHRU; chainDOM(nChain) = iDOM
          else if(ixWetHRU==0)then
            ixWetHRU = iHRU; ixWetDOM = iDOM
          endif
        endif
        if(typeDOM==wetland)then ! the full area is found once, and again when the glacier area changes
          if(mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandMaxArea)%dat(1) > 0._rkind) lakeElev = max(lakeElev, progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMelev)%dat(1))
          associate(fullArea => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%wetFullArea)
            if(fullArea < 0._rkind) fullArea = wetlandFullArea(iHRU, mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandMaxArea)%dat(1), &
                            mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandUseMask)%dat(1) > 0.5_rkind, gruInfo%gridInfo, gridData)
            call wetlandInfill(fullArea, mparHRU%hru(iHRU)%dom(iDOM), progHRU%hru(iHRU)%dom(iDOM), diagHRU%hru(iHRU)%dom(iDOM))
          end associate
        endif
        if(typeDOM==stream .and. DOMarea>0._rkind) ixStreamHRU = iHRU ! the reach water column, run in the network pass (at most one per GRU)
        fluxHRU%hru(iHRU)%dom(iDOM)%var(iLookFLUX%mLayerColumnInflow)%dat(:) = 0._rkind
        fluxHRU%hru(iHRU)%dom(iDOM)%var(iLookFLUX%mLayerColumnInflowNrg)%dat(:) = 0._rkind
        gruInfo%hruInfo(iHRU)%domInfo(iDOM)%seepRunoff = 0._rkind
        if(typeDOM==upland .and. DOMarea>0._rkind .and. seepToSoil) call seepIntoSoil(iHRU, iDOM, DOMarea)
        if(typeDOM/=glacCln1 .and. typeDOM/=glacCln2 .and. typeDOM/=glacDbr) cycle
        nglacDOM = nglacDOM + 1
        if(.not.hasGlacier) nglacHRU = nglacHRU + 1
        hasGlacier = .true.
        ! the glacier area is updated on the first of the lowest mass month of the year (October in the Northern Hemisphere,
        !  April in the Southern, January at low latitudes); check once per GRU, from the first glacier domain with area
        if(DOMarea>0._rkind .and. .not.checkedUpdateTime)then
          call time_updateGlacArea(&
                      ! input
                      timeVec%var(iLookTIME%iyyy),timeVec%var(iLookTIME%im),timeVec%var(iLookTIME%id), timeVec%var(iLookTIME%ih),timeVec%var(iLookTIME%imin), & ! intent(in): current model time
                      attrHRU%hru(iHRU)%var(iLookATTR%latitude),        & ! intent(in): latitude of HRU (degrees)
                      ! output
                      bvarData%var(iLookBVAR%updateJulDay)%dat(1),      & ! intent(inout): julian day of last glacier area update (fraction of day)
                      bvarData%var(iLookBVAR%updateJulDayNext)%dat(1),  & ! intent(inout): julian day of next glacier area update (fraction of day)
                      updateGlacArea,                                   & ! intent(inout): flag to update glacier area this time step
                      sec_since_last_update,                            & ! intent(out):   seconds since last glacier area update
                      ! error control
                      err, cmessage)                                       ! intent(out):   error control
          if(err/=0)then; err=30; message=trim(message)//trim(cmessage); return; endif
          checkedUpdateTime = .true.
        endif
      end associate
    enddo ! (looping through domains)
  enddo ! (looping through HRUs)
  if(updateGlacArea)then
    allocate(glac_hru(nglacDOM),glac_area(nglacDOM),glac_elev(nglacDOM),glac_tan_slope(nglacDOM),glac_aspect(nglacDOM),glac_net_slope(nglacDOM), &
             glac_contourLength(nglacDOM),glac_debris_thick(nglacDOM),glac_ablFrac(nglacDOM),massChange(nglacDOM), &
             iden_soil_mean(nglacDOM),theta_sat_mean(nglacDOM),nclean(nglacHRU),ndebris(nglacHRU))
  endif

  ! ----- where the glacier's meltwater leaves the ice, for the fall the reach dissipates; set again when the glacier moves -----
  if(bvarData%var(iLookBVAR%basin__TerminusElev)%dat(1) < 0.99_rkind*realMissing) &
    bvarData%var(iLookBVAR%basin__TerminusElev)%dat(1) = terminusElev(gruInfo%gridInfo, gridData, lakeElev)

  ! ----- the wetlands in series: those that feed the next, then the first that does not, which drains to the channel ------
  if(ixWetHRU > 0)then
    nChain = nChain + 1; chainHRU(nChain) = ixWetHRU; chainDOM(nChain) = ixWetDOM
  endif
  if(nChain > 0)then
    ixWetHRU = chainHRU(1); ixWetDOM = chainDOM(1)
  endif

  ! ----- each wetland after the first takes what the one before it released last step, at that one's temperature ---------
  do iChain=2,nChain
    associate(nextFlux => fluxHRU%hru(chainHRU(iChain))%dom(chainDOM(iChain))%var, &
              prev => gruInfo%hruInfo(chainHRU(iChain-1))%domInfo(chainDOM(iChain-1)))
      nextFlux(iLookFLUX%scalarStreamInflow)%dat(1)        = 0._rkind
      nextFlux(iLookFLUX%scalarStreamInflowTemp)%dat(1)    = Tfreeze
      nextFlux(iLookFLUX%scalarStreamLatInflow)%dat(1)     = max(prev%chainFlow, 0._rkind)
      nextFlux(iLookFLUX%scalarStreamLatInflowTemp)%dat(1) = merge(prev%chainTemp, Tfreeze, prev%chainFlow > 0._rkind .and. prev%chainTemp > 0._rkind)
      nextFlux(iLookFLUX%scalarStreamFrictionHeat)%dat(1)  = 0._rkind
    end associate
  enddo
  do iHRU=1,gruInfo%hruCount
    gruInfo%hruInfo(iHRU)%domInfo(:)%chainFlow = 0._rkind
    gruInfo%hruInfo(iHRU)%domInfo(:)%chainTemp = 0._rkind
  enddo

  ! ----- the wetland takes the glacier runoff routed last step, at the freezing point --------------------------------------
  if(ixWetHRU > 0)then
    associate(wetFlux => fluxHRU%hru(ixWetHRU)%dom(ixWetDOM)%var)
      wetFlux(iLookFLUX%scalarStreamInflow)%dat(1)        = 0._rkind
      wetFlux(iLookFLUX%scalarStreamInflowTemp)%dat(1)    = Tfreeze
      wetFlux(iLookFLUX%scalarStreamLatInflow)%dat(1)     = max(bvarData%var(iLookBVAR%glacierRoutedRunoff)%dat(1), 0._rkind) &
                                                            *bvarData%var(iLookBVAR%basin__totalArea)%dat(1)
      wetFlux(iLookFLUX%scalarStreamLatInflowTemp)%dat(1) = Tfreeze
      wetFlux(iLookFLUX%scalarStreamFrictionHeat)%dat(1)  = 0._rkind
    end associate
  endif

  ! ----- the sediment each open wetland's inflow carries settles in its basin, until the basin is full -------------------
  ! the share that settles is 1 - exp(-settling velocity * area / inflow), the overflow-rate trap of a well-mixed basin
  do iHRU=1,gruInfo%hruCount
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=wetland) cycle
      associate(mpar => mparHRU%hru(iHRU)%dom(iDOM)%var, basinArea => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%wetFullArea, &
                sediment => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarWetlandSediment)%dat(1))
        if(mpar(iLookPARAM%wetlandMaxArea)%dat(1) <= 0._rkind .or. progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1) <= 0._rkind) cycle
        wetInflow = max(fluxHRU%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarStreamLatInflow)%dat(1), 0._rkind)
        if(wetInflow > 0._rkind) sediment = min(sediment + mpar(iLookPARAM%wetlandSedConc)%dat(1)*wetInflow*data_step &
                                                *(1._rkind - exp(-mpar(iLookPARAM%wetlandSettleVel)%dat(1)*progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)/wetInflow)), &
                                                basinArea*mpar(iLookPARAM%wetlandMinDepth)%dat(1))
        call wetlandInfill(basinArea, mparHRU%hru(iHRU)%dom(iDOM), progHRU%hru(iHRU)%dom(iDOM), diagHRU%hru(iHRU)%dom(iDOM))
      end associate
    enddo
  enddo

  ! ----- order the HRUs so that an HRU is run after everything that drains into it -----------------------------------------
  ! the topology is static and the match below is O(hruCount^2), so build the order once per GRU
  allocate(downIdx(gruInfo%hruCount), inDegree(gruInfo%hruCount), hruOrder(gruInfo%hruCount), stat=err)
  if(err/=0)then; message=trim(message)//'problem allocating cascade ordering arrays'; return; endif

  if(allocated(gruInfo%hruOrder))then
    downIdx  = gruInfo%downIdx
    hruOrder = gruInfo%hruOrder
  else
  downIdx(:) = 0; inDegree(:) = 0
  nDangling = 0; nInverted = 0; nOutlet = 0; ixDangling = 0; ixInverted = 0
  do iHRU=1,gruInfo%hruCount
    found = .false.
    dsHRU: do jHRU=1,gruInfo%hruCount
      if(typeHRU%hru(iHRU)%var(iLookTYPE%downHRUindex) == idHRU%hru(jHRU)%var(iLookID%hruId))then
        found = .true.
        if(jHRU==ixStreamHRU) exit dsHRU      ! draining to the stream HRU is draining to the channel: treat as a GRU outlet
        downIdx(iHRU) = jHRU                  ! first match wins, as before
        inDegree(jHRU) = inDegree(jHRU) + 1
        ! draining uphill is a sign the topology was built against the wrong elevations
        if(attrHRU%hru(jHRU)%var(iLookATTR%elevation) > attrHRU%hru(iHRU)%var(iLookATTR%elevation))then
          nInverted = nInverted + 1
          if(ixInverted==0) ixInverted = iHRU
        endif
        exit dsHRU
      endif
    enddo dsHRU
    ! a downHRUindex matching no HRU here becomes an outlet silently, so count it apart from a deliberate 0
    if(.not.found)then
      if(typeHRU%hru(iHRU)%var(iLookTYPE%downHRUindex) == 0)then
        nOutlet = nOutlet + 1
      else
        nDangling = nDangling + 1
        if(ixDangling==0) ixDangling = iHRU
      endif
    endif
  enddo

  if(nDangling > 0)then
    write(*,'(a,i0,a,i0,a,i0,a,i0,a)') 'run_oneGRU: WARNING - GRU ', gruInfo%gru_id, ': ', nDangling, &
      ' of ', gruInfo%hruCount, ' HRUs have a downHRUindex naming no HRU in this GRU (first is local HRU ', &
      ixDangling, '); they are being treated as GRU outlets'
  endif
  if(nInverted > 0)then
    write(*,'(a,i0,a,i0,a,i0,a)') 'run_oneGRU: WARNING - GRU ', gruInfo%gru_id, ': ', nInverted, &
      ' HRUs drain to a HIGHER HRU (first is local HRU ', ixInverted, &
      '); check downHRUindex and elevation in the attributes file'
  endif
  if(printCascadeNotes .and. nOutlet + nDangling > 1)then
    write(*,'(a,i0,a,i0,a)') 'run_oneGRU: NOTE - GRU ', gruInfo%gru_id, ' has ', nOutlet + nDangling, &
      ' HRUs draining out of the GRU rather than to a downslope HRU'
  endif
  ! repeatedly take an HRU nothing drains into, then remove its own contribution
  nOrder = 0
  do iHRU=1,gruInfo%hruCount
    if(inDegree(iHRU)==0)then; nOrder = nOrder + 1; hruOrder(nOrder) = iHRU; endif
  enddo
  iSeq = 0
  do while(iSeq < nOrder)
    iSeq = iSeq + 1
    kHRU = downIdx(hruOrder(iSeq))
    if(kHRU > 0)then
      inDegree(kHRU) = inDegree(kHRU) - 1
      if(inDegree(kHRU)==0)then; nOrder = nOrder + 1; hruOrder(nOrder) = kHRU; endif
    endif
  end do
  if(nOrder /= gruInfo%hruCount)then
    err=20; message=trim(message)//'the downHRUindex cascade network contains a loop, so the HRUs cannot be ordered upslope to &
      &downslope (check downHRUindex in the attributes file)'; return
  endif

  ! keep it in this GRU's own gru_struc entry for every later step
  gruInfo%downIdx  = downIdx
  gruInfo%hruOrder = hruOrder
  end if  ! (cascade order not yet cached for this GRU)

  ! ********** RUN FOR ONE HRU ********************************************************************************************
  do iSeq=1,gruInfo%hruCount
    iHRU = hruOrder(iSeq)

    ! skip HRUs with no area
    runHRU = .false.
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      if(progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)>0._rkind) runHRU = .true.
    enddo
    if(.not.runHRU) cycle

    ! ----- run the model --------------------------------------------------------------------------------------------------
    computeVegFluxFlag = (ixComputeVegFlux%hru(iHRU) == yes)
    call run_oneHRU(&
                   ! model control
                   gruInfo%hruInfo(iHRU)%hru_nc,   & ! intent(in):    hru count Id
                   gruInfo%hruInfo(iHRU)%hru_id,   & ! intent(in):    hruId
                   computeVegFluxFlag,             & ! intent(inout): flag to indicate if we are computing fluxes over vegetation (false=no, true=yes)
                   gruInfo%hruInfo(iHRU)%domCount, & ! intent(in):    total number of domains
                   gruInfo%hruInfo(iHRU)%domInfo,  & ! intent(inout): domain type and layer information
                   ! data structures (input)
                   typeHRU%hru(iHRU),              & ! intent(in):    local classification of soil veg etc. for each HRU
                   attrHRU%hru(iHRU),              & ! intent(in):    local attributes for each HRU
                   lookupHRU%hru(iHRU),            & ! intent(in):    local lookup tables for each HRU
                   bvarData,                       & ! intent(in):    basin-average model variables
                   ! data structures (input-output)
                   mparHRU%hru(iHRU),              & ! intent(in):    model parameters
                   indxHRU%hru(iHRU),              & ! intent(inout): model indices
                   forcHRU%hru(iHRU),              & ! intent(inout): model forcing data
                   progHRU%hru(iHRU),              & ! intent(inout): model prognostic variables for a local HRU
                   diagHRU%hru(iHRU),              & ! intent(inout): model diagnostic variables for a local HRU
                   fluxHRU%hru(iHRU),              & ! intent(inout): model fluxes for a local HRU
                   ! error control
                   err,cmessage)                      ! intent(out):   error control
    if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
    ixComputeVegFlux%hru(iHRU) = merge(yes, no, computeVegFluxFlag)

    ! ----- lateral flow to the downslope HRU, and area-weighted basin (GRU) fluxes ------------------------------------------
    kHRU = downIdx(iHRU) ! the downslope HRU, found once above with the cascade ordering
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      associate(typeDOM    => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type, &
                nSnow      => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSnow, &
                nLake      => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nLake, &
                nSoil      => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSoil, &
                flux       => fluxHRU%hru(iHRU)%dom(iDOM)%var, &
                prog       => progHRU%hru(iHRU)%dom(iDOM)%var, &
                diag       => diagHRU%hru(iHRU)%dom(iDOM)%var, &
                bvar       => bvarData%var, &
                DOMarea    => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1), &
                mLayerTemp => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%mLayerTemp)%dat, &
                totalArea  => bvarData%var(iLookBVAR%basin__totalArea)%dat(1))
        if(DOMarea==0._rkind) cycle ! skip domains with no area
        fracDOM = DOMarea/totalArea

        ! upland outflow goes to the downslope HRU and to the basin (GRU) column outflow (m3 s-1), all to the latter if there is no downslope HRU
        if(typeDOM==upland)then
          fracDown = 0._rkind; if(kHRU > 0) fracDown = attrHRU%hru(iHRU)%var(iLookATTR%downHRUfrac)
          if(fracDown > 0._rkind)then
            fluxHRU%hru(kHRU)%dom(1)%var(iLookFLUX%mLayerColumnInflow)%dat(:) = fluxHRU%hru(kHRU)%dom(1)%var(iLookFLUX%mLayerColumnInflow)%dat(:) + fracDown*flux(iLookFLUX%mLayerColumnOutflow)%dat(:)
            ! the water carries the temperature of the layer it left, the heat that layer lost with it
            associate(inflowNrg => fluxHRU%hru(kHRU)%dom(1)%var(iLookFLUX%mLayerColumnInflowNrg)%dat)
              inflowNrg(1:nSoil) = inflowNrg(1:nSoil) + fracDown*(iden_water*Cp_water*flux(iLookFLUX%mLayerColumnOutflow)%dat(1:nSoil) &
                                                        *(mLayerTemp(nSnow+nLake+1:nSnow+nLake+nSoil) - Tfreeze))
            end associate
          endif
          if(fracDown < 1._rkind)then
            bvar(iLookBVAR%basin__ColumnOutflow)%dat(1) = bvar(iLookBVAR%basin__ColumnOutflow)%dat(1) + (1._rkind - fracDown)*sum(flux(iLookFLUX%mLayerColumnOutflow)%dat(:))
            ! the water leaving each soil layer carries that layer's temperature to the channel (W m-2 over the GRU)
            basinNrgFlux = basinNrgFlux + (1._rkind - fracDown)*(iden_water*Cp_water*sum(flux(iLookFLUX%mLayerColumnOutflow)%dat(1:nSoil) &
                                                                  *mLayerTemp(nSnow+nLake+1:nSnow+nLake+nSoil))/totalArea)
          endif
        endif

        bvar(iLookBVAR%basin__StorageChange)%dat(1) = bvar(iLookBVAR%basin__StorageChange)%dat(1) + diag(iLookDIAG%scalarTotalMassChange)%dat(1)*fracDOM
        if(typeDOM==upland)then
          bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) = bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) + flux(iLookFLUX%scalarSurfaceRunoff)%dat(1)*fracDOM
          bvar(iLookBVAR%basin__SoilDrainage)%dat(1)  = bvar(iLookBVAR%basin__SoilDrainage)%dat(1)  + flux(iLookFLUX%scalarSoilDrainage)%dat(1) *fracDOM
          ! aquifer fluxes, only if the aquifer is computed for each HRU (singleBasin is computed later; glaciers have no groundwater)
          if(model_decisions(iLookDECISIONS%spatial_gw)%iDecision == localColumn .and. &
             model_decisions(iLookDECISIONS%groundwatr)%iDecision == bigBucket)then
            bvar(iLookBVAR%basin__AquiferRecharge)%dat(1)  = bvar(iLookBVAR%basin__AquiferRecharge)%dat(1)  + flux(iLookFLUX%scalarAquiferRecharge)%dat(1) *fracDOM
            bvar(iLookBVAR%basin__AquiferTranspire)%dat(1) = bvar(iLookBVAR%basin__AquiferTranspire)%dat(1) + flux(iLookFLUX%scalarAquiferTranspire)%dat(1)*fracDOM
            bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1)  = bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1)  + flux(iLookFLUX%scalarAquiferBaseflow)%dat(1) *fracDOM
          ! modflowCpl: SUMMA runs no aquifer. Recharge to the (MODFLOW) aquifer is just the SUMMA soil-column drainage, set it here directly.
          ! Baseflow is taken from the MODFLOW aquifer via the mfAquiferBaseflow channel (indexed by hru_ix). Both are written into flux for per-HRU output
          else if(model_decisions(iLookDECISIONS%spatial_gw)%iDecision == localColumn .and. &
                 (model_decisions(iLookDECISIONS%groundwatr)%iDecision == modflowCpl .or. &
                  model_decisions(iLookDECISIONS%groundwatr)%iDecision == modLatflow))then
            flux(iLookFLUX%scalarAquiferRecharge)%dat(1)  = flux(iLookFLUX%scalarSoilDrainage)%dat(1)
            bvar(iLookBVAR%basin__AquiferRecharge)%dat(1) = bvar(iLookBVAR%basin__AquiferRecharge)%dat(1) + flux(iLookFLUX%scalarSoilDrainage)%dat(1)*fracDOM
            if(allocated(mfAquiferBaseflow))then
              flux(iLookFLUX%scalarAquiferBaseflow)%dat(1)  = mfAquiferBaseflow(gruInfo%hruInfo(iHRU)%hru_ix)
              bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1) = bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1) + mfAquiferBaseflow(gruInfo%hruInfo(iHRU)%hru_ix)*fracDOM
            end if
            ! groundwater seepage at land surface goes into the top soil layer (seepIntoSoil), and what it has no room for runs off
            if(allocated(mfSurfaceDischarge))then
              fluxHRU%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarAquiferSeepage)%dat(1) = mfSurfaceDischarge(gruInfo%hruInfo(iHRU)%hru_ix)
              seepRun = merge(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%seepRunoff, mfSurfaceDischarge(gruInfo%hruInfo(iHRU)%hru_ix), seepToSoil)
              bvarData%var(iLookBVAR%basin__SurfaceRunoff)%dat(1) = bvarData%var(iLookBVAR%basin__SurfaceRunoff)%dat(1) + seepRun*fracDOM
            end if
            ! Groundwater ET that MODFLOW actually supplied (EVT, role = gw_et).  Reported only:
            ! scalarCanopyTranspiration already accounts for this water on the energy side, and the
            ! aquifer it came from is MODFLOW's, so adding it to a SUMMA state would double-count it.
            ! What is worth seeing is how it compares with the demand SUMMA sent, which is what the
            ! coupler's budget diagnostic reports; closing the gap needs the tight (XMI) coupling.
            ! negated: the coupler reports fluxes positive out of the aquifer, SUMMA negative for water lost
            if(allocated(mfAquiferTranspire))then
              fluxHRU%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarAquiferTranspire)%dat(1) = -mfAquiferTranspire(gruInfo%hruInfo(iHRU)%hru_ix)
              bvarData%var(iLookBVAR%basin__AquiferTranspire)%dat(1) = bvarData%var(iLookBVAR%basin__AquiferTranspire)%dat(1) &
                                                                    - mfAquiferTranspire(gruInfo%hruInfo(iHRU)%hru_ix)*fracDOM
            end if
          endif
          ! the heat carried by the runoff to the channel, all of it liquid water (W m-2 over the GRU)
          ! surface runoff is the rain, drip and melt that did not infiltrate, at the temperature they reach the soil with
          tempTop = Tfreeze
          if(nSnow==0 .and. nLake==0 .and. nSoil>0 .and. flux(iLookFLUX%scalarRainPlusMelt)%dat(1) > 0._rkind)then
            rainIn  = flux(iLookFLUX%scalarThroughfallRain)%dat(1); dripIn = flux(iLookFLUX%scalarCanopyLiqDrainage)%dat(1)
            sfcIn   = max(flux(iLookFLUX%scalarRainPlusMelt)%dat(1)*iden_water, rainIn + dripIn)
            tempTop = (rainIn*max(diag(iLookDIAG%scalarTwetbulb)%dat(1), Tfreeze) + dripIn*max(prog(iLookPROG%scalarCanopyTemp)%dat(1), Tfreeze) &
                       + (sfcIn - rainIn - dripIn)*Tfreeze)/sfcIn
          end if
          tempBot = mLayerTemp(nSnow+nLake+nSoil-gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nBedrock) ! deepest soil layer that carries water
          basinNrgFlux = basinNrgFlux + iden_water*Cp_water*fracDOM*flux(iLookFLUX%scalarSurfaceRunoff)%dat(1)*tempTop &
                                      + fracDOM*flux(iLookFLUX%scalarRunoffMatHeat)%dat(1) ! the heat it took up in thawed soil over frozen ground
          ! the deep thermal state sets the temperature of the groundwater reaching the channel
          select case(model_decisions(iLookDECISIONS%gwTemp)%iDecision)
            case(aquiferTempState)
              tempGW = prog(iLookPROG%scalarAquiferTemp)%dat(1) ! lags and damps the soil column
            case default
              tempGW = tempBot ! the base of the soil column
          end select
          ! the same components as basin__TotalRunoff below: aquifer baseflow with a deep aquifer, soil drainage without one
          if(model_decisions(iLookDECISIONS%groundwatr)%iDecision == bigBucket .or. &
             model_decisions(iLookDECISIONS%groundwatr)%iDecision == modflowCpl .or. &
             model_decisions(iLookDECISIONS%groundwatr)%iDecision == modLatflow)then
            if(model_decisions(iLookDECISIONS%spatial_gw)%iDecision == localColumn) &
              basinNrgFlux = basinNrgFlux + iden_water*Cp_water*fracDOM*flux(iLookFLUX%scalarAquiferBaseflow)%dat(1)*tempGW
            ! MODFLOW's land-surface seepage joined the surface runoff above, but it is groundwater
            if(model_decisions(iLookDECISIONS%groundwatr)%iDecision /= bigBucket .and. &
               model_decisions(iLookDECISIONS%spatial_gw)%iDecision == localColumn .and. allocated(mfSurfaceDischarge)) &
              basinNrgFlux = basinNrgFlux + iden_water*Cp_water*fracDOM*seepRun*tempGW
          else
            basinNrgFlux = basinNrgFlux + iden_water*Cp_water*fracDOM*flux(iLookFLUX%scalarSoilDrainage)%dat(1)*tempGW
          endif
        else if(typeDOM==stream)then
          ! the reach itself: rain and melt on the water minus evaporation join the flow, at the column temperature
          ! NOTE: the stream domain runs in the network pass, so these are the values of the previous step
          bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) = bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) + flux(iLookFLUX%scalarStreamRunoff)%dat(1)*fracDOM
          ! the upland snow the reach melted over itself joins it at freezing
          basinNrgFlux = basinNrgFlux + iden_water*Cp_water*fracDOM*(flux(iLookFLUX%scalarStreamRunoff)%dat(1)*max(diag(iLookDIAG%scalarStreamTemp)%dat(1), Tfreeze) &
                                      - flux(iLookFLUX%scalarStreamBankMelt)%dat(1)*max(diag(iLookDIAG%scalarStreamTemp)%dat(1) - Tfreeze, 0._rkind))
        else if(typeDOM==wetland)then
          ! the wetland's outflow, and the rain and melt on its water less evaporation, leave at the column temperature;
          ! the outflow of a wetland with another after it in series goes to that one at the next step instead
          if(any(chainHRU(1:max(nChain-1,0))==iHRU .and. chainDOM(1:max(nChain-1,0))==iDOM))then
            gruInfo%hruInfo(iHRU)%domInfo(iDOM)%chainFlow = flux(iLookFLUX%scalarStreamOutflow)%dat(1)
            gruInfo%hruInfo(iHRU)%domInfo(iDOM)%chainTemp = max(diag(iLookDIAG%scalarStreamTemp)%dat(1), Tfreeze)
            wetOutflow = 0._rkind
          else
            wetOutflow = flux(iLookFLUX%scalarStreamOutflow)%dat(1)
          endif
          bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) = bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) &
                                                        + wetOutflow/totalArea + flux(iLookFLUX%scalarStreamRunoff)%dat(1)*fracDOM
          basinNrgFlux = basinNrgFlux + iden_water*Cp_water*(wetOutflow/totalArea + flux(iLookFLUX%scalarStreamRunoff)%dat(1)*fracDOM) &
                                        *max(diag(iLookDIAG%scalarStreamTemp)%dat(1), Tfreeze)
        else if(typeDOM==glacCln1 .or. typeDOM==glacCln2 .or. typeDOM==glacDbr)then
          ! glacier melt (m s-1) into the firn reservoir from the accumulation zone, and the snow or ice reservoir from the ablation zone
          ! NOTE: assumes either one HRU per GRU with many glaciers, or one glacier per GRU with many HRUs;
          !       glaciers that are absent from a particular glacier HRU are not captured
          associate(glacierMelt => flux(iLookFLUX%scalarGlacierMelt)%dat(1), ablFrac => prog(iLookPROG%scalarAblFrac)%dat(1))
            glacFirnMelt = glacFirnMelt + glacierMelt*fracDOM*(1._rkind - ablFrac) ! no debris in the accumulation zone for lateral flow
            ablMelt = (glacierMelt + sum(flux(iLookFLUX%mLayerColumnOutflow)%dat(:))/totalArea)*fracDOM*ablFrac
          end associate
          if(prog(iLookPROG%scalarSnowDepth)%dat(1)>0._rkind)then
            glacSnowMelt = glacSnowMelt + ablMelt
          else
            glacIceMelt  = glacIceMelt  + ablMelt
          endif
          bvar(iLookBVAR%basin__GlacierArea)%dat(1)    = bvar(iLookBVAR%basin__GlacierArea)%dat(1) + DOMarea ! m2
          bvar(iLookBVAR%basin__GlacierStorage)%dat(1) = bvar(iLookBVAR%basin__GlacierStorage)%dat(1) &
                                                         + diag(iLookDIAG%scalarTotalMassChange)%dat(1)*data_step*DOMarea*1.e-12_rkind ! Gt (km3 of water equivalent)
          bvar(iLookBVAR%basin__GlacierMassChange)%dat(1) = bvar(iLookBVAR%basin__GlacierMassChange)%dat(1) + diag(iLookDIAG%scalarTotalMassChange)%dat(1)*DOMarea ! kg s-1 until divided by the glacier area
        endif ! (if domain type)
      end associate
    enddo ! (looping through domains)
  enddo  ! (looping through HRUs)
  ! ********** END LOOP THROUGH HRUS **************************************************************************************
  if(bvarData%var(iLookBVAR%basin__GlacierArea)%dat(1) > 0._rkind) &
    bvarData%var(iLookBVAR%basin__GlacierMassChange)%dat(1) = bvarData%var(iLookBVAR%basin__GlacierMassChange)%dat(1)/bvarData%var(iLookBVAR%basin__GlacierArea)%dat(1)

  ! ----- collect the state of each glacier domain for the area update ----------------------------------------------------
  if(updateGlacArea)then
    glac_area          = 0._rkind
    glac_elev          = realMissing
    glac_tan_slope     = realMissing
    glac_aspect        = realMissing
    glac_net_slope     = realMissing
    glac_contourLength = 0._rkind
    glac_debris_thick  = 0._rkind
    massChange         = 0._rkind
    iden_soil_mean     = 0._rkind
    theta_sat_mean     = 0._rkind
    nclean             = 0
    ndebris            = 0
    iglacHRU = 0
    iglacDOM = 0
    do iHRU=1,gruInfo%hruCount
      hasGlacier = .false.
      do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
        associate(typeDOM => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type, &
                  nSnow   => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSnow, &
                  nLake   => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nLake, &
                  nSoil   => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSoil, &
                  prog    => progHRU%hru(iHRU)%dom(iDOM)%var, &
                  mpar    => mparHRU%hru(iHRU)%dom(iDOM)%var)
          if(typeDOM/=glacCln1 .and. typeDOM/=glacCln2 .and. typeDOM/=glacDbr) cycle
          iglacDOM = iglacDOM + 1
          if(.not.hasGlacier) iglacHRU = iglacHRU + 1
          hasGlacier = .true.
          glac_hru(iglacDOM) = iHRU
          if(typeDOM==glacDbr)then
            ndebris(iglacHRU) = ndebris(iglacHRU) + 1
          else
            nclean(iglacHRU) = nclean(iglacHRU) + 1
          endif
          if(prog(iLookPROG%DOMarea)%dat(1)<=0._rkind) cycle ! a domain with no area keeps the missing values
          glac_area(iglacDOM)          = prog(iLookPROG%DOMarea)%dat(1)
          glac_elev(iglacDOM)          = prog(iLookPROG%DOMelev)%dat(1)
          glac_tan_slope(iglacDOM)     = prog(iLookPROG%DOMtan_slope)%dat(1)
          glac_aspect(iglacDOM)        = prog(iLookPROG%DOMaspect)%dat(1)
          glac_net_slope(iglacDOM)     = prog(iLookPROG%DOMnet_slope)%dat(1)
          glac_contourLength(iglacDOM) = prog(iLookPROG%DOMcontourLength)%dat(1)
          massChange(iglacDOM)         = prog(iLookPROG%glacMass4AreaChange)%dat(1)
          ! the debris of a debris domain is its soil column: thickness, and depth-weighted density and porosity
          if(typeDOM==glacDbr)then
            associate(soilDepth => prog(iLookPROG%mLayerDepth)%dat(nSnow+nLake+1:nSnow+nLake+nSoil))
              soil_thick = sum(soilDepth)
              glac_debris_thick(iglacDOM) = soil_thick
              iden_soil_mean(iglacDOM)    = sum(mpar(iLookPARAM%soil_dens_intr)%dat(1:nSoil)*soilDepth)/soil_thick
              theta_sat_mean(iglacDOM)    = sum(mpar(iLookPARAM%theta_sat)%dat(1:nSoil)*soilDepth)/soil_thick
            end associate
          endif
        end associate
      enddo ! (looping through domains)
    enddo ! (looping through HRUs)
  endif ! (if need to update glacier area)

  ! ----- basin runoff and routing ----------------------------------------------------------------------------------------
  ! lapse glacier fluxes to the basin by routing through each glacier
  call qGlacier(&
                ! input
                bparData%var(iLookBPAR%glacStor_kIce),              & ! intent(in):    storage coefficient ice reservoir (hours)
                bparData%var(iLookBPAR%glacStor_kSnow),             & ! intent(in):    storage coefficient snow reservoir (hours)
                bparData%var(iLookBPAR%glacStor_kFirn),             & ! intent(in):    storage coefficient firn reservoir (hours)
                glacIceMelt,                                        & ! intent(in):    total melt into ice reservoirs (m s-1)
                glacSnowMelt,                                       & ! intent(in):    total melt into snow reservoirs (m s-1)
                glacFirnMelt,                                       & ! intent(in):    total melt into firn reservoirs (m s-1)
                bvarData%var(iLookBVAR%glacierAblArea)%dat,         & ! intent(in):    per glacier ablation area (m2)
                bvarData%var(iLookBVAR%glacierAccArea)%dat,         & ! intent(in):    per glacier accumulation area (m2)
                gruInfo%nGlac,                                      & ! intent(in):    number of glaciers in GRU
                ! output
                bvarData%var(iLookBVAR%glacIceRunoffFuture)%dat,    & ! intent(inout): per glacier ice reservoir runoff in future time steps (m s-1)
                bvarData%var(iLookBVAR%glacSnowRunoffFuture)%dat,   & ! intent(inout): per glacier snow reservoir runoff in future time steps (m s-1)
                bvarData%var(iLookBVAR%glacFirnRunoffFuture)%dat,   & ! intent(inout): per glacier firn reservoir runoff in future time steps (m s-1)
                bvarData%var(iLookBVAR%glacierRoutedRunoff)%dat(1), & ! intent(out):   routed glacier runoff (m s-1)
                err,cmessage)              ! error control
  if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

  associate(bvar => bvarData%var, totalArea => bvarData%var(iLookBVAR%basin__totalArea)%dat(1))
    ! total runoff: with a deep aquifer the column outflow is zero; without one, either the column outflow
    !  (shallow groundwater) or the soil drainage is zero
    if(model_decisions(iLookDECISIONS%groundwatr)%iDecision == bigBucket .or. &
       model_decisions(iLookDECISIONS%groundwatr)%iDecision == modflowCpl .or. &
       model_decisions(iLookDECISIONS%groundwatr)%iDecision == modLatflow)then
      bvar(iLookBVAR%basin__TotalRunoff)%dat(1) = bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) + bvar(iLookBVAR%basin__ColumnOutflow)%dat(1)/totalArea + bvar(iLookBVAR%basin__AquiferBaseflow)%dat(1)
    else
      bvar(iLookBVAR%basin__TotalRunoff)%dat(1) = bvar(iLookBVAR%basin__SurfaceRunoff)%dat(1) + bvar(iLookBVAR%basin__ColumnOutflow)%dat(1)/totalArea + bvar(iLookBVAR%basin__SoilDrainage)%dat(1)
    endif
    ! the river network takes no negative lateral inflow, so a deficit (open-water evaporation on a dry day) is owed by later runoff
    associate(qTot => bvar(iLookBVAR%basin__TotalRunoff)%dat(1), wDebt => bvar(iLookBVAR%basin__AreaWaterDebt)%dat(1), &
              eDebt => bvar(iLookBVAR%basin__AreaNrgDebt)%dat(1))
      if(qTot < 0._rkind)then
        wDebt = wDebt - qTot*data_step; eDebt = eDebt - basinNrgFlux*data_step
        qTot = 0._rkind; basinNrgFlux = 0._rkind
      endif
      ! water owed to the runoff is paid at once at freezing; water it owes leaves from up to half of it, at its temperature
      repay = 0._rkind; repayNrg = 0._rkind
      if(wDebt < 0._rkind)then
        repay = wDebt; repayNrg = iden_water*Cp_water*Tfreeze*repay
      elseif(wDebt > 0._rkind .and. qTot > 0._rkind)then
        repay = min(wDebt, 0.5_rkind*qTot*data_step); repayNrg = basinNrgFlux*repay/qTot
      endif
      qTot = qTot - repay/data_step; basinNrgFlux = basinNrgFlux - repayNrg/data_step
      wDebt = wDebt - repay; eDebt = eDebt - repayNrg
      ! the rest of the heat owed, beyond liquid water at freezing, goes with the runoff, at most 0.1 K of it a step
      repayNrg = eDebt - iden_water*Cp_water*Tfreeze*wDebt
      if(repayNrg /= 0._rkind .and. qTot > 0._rkind)then
        repayNrg = sign(min(abs(repayNrg), 0.1_rkind*iden_water*Cp_water*qTot*data_step), repayNrg)
        basinNrgFlux = basinNrgFlux - repayNrg/data_step; eDebt = eDebt - repayNrg
      endif
    end associate

    call qOverland(&
                   ! input
                   model_decisions(iLookDECISIONS%subRouting)%iDecision, & ! intent(in):    index for routing method
                   bvar(iLookBVAR%basin__TotalRunoff)%dat(1),            & ! intent(in):    total runoff to the channel from all active components (m s-1)
                   bvar(iLookBVAR%routingFractionFuture)%dat,            & ! intent(in):    fraction of runoff in future time steps (m s-1)
                   bvar(iLookBVAR%routingRunoffFuture)%dat,              & ! intent(inout): runoff in future time steps (m s-1)
                   ! output
                   bvar(iLookBVAR%averageInstantRunoff)%dat(1),          & ! intent(out):   instantaneous runoff (m s-1)
                   bvar(iLookBVAR%averageRoutedRunoff)%dat(1),           & ! intent(out):   routed runoff (m s-1)
                   err,cmessage)                                           ! intent(out):   error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif

    ! add glacier runoff to overland runoff
    bvar(iLookBVAR%averageInstantRunoff)%dat(1) = bvar(iLookBVAR%averageInstantRunoff)%dat(1) + glacIceMelt + glacSnowMelt + glacFirnMelt

    ! route the heat carried by the runoff through the same time delay (the routing is linear), so the temperature
    ! of the water handed to the river network is consistent with the routed runoff; glacier runoff arrives at the freezing point
    call qOverland(&
                   ! input
                   model_decisions(iLookDECISIONS%subRouting)%iDecision, & ! intent(in):    index for routing method
                   basinNrgFlux,                                         & ! intent(in):    energy flux carried by the runoff to the channel (W m-2)
                   bvar(iLookBVAR%routingFractionFuture)%dat,            & ! intent(in):    fraction of runoff in future time steps (-)
                   bvar(iLookBVAR%routingNrgFuture)%dat,                 & ! intent(inout): energy flux in future time steps (W m-2)
                   ! output
                   notUsedNrgFlux,                                       & ! intent(out):   instantaneous energy flux (W m-2)
                   routedNrgFlux,                                        & ! intent(out):   routed energy flux (W m-2)
                   err,cmessage)                                           ! intent(out):   error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
  end associate

  ! ----- update the glacier area, and the glacier and upland domains ------------------------------------------------------
  call date_and_time(values=startUpdateArea)
  call areaContent(1, err, cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
  if(updateGlacArea)then
    call glacAreaChange(&
                  ! model control
                  sec_since_last_update,                      & ! intent(in):    seconds since last glacier area update
                  nglacHRU,                                   & ! intent(in):    number of HRUs that have a glacier domain
                  nglacDOM,                                   & ! intent(in):    number of domains that have glaciers
                  ndebris,                                    & ! intent(in):    number of debris domains in each HRU
                  nclean,                                     & ! intent(in):    number of clean domains in each HRU
                  glac_hru,                                   & ! intent(in):    HRU index of glacier domain
                  ! glacier topography
                  gruInfo%nGlac,                              & ! intent(in):    number of glaciers in GRU
                  gruInfo%glacInfo,                           & ! intent(in):    information for each glacier
                  gruInfo%gridInfo,                           & ! intent(in):    grid information for each grid
                  gridData,                                   & ! intent(inout): grid data for each grid
                  ! mass balance per glacier domain
                  massChange,                                 & ! intent(in):    glacier water equivalent change since updateJulDay (kg m-2)
                  glac_elev,                                  & ! intent(inout): elevation of each glacier domain (m)
                  glac_tan_slope,                             & ! intent(inout): tan local ground surface slope of each glacier domain (m/m)
                  glac_aspect,                                & ! intent(inout): azimuth in degrees East of North of each glacier domain (degrees)
                  glac_net_slope,                             & ! intent(inout): tan slope of the mean surface gradient of each glacier domain (m/m)
                  glac_contourLength,                         & ! intent(inout): length of contour at downslope edge of each glacier domain (m)
                  ! debris
                  glac_debris_thick,                          & ! intent(inout): debris thickness of each glacier domain (m)
                  iden_soil_mean,                             & ! intent(in):    mean soil density (kg m-3)
                  theta_sat_mean,                             & ! intent(in):    mean soil porosity (-)
                  bparData%var(iLookBPAR%debrisConc),         & ! intent(in):    englacial debris concentration (kg m-3)
                  bparData%var(iLookBPAR%wallErosionRate),    & ! intent(in):    glacier wall erosion rate input for debris advection (mm yr-1)
                  bparData%var(iLookBPAR%debrisCritStress),   & ! intent(in):    critical driving stress where debris slides on terminal wedge (Pa)
                  bparData%var(iLookBPAR%latMoraineWidth),    & ! intent(in):    lateral moraine width or rockfall length (m)
                  bparData%var(iLookBPAR%glenAFactor),        & ! intent(in):    multiplier on Glen's rate factor A (-)
                  bparData%var(iLookBPAR%mbGradAbove),        & ! intent(in):    mass balance gradient above the highest domain (mm w.e. m-1 yr-1)
                  bparData%var(iLookBPAR%mbGradBelow),        & ! intent(in):    mass balance gradient below the lowest domain (mm w.e. m-1 yr-1)
                  bvarData%var(iLookBVAR%basin__MassBalGrad)%dat(1), & ! intent(inout): last mass balance gradient between two clean domains (kg m-2 m-1 yr-1)
                  ! area
                  bvarData%var(iLookBVAR%glacierAblArea)%dat, & ! intent(inout): per glacier ablation area (m2)
                  bvarData%var(iLookBVAR%glacierAccArea)%dat, & ! intent(inout): per glacier accumulation area (m2)
                  glac_area,                                  & ! intent(inout): area of each glacier domain (m2)
                  glac_ablFrac,                               & ! intent(out):   fraction of glacier domain that is ablation area
                  ! land the ice left and took
                  landChange,                                 & ! intent(out):   per HRU area and elevation of the land the ice left and took
                  ! error handling
                  err, cmessage)                                ! intent(out):   error control
    if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
    bvarData%var(iLookBVAR%basin__TerminusElev)%dat(1) = terminusElev(gruInfo%gridInfo, gridData, lakeElev)

    ! update the glacier domains and their layers in each HRU
    allocate(newDOM(gruInfo%hruCount, maxval(gruInfo%hruInfo(:)%domCount)))
    newDOM = .false.
    iglacDOM = 0
    do iHRU=1,gruInfo%hruCount
      do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
        associate(domInfo => gruInfo%hruInfo(iHRU)%domInfo(iDOM))
          if(domInfo%dom_type/=glacCln1 .and. domInfo%dom_type/=glacCln2 .and. domInfo%dom_type/=glacDbr) cycle
          iglacDOM = iglacDOM + 1
          newDOM(iHRU,iDOM) = (progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1) <= 0._rkind)
          call updateGlacDomain(&
                      ! input
                      iglacDOM,                                  & ! intent(inout): glacier domain index
                      glac_elev,                                 & ! intent(in):    elevation of each glacier domain (m) per HRU
                      glac_area,                                 & ! intent(in):    area of each glacier domain (m2)
                      glac_tan_slope,                            & ! intent(in):    tan local ground surface slope of the domain (m/m)
                      glac_aspect,                               & ! intent(in):    azimuth in degrees East of North of the domain (degrees)
                      glac_net_slope,                            & ! intent(in):    tan slope of the mean surface gradient of the domain (m/m)
                      glac_contourLength,                        & ! intent(in):    length of contour at downslope edge of the domain (m)
                      glac_ablFrac,                              & ! intent(in):    fraction of glacier area that is ablation area
                      glac_debris_thick,                         & ! intent(in):    debris thickness of each glacier domain (m) per HRU
                      domInfo%dom_type,                          & ! intent(in):    domain type
                      domInfo%nSnow,                             & ! intent(in):    number of snow layers
                      domInfo%nLake,                             & ! intent(in):    number of lake layers
                      domInfo%nSoil,                             & ! intent(in):    number of soil layers
                      domInfo%nGlce,                             & ! intent(in):    number of glacier ice layers
                      model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, & ! intent(in):    flag to use the lookup table for soil enthalpy
                      ! data structures
                      mparHRU%hru(iHRU)%dom(iDOM),               & ! intent(in):    model parameters
                      lookupHRU%hru(iHRU)%dom(iDOM),             & ! intent(in):    lookup tables
                      indxHRU%hru(iHRU)%dom(iDOM),               & ! intent(in):    model indices
                      progHRU%hru(iHRU)%dom(iDOM),               & ! intent(inout): model prognostic variables
                      diagHRU%hru(iHRU)%dom(iDOM),               & ! intent(inout): model diagnostic variables
                      fluxHRU%hru(iHRU)%dom(iDOM),               & ! intent(inout): model fluxes
                      ! error handling
                      err, cmessage)                               ! intent(out):   error control
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
          newDOM(iHRU,iDOM) = newDOM(iHRU,iDOM) .and. progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1) > 0._rkind
        end associate
      enddo ! (looping through domains)
    enddo ! (looping through HRUs)

    ! start each new glacier domain from the glacier domain closest in elevation, and its debris from the closest debris domain
    do iHRU=1,gruInfo%hruCount
      do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
        if(.not.newDOM(iHRU,iDOM)) cycle
        dnrHRU = 0; dnrDOM = 0; elevDiff = huge(elevDiff)
        dbrHRU = 0; dbrDOM = 0; dbrDiff = huge(dbrDiff)
        do jHRU=1,gruInfo%hruCount
          do jDOM = 1, gruInfo%hruInfo(jHRU)%domCount
            associate(jType => gruInfo%hruInfo(jHRU)%domInfo(jDOM)%dom_type)
              if(jType/=glacCln1 .and. jType/=glacCln2 .and. jType/=glacDbr) cycle
              if(newDOM(jHRU,jDOM) .or. progHRU%hru(jHRU)%dom(jDOM)%var(iLookPROG%DOMarea)%dat(1) <= 0._rkind) cycle
              dElev = abs(progHRU%hru(jHRU)%dom(jDOM)%var(iLookPROG%DOMelev)%dat(1) - progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMelev)%dat(1))
              if(dElev < elevDiff)then; elevDiff = dElev; dnrHRU = jHRU; dnrDOM = jDOM; endif
              if(jType==glacDbr .and. dElev < dbrDiff)then; dbrDiff = dElev; dbrHRU = jHRU; dbrDOM = jDOM; endif
            end associate
          enddo
        enddo
        if(dnrHRU==0) cycle ! no donor, keep the stored state
        if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type==glacDbr .and. dbrHRU>0)then
          call startGlacDomain(&
                    model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, & ! intent(in):    flag to use the lookup table for soil enthalpy
                    indxHRU%hru(dnrHRU)%dom(dnrDOM),          & ! intent(in):    snow and ice donor model indices
                    progHRU%hru(dnrHRU)%dom(dnrDOM),          & ! intent(in):    snow and ice donor prognostic variables
                    diagHRU%hru(dnrHRU)%dom(dnrDOM)%var(iLookDIAG%scalarSfcMeltPond)%dat(1), & ! intent(in): donor surface melt pond
                    mparHRU%hru(iHRU)%dom(iDOM),              & ! intent(in):    model parameters
                    lookupHRU%hru(iHRU)%dom(iDOM),            & ! intent(in):    lookup tables
                    indxHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model indices
                    progHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model prognostic variables
                    diagHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model diagnostic variables
                    fluxHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model fluxes
                    err, cmessage,                            & ! intent(out):   error control
                    indx_dbr=indxHRU%hru(dbrHRU)%dom(dbrDOM), & ! intent(in):    debris donor model indices
                    prog_dbr=progHRU%hru(dbrHRU)%dom(dbrDOM))   ! intent(in):    debris donor prognostic variables
        else
          call startGlacDomain(&
                    model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, & ! intent(in):    flag to use the lookup table for soil enthalpy
                    indxHRU%hru(dnrHRU)%dom(dnrDOM),          & ! intent(in):    snow and ice donor model indices
                    progHRU%hru(dnrHRU)%dom(dnrDOM),          & ! intent(in):    snow and ice donor prognostic variables
                    diagHRU%hru(dnrHRU)%dom(dnrDOM)%var(iLookDIAG%scalarSfcMeltPond)%dat(1), & ! intent(in): donor surface melt pond
                    mparHRU%hru(iHRU)%dom(iDOM),              & ! intent(in):    model parameters
                    lookupHRU%hru(iHRU)%dom(iDOM),            & ! intent(in):    lookup tables
                    indxHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model indices
                    progHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model prognostic variables
                    diagHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model diagnostic variables
                    fluxHRU%hru(iHRU)%dom(iDOM),              & ! intent(inout): model fluxes
                    err, cmessage)                              ! intent(out):   error control
        endif
        if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
        gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSnow = indxHRU%hru(iHRU)%dom(iDOM)%var(iLookINDEX%nSnow)%dat(1)
      enddo
    enddo
    deallocate(newDOM)
    deallocate(glac_hru,glac_area,glac_elev,glac_tan_slope,glac_aspect,glac_net_slope,glac_contourLength,glac_debris_thick, &
               glac_ablFrac,massChange,iden_soil_mean,theta_sat_mean,nclean,ndebris)
  endif ! (if updateGlacArea)

  ! ----- set the area of each wetland from the water it holds, or open it once the ice leaves its basin -------------------
  do iHRU=1,gruInfo%hruCount
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=wetland) cycle
      if(mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandMaxArea)%dat(1) <= 0._rkind) cycle
      associate(fullArea => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%wetFullArea)
        if(updateGlacArea)then
          fullArea = wetlandFullArea(iHRU, mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandMaxArea)%dat(1), &
                            mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%wetlandUseMask)%dat(1) > 0.5_rkind, gruInfo%gridInfo, gridData)
        endif
        call wetlandInfill(fullArea, mparHRU%hru(iHRU)%dom(iDOM), progHRU%hru(iHRU)%dom(iDOM), diagHRU%hru(iHRU)%dom(iDOM))
        availArea = attrHRU%hru(iHRU)%var(iLookATTR%HRUarea)
        do jDOM = 1, gruInfo%hruInfo(iHRU)%domCount
          if(jDOM==iDOM .or. gruInfo%hruInfo(iHRU)%domInfo(jDOM)%dom_type==upland) cycle
          availArea = availArea - max(progHRU%hru(iHRU)%dom(jDOM)%var(iLookPROG%DOMarea)%dat(1), 0._rkind)
        enddo
        call wetlandUpdateArea(diagHRU%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarWetlandFullArea)%dat(1), max(availArea, 0._rkind), mparHRU%hru(iHRU)%dom(iDOM), indxHRU%hru(iHRU)%dom(iDOM), &
                               progHRU%hru(iHRU)%dom(iDOM), diagHRU%hru(iHRU)%dom(iDOM), wetChanged, err, cmessage)
        if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
        if(wetChanged) updateLakeArea = .true.
      end associate
    enddo
  enddo

  ! ----- set the area of the reach to the part of its HRU the glacier has left, the rest staying with the HRU's upland --------
  if(allocated(gridData%grid))then
    if(updateGlacArea .or. gruInfo%reachOpen < 0._rkind) gruInfo%reachOpen = max(reachOpenFraction(gruInfo%gridInfo, gridData), 0._rkind) ! the grids change only with the glacier area
    if(gruInfo%reachOpen > 0._rkind)then
      do iHRU=1,gruInfo%hruCount
        do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
          if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=stream) cycle
          associate(DOMarea => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1))
            if(abs(gruInfo%reachOpen*attrHRU%hru(iHRU)%var(iLookATTR%HRUarea) - DOMarea) > 1.e-6_rkind*attrHRU%hru(iHRU)%var(iLookATTR%HRUarea))then
              DOMarea = gruInfo%reachOpen*attrHRU%hru(iHRU)%var(iLookATTR%HRUarea)
              updateLakeArea = .true.
            endif
          end associate
        enddo
      enddo
    endif
  endif

  ! give the upland domain of each HRU the area not taken by the other domains. It keeps its own elevation, slope and aspect; land the
  !  ice leaves joins it at its own elevation, and land ice or water takes goes with its own, within the HRU's elevation range
  ! NOTE: its contour length follows its area, so the length of the slope above the contour stays the same
  if(updateGlacArea .or. updateLakeArea)then
    do iHRU=1,gruInfo%hruCount
      associate(attr => attrHRU%hru(iHRU)%var)
        remaining_area = attr(iLookATTR%HRUarea)
        moved_area = 0._rkind ! land that joined the upland less the land that left it (m2)
        moved_elev = 0._rkind ! the same times its elevation (m3)
        if(updateGlacArea)then
          moved_area = landChange(1,iHRU) - landChange(3,iHRU)
          moved_elev = landChange(2,iHRU) - landChange(4,iHRU)
        endif
        iUpland = 0
        do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
          associate(typeDOM => gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type, &
                    DOMarea => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1), &
                    DOMelev => progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMelev)%dat(1))
            if(typeDOM==upland)then
              iUpland = iDOM
            else
              if(DOMarea>0._rkind) remaining_area = remaining_area - DOMarea
              if((typeDOM==wetland .or. typeDOM==stream) .and. DOMelev/=realMissing)then
                moved_area = moved_area - (max(DOMarea,0._rkind) - aOld(iHRU,iDOM))
                moved_elev = moved_elev - (max(DOMarea,0._rkind) - aOld(iHRU,iDOM))*DOMelev
              endif
            endif
          end associate
        enddo
        if(iUpland==0) cycle
        associate(DOMarea => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMarea)%dat(1), &
                  DOMelev => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMelev)%dat(1), &
                  DOMtan_slope => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMtan_slope)%dat(1), &
                  DOMaspect => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMaspect)%dat(1), &
                  DOMnet_slope => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMnet_slope)%dat(1), &
                  DOMcontourLength => progHRU%hru(iHRU)%dom(iUpland)%var(iLookPROG%DOMcontourLength)%dat(1))
          if(remaining_area>0._rkind)then
            if(aOld(iHRU,iUpland)>0._rkind .and. DOMcontourLength/=realMissing) DOMcontourLength = DOMcontourLength*(remaining_area/aOld(iHRU,iUpland))
            if(aOld(iHRU,iUpland)<=0._rkind .or. DOMelev==realMissing)then ! no upland before: the land the ice left, else the HRU's
              DOMelev          = attr(iLookATTR%elevation)
              if(updateGlacArea)then
                if(landChange(1,iHRU)>0._rkind) DOMelev = landChange(2,iHRU)/landChange(1,iHRU)
              endif
              DOMtan_slope     = attr(iLookATTR%tan_slope)
              DOMaspect        = attr(iLookATTR%aspect)
              DOMnet_slope     = attr(iLookATTR%tan_slope)
              DOMcontourLength = attr(iLookATTR%contourLength)*(remaining_area/attr(iLookATTR%HRUarea))
            elseif(aOld(iHRU,iUpland) + moved_area > 0._rkind)then
              lowElev = DOMelev; highElev = DOMelev
              if(updateGlacArea)then
                lowElev = min(lowElev, landChange(5,iHRU)); highElev = max(highElev, landChange(6,iHRU))
              endif
              DOMelev = min(max((aOld(iHRU,iUpland)*DOMelev + moved_elev)/(aOld(iHRU,iUpland) + moved_area), lowElev), highElev)
            endif
            DOMarea = remaining_area
          else
            DOMarea          = 0._rkind
            DOMelev          = realMissing
            DOMtan_slope     = realMissing
            DOMaspect        = realMissing
            DOMnet_slope     = realMissing
            DOMcontourLength = 0._rkind
          endif
        end associate
      end associate
    enddo ! (looping through HRUs)
  endif ! (if updated glacier or wetland area)
  call areaMove(err, cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
  call areaContent(2, err, cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; endif
  call date_and_time(values=endUpdateArea)
  !$omp atomic update
  elapsedUpdateArea = elapsedUpdateArea + elapsedSec(startUpdateArea,endUpdateArea)

  ! ----- glacier runoff reaches the channel directly, at the freezing point, unless a wetland takes it at the next step ---
  wetOpen = .false.
  do iHRU=1,gruInfo%hruCount
    do iDOM = 1, gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type==wetland .and. progHRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)>0._rkind) wetOpen = .true.
    enddo
  enddo
  associate(bvar => bvarData%var)
    if(.not.wetOpen)then
      bvar(iLookBVAR%averageRoutedRunoff)%dat(1) = bvar(iLookBVAR%averageRoutedRunoff)%dat(1) + bvar(iLookBVAR%glacierRoutedRunoff)%dat(1)
      routedNrgFlux = routedNrgFlux + iden_water*Cp_water*Tfreeze*bvar(iLookBVAR%glacierRoutedRunoff)%dat(1)
    endif
    if(bvar(iLookBVAR%averageRoutedRunoff)%dat(1) > tiny(routedNrgFlux))then
      bvar(iLookBVAR%averageRoutedRunoffTemp)%dat(1) = max(routedNrgFlux/(iden_water*Cp_water*bvar(iLookBVAR%averageRoutedRunoff)%dat(1)), Tfreeze)
    else
      bvar(iLookBVAR%averageRoutedRunoffTemp)%dat(1) = Tfreeze
    endif
  end associate

  deallocate(downIdx,inDegree,hruOrder)

contains

  ! -----------------------------------------------------------------------------------------------------------------------
  ! areaContent: the GRU's water (m3) and heat (J) in snow, soil, canopy and aquifer, ipass 1 before the area update and 2
  ! after it; what the update creates is owed by the runoff (basin__AreaWaterDebt, basin__AreaNrgDebt), the heat from 0 K
  ! -----------------------------------------------------------------------------------------------------------------------
  subroutine areaContent(ipass, err, message)
    integer(i4b), intent(in)  :: ipass
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message
    integer(i4b) :: jH, jD, k, nS, nL, nO, maxD, maxS
    real(rkind)  :: A, snowH, canH, aqH, enth, wSoil, hSoil
    err=0; message='areaContent/'
    if(ipass==1)then
      maxD = maxval(gruInfo%hruInfo(:)%domCount); maxS = 1
      do jH=1,gruInfo%hruCount
        do jD=1,gruInfo%hruInfo(jH)%domCount
          maxS = max(maxS, indxHRU%hru(jH)%dom(jD)%var(iLookINDEX%nSoil)%dat(1))
        enddo
      enddo
      allocate(aOld(gruInfo%hruCount,maxD), swe0(gruInfo%hruCount,maxD), snowH0(gruInfo%hruCount,maxD), snowD0(gruInfo%hruCount,maxD), &
               canL0(gruInfo%hruCount,maxD), canI0(gruInfo%hruCount,maxD), aq0(gruInfo%hruCount,maxD), aqH0(gruInfo%hruCount,maxD), &
               soilW0(maxS,gruInfo%hruCount,maxD), soilH0(maxS,gruInfo%hruCount,maxD))
      aOld = 0._rkind; swe0 = 0._rkind; snowH0 = 0._rkind; snowD0 = 0._rkind; canL0 = 0._rkind; canI0 = 0._rkind; aq0 = 0._rkind; aqH0 = 0._rkind
      soilW0 = 0._rkind; soilH0 = 0._rkind
    endif
    areaW(ipass) = 0._rkind; areaH(ipass) = 0._rkind
    do jH=1,gruInfo%hruCount
      do jD=1,gruInfo%hruInfo(jH)%domCount
        associate(pr => progHRU%hru(jH)%dom(jD)%var, ix => indxHRU%hru(jH)%dom(jD)%var, mp => mparHRU%hru(jH)%dom(jD)%var)
          A = pr(iLookPROG%DOMarea)%dat(1)
          if(ipass==1) aOld(jH,jD) = max(A, 0._rkind)
          nS = ix(iLookINDEX%nSnow)%dat(1); nL = ix(iLookINDEX%nLake)%dat(1); nO = ix(iLookINDEX%nSoil)%dat(1)
          ! snow: layered snow at its enthalpy, snow without a layer as ice at freezing
          if(nS>0)then
            snowH = 0._rkind
            do k=1,nS
              call T2enthTemp_snLaGl(.false., mp(iLookPARAM%snowfrz_scale)%dat(1), pr(iLookPROG%mLayerTemp)%dat(k), pr(iLookPROG%mLayerVolFracWat)%dat(k), enth)
              snowH = snowH + pr(iLookPROG%mLayerDepth)%dat(k)*(enth - iden_ice*LH_fus*pr(iLookPROG%mLayerVolFracIce)%dat(k))
            enddo
          else
            snowH = -LH_fus*pr(iLookPROG%scalarSWE)%dat(1)
          endif
          canH = -LH_fus*pr(iLookPROG%scalarCanopyIce)%dat(1)
          aqH = 0._rkind
          if(pr(iLookPROG%scalarAquiferTemp)%dat(1) > 0._rkind) &
            aqH = iden_water*Cp_water*max(pr(iLookPROG%scalarAquiferStorage)%dat(1),0._rkind)*(pr(iLookPROG%scalarAquiferTemp)%dat(1) - Tfreeze)
          wSoil = 0._rkind; hSoil = 0._rkind
          do k=1,nO
            call soilLayerEnthalpy(model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, k, mparHRU%hru(jH)%dom(jD), &
                                   lookupHRU%hru(jH)%dom(jD), pr(iLookPROG%mLayerTemp)%dat(nS+nL+k), pr(iLookPROG%mLayerMatricHead)%dat(k), &
                                   pr(iLookPROG%mLayerVolFracIce)%dat(nS+nL+k), enth, err, message)
            if(err/=0) return
            wSoil = wSoil + pr(iLookPROG%mLayerDepth)%dat(nS+nL+k)*pr(iLookPROG%mLayerVolFracWat)%dat(nS+nL+k)
            hSoil = hSoil + pr(iLookPROG%mLayerDepth)%dat(nS+nL+k)*enth
            if(ipass==1)then; soilW0(k,jH,jD) = pr(iLookPROG%mLayerVolFracWat)%dat(nS+nL+k); soilH0(k,jH,jD) = enth; endif
          enddo
          if(ipass==1)then
            swe0(jH,jD) = pr(iLookPROG%scalarSWE)%dat(1); snowH0(jH,jD) = snowH; snowD0(jH,jD) = pr(iLookPROG%scalarSnowDepth)%dat(1)
            canL0(jH,jD) = pr(iLookPROG%scalarCanopyLiq)%dat(1); canI0(jH,jD) = pr(iLookPROG%scalarCanopyIce)%dat(1)
            aq0(jH,jD) = max(pr(iLookPROG%scalarAquiferStorage)%dat(1),0._rkind); aqH0(jH,jD) = aqH
          endif
          if(A <= 0._rkind) cycle
          areaW(ipass) = areaW(ipass) + A*((pr(iLookPROG%scalarSWE)%dat(1) + pr(iLookPROG%scalarCanopyLiq)%dat(1) + pr(iLookPROG%scalarCanopyIce)%dat(1))/iden_water &
                                           + wSoil + max(pr(iLookPROG%scalarAquiferStorage)%dat(1),0._rkind))
          areaH(ipass) = areaH(ipass) + A*(snowH + canH + aqH + hSoil)
        end associate
      enddo
    enddo
    if(ipass==2)then
      associate(bv => bvarData%var, totalArea => bvarData%var(iLookBVAR%basin__totalArea)%dat(1))
        bv(iLookBVAR%basin__AreaWaterDebt)%dat(1) = bv(iLookBVAR%basin__AreaWaterDebt)%dat(1) + (areaW(2) - areaW(1))/totalArea
        bv(iLookBVAR%basin__AreaNrgDebt)%dat(1)   = bv(iLookBVAR%basin__AreaNrgDebt)%dat(1) &
                                                    + (areaH(2) - areaH(1) + iden_water*Cp_water*Tfreeze*(areaW(2) - areaW(1)))/totalArea
      end associate
      deallocate(aOld, swe0, snowH0, snowD0, canL0, canI0, aq0, aqH0, soilW0, soilH0)
    endif
  end subroutine areaContent

  ! -----------------------------------------------------------------------------------------------------------------------
  ! areaMove: area an HRU's domain gives up passes to the upland with its snow, soil and canopy water, and area a domain
  ! takes comes from the upland with them; soil passes only between columns with the same layers, ground the ice leaves
  ! starts saturated at freezing and ground it covers gives its soil up (both settled by areaContent through the runoff)
  ! -----------------------------------------------------------------------------------------------------------------------
  subroutine areaMove(err, message)
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message
    integer(i4b) :: jH, jD, iU, k, nSu
    real(rkind)  :: A0, A1, dA, fr, pArea, pM, pD, pCL, pCI, pA, pAH, enth
    real(rkind), allocatable :: pW(:), pE(:), dU(:)
    logical(lgt) :: moved
    err=0; message='areaMove/'
    do jH=1,gruInfo%hruCount
      iU = 0
      do jD=1,gruInfo%hruInfo(jH)%domCount
        if(gruInfo%hruInfo(jH)%domInfo(jD)%dom_type==upland)then; iU = jD; exit; endif
      enddo
      if(iU==0) cycle
      moved = .false.
      do jD=1,gruInfo%hruInfo(jH)%domCount
        if(abs(max(progHRU%hru(jH)%dom(jD)%var(iLookPROG%DOMarea)%dat(1),0._rkind) - aOld(jH,jD)) > 1.e-9_rkind*attrHRU%hru(jH)%var(iLookATTR%HRUarea)) moved = .true.
      enddo
      if(.not.moved) cycle
      associate(pu => progHRU%hru(jH)%dom(iU)%var, xu => indxHRU%hru(jH)%dom(iU)%var)
        nSu = xu(iLookINDEX%nSoil)%dat(1)
        allocate(pW(nSu), pE(nSu), dU(nSu))
        dU = pu(iLookPROG%mLayerDepth)%dat(xu(iLookINDEX%nSnow)%dat(1)+xu(iLookINDEX%nLake)%dat(1)+1:xu(iLookINDEX%nSnow)%dat(1)+xu(iLookINDEX%nLake)%dat(1)+nSu)
        A0 = aOld(jH,iU)
        pArea = A0; pM = A0*swe0(jH,iU); pD = A0*snowD0(jH,iU); pCL = A0*canL0(jH,iU); pCI = A0*canI0(jH,iU); pA = A0*aq0(jH,iU); pAH = A0*aqH0(jH,iU)
        pW = A0*soilW0(1:nSu,jH,iU)*dU; pE = A0*soilH0(1:nSu,jH,iU)*dU
        ! area given up: its snow and canopy water, and its soil or, where the ice left, saturated ground at freezing
        do jD=1,gruInfo%hruInfo(jH)%domCount
          if(jD==iU) cycle
          dA = aOld(jH,jD) - max(progHRU%hru(jH)%dom(jD)%var(iLookPROG%DOMarea)%dat(1),0._rkind)
          if(dA <= 0._rkind) cycle
          pArea = pArea + dA; pM = pM + dA*swe0(jH,jD); pD = pD + dA*snowD0(jH,jD); pCL = pCL + dA*canL0(jH,jD); pCI = pCI + dA*canI0(jH,jD)
          pA = pA + dA*aq0(jH,jD); pAH = pAH + dA*aqH0(jH,jD)
          if(sameSoil(jH,jD,iU))then
            pW = pW + dA*soilW0(1:nSu,jH,jD)*dU; pE = pE + dA*soilH0(1:nSu,jH,jD)*dU
          else
            do k=1,nSu
              call soilLayerEnthalpy(model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, k, mparHRU%hru(jH)%dom(iU), &
                                     lookupHRU%hru(jH)%dom(iU), Tfreeze, 0._rkind, 0._rkind, enth, err, message)
              if(err/=0) return
              pW(k) = pW(k) + dA*mparHRU%hru(jH)%dom(iU)%var(iLookPARAM%theta_sat)%dat(k)*dU(k)
              pE(k) = pE(k) + dA*enth*dU(k)
            enddo
          endif
        enddo
        ! area taken: a share of the pooled snow and, between like columns, soil; ground the ice covers gives its soil up
        do jD=1,gruInfo%hruInfo(jH)%domCount
          if(jD==iU) cycle
          A1 = max(progHRU%hru(jH)%dom(jD)%var(iLookPROG%DOMarea)%dat(1),0._rkind)
          dA = A1 - aOld(jH,jD)
          if(dA <= 0._rkind .or. pArea <= 0._rkind) cycle
          fr = min(dA/pArea, 1._rkind)
          call setSnow(jH, jD, (aOld(jH,jD)*progHRU%hru(jH)%dom(jD)%var(iLookPROG%scalarSWE)%dat(1) + fr*pM)/A1, &
                               (aOld(jH,jD)*progHRU%hru(jH)%dom(jD)%var(iLookPROG%scalarSnowDepth)%dat(1) + fr*pD)/A1, err, message)
          if(err/=0) return
          if(sameSoil(jH,jD,iU))then
            call setSoil(jH, jD, aOld(jH,jD), A1, fr*pW, fr*pE, dU, err, message)
            if(err/=0) return
          endif
          if(hasBucket(jH,jD))then
            call setBucket(jH, jD, aOld(jH,jD)*aq0(jH,jD) + fr*pA, aOld(jH,jD)*aqH0(jH,jD) + fr*pAH, A1)
            pA = pA*(1._rkind-fr); pAH = pAH*(1._rkind-fr)
          endif
          pM = pM*(1._rkind-fr); pD = pD*(1._rkind-fr); pCL = pCL*(1._rkind-fr); pCI = pCI*(1._rkind-fr)
          pW = pW*(1._rkind-fr); pE = pE*(1._rkind-fr); pArea = pArea - dA
        enddo
        ! the upland holds the rest over its new area: snow, soil, canopy water and its aquifer
        A1 = max(pu(iLookPROG%DOMarea)%dat(1),0._rkind)
        if(A1 > 0._rkind)then
          call setSnow(jH, iU, pM/A1, pD/A1, err, message); if(err/=0) return
          call setSoil(jH, iU, 0._rkind, A1, pW, pE, dU, err, message); if(err/=0) return
          pu(iLookPROG%scalarCanopyLiq)%dat(1) = pCL/A1; pu(iLookPROG%scalarCanopyIce)%dat(1) = pCI/A1
          if(hasBucket(jH,iU)) call setBucket(jH, iU, pA, pAH, A1)
        endif
        deallocate(pW, pE, dU)
      end associate
    enddo
  end subroutine areaMove

  ! domain jD has a bucket aquifer
  logical(lgt) function hasBucket(jH, jD)
    integer(i4b), intent(in) :: jH, jD
    hasBucket = model_decisions(iLookDECISIONS%groundwatr)%iDecision == bigBucket .and. &
                indxHRU%hru(jH)%dom(jD)%var(iLookINDEX%nSoil)%dat(1) > 0
  end function hasBucket

  ! bucket of domain jD holding water w (m3) and heat h above freezing (J) over area a (m2)
  subroutine setBucket(jH, jD, w, h, a)
    integer(i4b), intent(in) :: jH, jD
    real(rkind),  intent(in) :: w, h, a
    associate(pr => progHRU%hru(jH)%dom(jD)%var)
      pr(iLookPROG%scalarAquiferStorage)%dat(1) = w/a
      if(w > 0._rkind .and. pr(iLookPROG%scalarAquiferTemp)%dat(1) > 0._rkind) &
        pr(iLookPROG%scalarAquiferTemp)%dat(1) = Tfreeze + h/(iden_water*Cp_water*w)
    end associate
  end subroutine setBucket

  ! soil of domain jD has the layers of domain iU
  logical(lgt) function sameSoil(jH, jD, iU)
    integer(i4b), intent(in) :: jH, jD, iU
    integer(i4b) :: n, oD, oU
    associate(xd => indxHRU%hru(jH)%dom(jD)%var, xu => indxHRU%hru(jH)%dom(iU)%var)
      n = xu(iLookINDEX%nSoil)%dat(1)
      sameSoil = (xd(iLookINDEX%nSoil)%dat(1) == n .and. n > 0)
      if(.not.sameSoil) return
      oD = xd(iLookINDEX%nSnow)%dat(1) + xd(iLookINDEX%nLake)%dat(1); oU = xu(iLookINDEX%nSnow)%dat(1) + xu(iLookINDEX%nLake)%dat(1)
      sameSoil = all(abs(progHRU%hru(jH)%dom(jD)%var(iLookPROG%mLayerDepth)%dat(oD+1:oD+n) - &
                         progHRU%hru(jH)%dom(iU)%var(iLookPROG%mLayerDepth)%dat(oU+1:oU+n)) < 1.e-6_rkind)
    end associate
  end function sameSoil

  ! snow of domain jD set to swe (kg m-2) and depth (m) per unit area: its layers stretched, or snow without a layer
  subroutine setSnow(jH, jD, swe, depth, err, message)
    integer(i4b), intent(in)  :: jH, jD
    real(rkind),  intent(in)  :: swe, depth
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message
    integer(i4b) :: nS
    real(rkind)  :: f
    err=0
    associate(pr => progHRU%hru(jH)%dom(jD)%var)
      nS = indxHRU%hru(jH)%dom(jD)%var(iLookINDEX%nSnow)%dat(1)
      if(nS > 0 .and. pr(iLookPROG%scalarSWE)%dat(1) > 0._rkind)then
        f = max(swe, 1.e-6_rkind)/pr(iLookPROG%scalarSWE)%dat(1) ! a trace, never nothing, so the layering can remove the layers
        pr(iLookPROG%mLayerDepth)%dat(1:nS) = pr(iLookPROG%mLayerDepth)%dat(1:nS)*f
        pr(iLookPROG%scalarSnowDepth)%dat(1) = pr(iLookPROG%scalarSnowDepth)%dat(1)*f
        pr(iLookPROG%scalarSWE)%dat(1) = pr(iLookPROG%scalarSWE)%dat(1)*f
        call calcHeight(indxHRU%hru(jH)%dom(jD), progHRU%hru(jH)%dom(jD), err, message)
      elseif(nS == 0)then
        pr(iLookPROG%scalarSWE)%dat(1) = swe
        pr(iLookPROG%scalarSnowDepth)%dat(1) = depth
      endif
    end associate
  end subroutine setSnow

  ! soil of domain jD: its own over area a0 plus water w (m3) and enthalpy e (J) per layer, over area a1
  subroutine setSoil(jH, jD, a0, a1, w, e, dU, err, message)
    integer(i4b), intent(in)  :: jH, jD
    real(rkind),  intent(in)  :: a0, a1, w(:), e(:), dU(:)
    integer(i4b), intent(out) :: err
    character(*), intent(out) :: message
    integer(i4b) :: k, o
    real(rkind)  :: wat, ent, enth, temp, psi, vW, vL, vI, eT
    err=0
    associate(pr => progHRU%hru(jH)%dom(jD)%var, dg => diagHRU%hru(jH)%dom(jD)%var)
      o = indxHRU%hru(jH)%dom(jD)%var(iLookINDEX%nSnow)%dat(1) + indxHRU%hru(jH)%dom(jD)%var(iLookINDEX%nLake)%dat(1)
      do k=1,size(w)
        enth = 0._rkind
        if(a0 > 0._rkind)then
          call soilLayerEnthalpy(model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, k, mparHRU%hru(jH)%dom(jD), &
                                 lookupHRU%hru(jH)%dom(jD), pr(iLookPROG%mLayerTemp)%dat(o+k), pr(iLookPROG%mLayerMatricHead)%dat(k), &
                                 pr(iLookPROG%mLayerVolFracIce)%dat(o+k), enth, err, message)
          if(err/=0) return
        endif
        wat = (a0*pr(iLookPROG%mLayerVolFracWat)%dat(o+k)*dU(k) + w(k))/(a1*dU(k))
        ent = (a0*enth*dU(k) + e(k))/(a1*dU(k))
        call soilLayerFromEnthalpy(model_decisions(iLookDECISIONS%nrgConserv)%iDecision==enthalpyForm, k, mparHRU%hru(jH)%dom(jD), &
                                   lookupHRU%hru(jH)%dom(jD), wat, ent, pr(iLookPROG%mLayerTemp)%dat(o+k), temp, psi, vW, vL, vI, eT, err, message)
        if(err/=0) return
        pr(iLookPROG%mLayerTemp)%dat(o+k) = temp; pr(iLookPROG%mLayerMatricHead)%dat(k) = psi
        pr(iLookPROG%mLayerVolFracWat)%dat(o+k) = vW; pr(iLookPROG%mLayerVolFracLiq)%dat(o+k) = vL; pr(iLookPROG%mLayerVolFracIce)%dat(o+k) = vI
        pr(iLookPROG%mLayerEnthalpy)%dat(o+k) = ent; dg(iLookDIAG%mLayerEnthTemp)%dat(o+k) = eT
      enddo
    end associate
  end subroutine setSoil

  ! MODFLOW's land-surface seepage on an upland domain, as inflow to its top soil layer (m3 s-1) with its heat relative to freezing (W)
  ! What that layer has no room for over the step runs off (seepRunoff), so a full column cannot return it to the aquifer as recharge.
  ! Without GWE the aquifer holds no heat, so this heat is not conserved; the drivers allow that only without stream temperature.
  subroutine seepIntoSoil(iHRU, iDOM, area)
    integer(i4b), intent(in) :: iHRU, iDOM  ! HRU and domain
    real(rkind),  intent(in) :: area        ! domain area (m2)
    real(rkind)              :: q, temp     ! seepage (m3 s-1) and its temperature (K)
    real(rkind)              :: room        ! empty pore space in the top soil layer (m)
    integer(i4b)             :: iTop        ! index of the top soil layer
    q = mfSurfaceDischarge(gruInfo%hruInfo(iHRU)%hru_ix)*area
    if(q <= 0._rkind) return
    associate(prog => progHRU%hru(iHRU)%dom(iDOM)%var, flux => fluxHRU%hru(iHRU)%dom(iDOM)%var)
      iTop = gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nSnow + gruInfo%hruInfo(iHRU)%domInfo(iDOM)%nLake + 1
      room = max(0._rkind, mparHRU%hru(iHRU)%dom(iDOM)%var(iLookPARAM%theta_sat)%dat(1) - prog(iLookPROG%mLayerVolFracLiq)%dat(iTop) &
                           - prog(iLookPROG%mLayerVolFracIce)%dat(iTop))*prog(iLookPROG%mLayerDepth)%dat(iTop)
      gruInfo%hruInfo(iHRU)%domInfo(iDOM)%seepRunoff = max(0._rkind, q - room*area/data_step)/area
      q = q - gruInfo%hruInfo(iHRU)%domInfo(iDOM)%seepRunoff*area
      if(model_decisions(iLookDECISIONS%gwTemp)%iDecision == aquiferTempState .and. prog(iLookPROG%scalarAquiferTemp)%dat(1) > 0._rkind)then
        temp = prog(iLookPROG%scalarAquiferTemp)%dat(1) ! GWE's temperature at the water table
      else
        temp = max(prog(iLookPROG%mLayerTemp)%dat(size(prog(iLookPROG%mLayerTemp)%dat)), Tfreeze) ! liquid, through the bottom soil layer
      endif
      flux(iLookFLUX%mLayerColumnInflow)%dat(1)    = flux(iLookFLUX%mLayerColumnInflow)%dat(1) + q
      flux(iLookFLUX%mLayerColumnInflowNrg)%dat(1) = flux(iLookFLUX%mLayerColumnInflowNrg)%dat(1) + iden_water*Cp_water*q*(temp - Tfreeze)
    end associate
  end subroutine seepIntoSoil

end subroutine run_oneGRU

end module run_oneGRU_module

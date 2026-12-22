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

module snowLakeSoilGlceNrgFlux_module

! data types
USE nr_type

! data types
USE data_types,only:var_dlength         ! x%var(:)%dat [rkind]
USE data_types,only:var_ilength         ! x%var(:)%dat [i4b]
USE data_types,only:in_type_snowLakeSoilGlceNrgFlux  ! intent(in) arguments for snowLakeSoilGlceNrgFlux
USE data_types,only:io_type_snowLakeSoilGlceNrgFlux  ! intent(inout) arguments for snowLakeSoilGlceNrgFlux
USE data_types,only:out_type_snowLakeSoilGlceNrgFlux ! intent(out) arguments for snowLakeSoilGlceNrgFlux

! physical constants
USE multiconst,only:Tfreeze,     &  ! freezing point of pure water (K)
                    iden_water,  &  ! intrinsic density of water    (kg m-3)
                    Cp_water        ! specific heat of liquid water (J kg-1 K-1)

! missing values
USE globalData,only:integerMissing  ! missing integer
USE globalData,only:realMissing     ! missing real number
USE globalData,only:verySmall       ! a small number

! named variables for snow and soil
USE globalData,only:iname_snow      ! named variables for snow
USE globalData,only:iname_soil      ! named variables for soil
USE globalData,only:iname_glce      ! named variables for glacier ice
USE globalData,only:iname_lake      ! named variables for lake

! horizontal domain types
USE globalData,only:stream          ! stream domain: reach water column with advection from the river network
USE globalData,only:wetland         ! wetland domain: water column with advection from the glacier runoff it takes

! named variables
USE var_lookup,only:iLookPROG       ! named variables for structure elements
USE var_lookup,only:iLookDIAG       ! named variables for structure elements
USE var_lookup,only:iLookFLUX       ! named variables for structure elements
USE var_lookup,only:iLookPARAM      ! named variables for structure elements
USE var_lookup,only:iLookINDEX      ! named variables for structure elements

! model decisions
USE globalData,only:model_decisions ! model decision structure
USE var_lookup,only:iLookDECISIONS  ! named variables for elements of the decision structure

! provide access to look-up values for model decisions
USE mDecisions_module,only:      &
 ! look-up values for method used to compute derivative
 numerical,                      &  ! numerical solution
 analytical,                     &  ! analytical solution
 ! look-up values for choice of boundary conditions for thermodynamics
 prescribedTemp,                 &  ! prescribed temperature
 energyFlux,                     &  ! energy flux
 zeroFlux,                       &  ! zero flux
 prescribedFlux,                 &  ! prescribed flux (geothermal heat flux at the base of the soil)
 ! look-up values for the groundwater parameterization and the deep thermal state
 modflowCpl,                     &  ! coupled to MODFLOW 6
 modLatflow,                     &  ! lateral flow between soil columns, coupled to MODFLOW 6
 aquiferTempState,               &  ! the aquifer temperature, from MODFLOW 6 GWE under coupling
 ! look-up values for the treatment of hyporheic exchange in a stream domain
 hyporheicBed                       ! a fraction of the reach inflow passes through the bed's top layer and back
! -------------------------------------------------------------------------------------------------
implicit none
private
public :: snowLakeSoilGlceNrgFlux

contains
! **********************************************************************************************************
! public subroutine snowLakeSoilGlceNrgFlux: compute energy fluxes and derivatives at layer interfaces
! **********************************************************************************************************
subroutine snowLakeSoilGlceNrgFlux(&
                      ! input: model control, fluxes, trial variables, and  derivatives
                      in_snowLakeSoilGlceNrgFlux,                      & ! intent(in):     model control, fluxes, trial variables, and  derivatives
                      ! input-output: data structures and derivatives
                      mpar_data,                          & ! intent(in):    model parameters
                      indx_data,                          & ! intent(in):    model indices
                      prog_data,                          & ! intent(in):    model prognostic variables for a local HRU
                      diag_data,                          & ! intent(in):    model diagnostic variables for a local HRU
                      flux_data,                          & ! intent(inout): model fluxes for a local HRU
                      io_snowLakeSoilGlceNrgFlux,         & ! intent(inout): derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
                      ! output: fluxes and derivatives at all layer interfaces and error control
                      out_snowLakeSoilGlceNrgFlux)          ! intent(out):   derivatives and error control
  ! -------------------------------------------------------------------------------------------------------------------------------------------------
  implicit none
  ! input: model control, fluxes, trial variables, and  derivatives
  type(in_type_snowLakeSoilGlceNrgFlux),intent(in)     :: in_snowLakeSoilGlceNrgFlux          ! input snowLakeSoilGlceNrgFlux arguments
  ! input-output: data structures
  type(var_dlength),intent(in)            :: mpar_data              ! model parameters
  type(var_ilength),intent(in)            :: indx_data              ! state vector geometry
  type(var_dlength),intent(in)            :: prog_data              ! prognostic variables for a local HRU
  type(var_dlength),intent(in)            :: diag_data              ! diagnostic variables for a local HRU
  type(var_dlength),intent(inout)         :: flux_data              ! model fluxes for a local HRU
  ! input-output: derivatives
  type(io_type_snowLakeSoilGlceNrgFlux),intent(inout)  :: io_snowLakeSoilGlceNrgFlux          ! input-output snowLakeSoilGlceNrgFlux arguments
  ! output: fluxes and derivatives at all layer interfaces
  type(out_type_snowLakeSoilGlceNrgFlux),intent(inout) :: out_snowLakeSoilGlceNrgFlux         ! output snowLakeSoilGlceNrgFlux arguments
  ! ------------------------------------------------------------------------------------------------------------------------------------------------------
  ! local variables
  integer(i4b)                        :: nLayers                    ! number of model layers
  integer(i4b)                        :: iLayer                     ! index of model layers
  integer(i4b)                        :: ixTop                      ! top layer in subroutine call
  integer(i4b)                        :: ixBot                      ! bottom layer in subroutine call
  real(rkind)                         :: qFlux                      ! liquid flux at layer interfaces (m s-1)
  real(rkind)                         :: dz                         ! height difference (m)
  integer(i4b)                        :: iceBase                    ! the interface between the ice or snow over a reach and the water beneath it
  real(rkind)                         :: hIceWater                  ! turbulent heat transfer coefficient from the flowing water to the ice or snow base (W m-2 K-1)
  real(rkind)                         :: hBedIce                    ! the same coefficient from the flowing water to the bed ice beneath it (W m-2 K-1)
  real(rkind)                         :: hSnowRoof                  ! the same coefficient to the upland snow over the reach, times its share of the reach (W m-2 K-1)
  real(rkind),parameter               :: C_wi=1622._rkind           ! Ashton (1986) water-ice coefficient (W s0.8 m-2.6 K-1)
  logical(lgt)                        :: zeroFlux_noThetaBdry       ! flag to denote if zero flux at noThetaChange boundary
  logical(lgt)                        :: aquiferBase                ! prescribed lower temperature is the coupled aquifer's
  real(rkind)                         :: baseTemp                   ! temperature the lower boundary conducts to (K)
  real(rkind)                         :: baseDz                     ! distance from the bottom layer mid-point to baseTemp (m)
  integer(i4b)                        :: bedTop                     ! the interface between a reach's water and its bed
  real(rkind)                         :: hHyp                       ! heat exchanged by the hyporheic flow per unit area and temperature difference (W m-2 K-1)
  real(rkind)                         :: lakeLiqDepth               ! total liquid depth of the lake layers (m)
  real(rkind)                         :: advScale                   ! rho*Cp/(area*liquid depth): converts m3 s-1 K to J m-3 s-1 of water (J m-6 K-1)
  real(rkind)                         :: wetArea                    ! area the inflows of a stream or wetland column spread over (m2)
  real(rkind)                         :: srcPerLiq                  ! energy source per unit volumetric liquid water of a layer (J m-3 s-1)
  ! ------------------------------------------------------------------------------------------------------------------------------------------------------
  ! allocate intent(out) data structure components, reused unless the number of layers changed
  nLayers=indx_data%var(iLookINDEX%nLayers)%dat(1)
  if(allocated(out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux))then
    if(ubound(out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux,1)/=nLayers .or. size(out_snowLakeSoilGlceNrgFlux % mLayerLakeAdvNrgFlux)/=indx_data%var(iLookINDEX%nLake)%dat(1)) &
      deallocate(out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux, out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempAbove, out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempBelow, &
                 out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatAbove, out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatBelow, out_snowLakeSoilGlceNrgFlux % mLayerLakeAdvNrgFlux, &
                 out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dTemp, out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dLiq, out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dDepth)
  end if
  if(.not.allocated(out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux)) allocate(&
    out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux(0:nLayers),                          & ! energy flux at the layer interfaces (W m-2)
    out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempAbove(0:nLayers),                    & ! derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
    out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempBelow(0:nLayers),                    & ! derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
    out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatAbove(0:nLayers),                     & ! derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
    out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatBelow(0:nLayers),                     & ! derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)
    out_snowLakeSoilGlceNrgFlux % mLayerLakeAdvNrgFlux(indx_data%var(iLookINDEX%nLake)%dat(1)),  & ! advective energy source in each lake layer (J m-3 s-1)
    out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dTemp(indx_data%var(iLookINDEX%nLake)%dat(1)),  & ! derivative of the lake advective energy source w.r.t. temperature (J m-3 s-1 K-1)
    out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dLiq(indx_data%var(iLookINDEX%nLake)%dat(1)),   & ! derivative of the lake energy source w.r.t. the layer's liquid water at fixed liquid depth (J m-3 s-1)
    out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dDepth(indx_data%var(iLookINDEX%nLake)%dat(1))) ! derivative of the lake energy source w.r.t. the column liquid depth (J m-4 s-1)
  ! make association of local variables with information in the data structures
  associate(&
    ! input: model control
    scalarSolution             => in_snowLakeSoilGlceNrgFlux % scalarSolution,             & ! intent(in):    flag to denote if implementing the scalar solution
    ! input: fluxes and derivatives at the upper boundary
    groundNetFlux              => in_snowLakeSoilGlceNrgFlux % scalarGroundNetNrgFlux,     & ! intent(in):    net energy flux for the ground surface (W m-2)
    dGroundNetFlux_dGroundTemp => io_snowLakeSoilGlceNrgFlux % dGroundNetFlux_dGroundTemp, & ! intent(inout): derivative in net ground flux w.r.t. ground temperature (W m-2 K-1)
    ! input: liquid water fluxes
    scalarGlceMelt             => in_snowLakeSoilGlceNrgFlux % scalarGlceMelt,             & ! intent(in):    glacier ice melt (m s-1)
    iLayerLiqFluxSnLaGl        => in_snowLakeSoilGlceNrgFlux % iLayerLiqFluxSnLaGl,        & ! intent(in):    liquid flux at the interface of each snow, lake, glce layer (m s-1)
    scalarSurfaceIceMelt       => in_snowLakeSoilGlceNrgFlux % scalarSurfaceIceMelt,       & ! intent(in):    liquid flux at the top of ice layer (m s-1)
    iLayerLiqFluxSoil          => in_snowLakeSoilGlceNrgFlux % iLayerLiqFluxSoil,          & ! intent(in):    liquid flux at the interface of each soil layer (m s-1)
    ! input: trial model state variables
    mLayerTempTrial            => in_snowLakeSoilGlceNrgFlux % mLayerTempTrial,            & ! intent(in):    temperature in each layer at the current iteration (m)
    mLayerVolFracLiqTrial      => in_snowLakeSoilGlceNrgFlux % mLayerVolFracLiqTrial,      & ! intent(in):    volumetric fraction of liquid water in each layer at the current iteration (-)
    ! input: stream domain, reach water fluxes set by the network pass
    domType                    => indx_data%var(iLookINDEX%domType)%dat(1),                & ! intent(in):    horizontal domain type
    DOMarea                    => prog_data%var(iLookPROG%DOMarea)%dat(1),                 & ! intent(in):    area of the domain, the reach planform area for a stream (m2)
    scalarStreamInflow         => flux_data%var(iLookFLUX%scalarStreamInflow)%dat(1),      & ! intent(in):    discharge entering the reach from upstream (m3 s-1)
    scalarStreamInflowTemp     => flux_data%var(iLookFLUX%scalarStreamInflowTemp)%dat(1),  & ! intent(in):    temperature of the upstream inflow (K)
    scalarStreamLatInflow      => flux_data%var(iLookFLUX%scalarStreamLatInflow)%dat(1),   & ! intent(in):    lateral inflow from the local catchment (m3 s-1)
    scalarStreamLatInflowTemp  => flux_data%var(iLookFLUX%scalarStreamLatInflowTemp)%dat(1),&! intent(in):    temperature of the lateral inflow (K)
    scalarStreamSfcInflow      => flux_data%var(iLookFLUX%scalarStreamSfcInflow)%dat(1),   & ! intent(in):    rain plus melt entering the open water column (m s-1)
    scalarStreamSfcInflowTemp  => diag_data%var(iLookDIAG%scalarStreamSfcInflowTemp)%dat(1),&! intent(in):    temperature of the rain plus melt (K)
    scalarStreamDepth          => diag_data%var(iLookDIAG%scalarStreamDepth)%dat(1),        & ! intent(in):    mean depth of the reach water (m)
    scalarStreamVelocity       => diag_data%var(iLookDIAG%scalarStreamVelocity)%dat(1),     & ! intent(in):    reach mean velocity (m s-1)
    scalarStreamWetFrac        => diag_data%var(iLookDIAG%scalarStreamWetFrac)%dat(1),      & ! intent(in):    wetted width of the reach over its full width (-)
    scalarHypTemp              => diag_data%var(iLookDIAG%scalarHypTemp)%dat(1),           & ! intent(in):    temperature of the hyporheic bed layer at the start of the substep (K)
    scalarStreamOutflow        => flux_data%var(iLookFLUX%scalarStreamOutflow)%dat(1),     & ! intent(in):    discharge leaving the reach (m3 s-1)
    scalarStreamBedIce         => prog_data%var(iLookPROG%scalarStreamBedIce)%dat(1),      & ! intent(in):    ice the flow runs over, left on the bed by overflow (kg m-2)
    scalarStreamSnowCover      => diag_data%var(iLookDIAG%scalarStreamSnowCover)%dat(1),   & ! intent(in):    share of the reach under the snow of the upland beside it (-)
    scalarStreamSnowHeat       => flux_data%var(iLookFLUX%scalarStreamSnowHeat)%dat(1),    & ! intent(out):   heat the reach water gives that snow (W m-2)
    scalarStreamBedIceHeat     => flux_data%var(iLookFLUX%scalarStreamBedIceHeat)%dat(1),  & ! intent(out):   heat the reach water gives the bed ice (W m-2)
    scalarStreamFrictionHeat   => flux_data%var(iLookFLUX%scalarStreamFrictionHeat)%dat(1),& ! intent(in):    heat the reach flow dissipates falling through the reach (W m-2)
    hypFrac                    => mpar_data%var(iLookPARAM%hypFrac)%dat(1),                & ! intent(in):    fraction of the reach inflow exchanged with the bed (-)
    ! input: derivatives
    dThermalC_dWatAbove        => in_snowLakeSoilGlceNrgFlux % dThermalC_dWatAbove,  & ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dWatBelow        => in_snowLakeSoilGlceNrgFlux % dThermalC_dWatBelow,  & ! intent(in): derivative in the thermal conductivity w.r.t. water state in the layer above
    dThermalC_dTempAbove       => in_snowLakeSoilGlceNrgFlux % dThermalC_dTempAbove, & ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    dThermalC_dTempBelow       => in_snowLakeSoilGlceNrgFlux % dThermalC_dTempBelow, & ! intent(in): derivative in the thermal conductivity w.r.t. energy state in the layer above
    ! input: boundary conditions
    ix_bcUpprTdyn           => model_decisions(iLookDECISIONS%bcUpprTdyn)%iDecision, & ! intent(in):  method used to calculate the upper boundary condition for thermodynamics
    ix_bcLowrTdyn           => model_decisions(iLookDECISIONS%bcLowrTdyn)%iDecision, & ! intent(in):  method used to calculate the lower boundary condition for thermodynamics
    ix_hyporhTdyn           => model_decisions(iLookDECISIONS%hyporhTdyn)%iDecision, & ! intent(in):  treatment of hyporheic exchange in a stream domain
    ix_groundwatr           => model_decisions(iLookDECISIONS%groundwatr)%iDecision, & ! intent(in):  groundwater parameterization
    ix_gwTemp               => model_decisions(iLookDECISIONS%gwTemp)%iDecision    , & ! intent(in):  temperature of the groundwater reaching the channel
    ! input: coordinate variables
    nSnow                   => indx_data%var(iLookINDEX%nSnow)%dat(1),               & ! intent(in):  number of snow layers
    nLake                   => indx_data%var(iLookINDEX%nLake)%dat(1),               & ! intent(in):  number of lake layers
    nLakeFrz                => indx_data%var(iLookINDEX%nLakeFrz)%dat(1),            & ! intent(in):  number of frozen (ice cover) lake layers at the top of the lake
    nSoil                   => indx_data%var(iLookINDEX%nSoil)%dat(1),               & ! intent(in):  number of soil layers
    nGlce                   => indx_data%var(iLookINDEX%nGlce)%dat(1),               & ! intent(in):  number of glacier ice layers
    noThetaChange           => indx_data%var(iLookINDEX%noThetaChange)%dat(1),       & ! intent(in):  number of layers with no change in total water content (bottom layers)
    layerType               => indx_data%var(iLookINDEX%layerType)%dat,              & ! intent(in):  layer type
    ixLayerState            => indx_data%var(iLookINDEX%ixLayerState)%dat,           & ! intent(in):  list of indices for all model layers
    ixSnLaSoGlNrg           => indx_data%var(iLookINDEX%ixSnLaSoGlNrg)%dat,          & ! intent(in):  index in the state subset for energy state variables in the layer domains
    mLayerDepth             => prog_data%var(iLookPROG%mLayerDepth)%dat,             & ! intent(in):  depth of each layer (m)
    mLayerHeight            => prog_data%var(iLookPROG%mLayerHeight)%dat,            & ! intent(in):  height at the mid-point of each layer (m)
    ! input: thermal properties
    upperBoundTemp          => mpar_data%var(iLookPARAM%upperBoundTemp)%dat(1),      & ! intent(in):  temperature of the upper boundary (K)
    lowerBoundTemp          => mpar_data%var(iLookPARAM%lowerBoundTemp)%dat(1),      & ! intent(in):  temperature of the lower boundary (K)
    lowerBoundNrgFlux       => mpar_data%var(iLookPARAM%lowerBoundNrgFlux)%dat(1),   & ! intent(in):  energy flux at the lower boundary, the geothermal heat flux (W m-2)
    lowerBoundHead          => mpar_data%var(iLookPARAM%lowerBoundHead)%dat(1),      & ! intent(in):  matric head at the base of the soil column, the coupled water table (m)
    scalarAquiferTemp       => prog_data%var(iLookPROG%scalarAquiferTemp)%dat(1),    & ! intent(in):  temperature of the water in the aquifer (K)
    iLayerThermalC          => diag_data%var(iLookDIAG%iLayerThermalC)%dat,          & ! intent(in):  thermal conductivity at the interface of each layer (W m-1 K-1)
    ! output: diagnostic fluxes
    iLayerConductiveFlux => flux_data%var(iLookFLUX%iLayerConductiveFlux)%dat,       & ! intent(out): conductive energy flux at layer interfaces at end of time step (W m-2)
    iLayerAdvectiveFlux  => flux_data%var(iLookFLUX%iLayerAdvectiveFlux)%dat,        & ! intent(out): advective energy flux at layer interfaces at end of time step (W m-2)
    scalarLowerBoundNrgFlux => flux_data%var(iLookFLUX%scalarLowerBoundNrgFlux)%dat(1), & ! intent(out): conductive energy flux across the lower boundary, positive down (W m-2)
    ! output: fluxes and derivatives at all layer interfaces
    iLayerNrgFlux        => out_snowLakeSoilGlceNrgFlux % iLayerNrgFlux,          & ! intent(out): energy flux at the layer interfaces (W m-2)
    dFlux_dTempAbove     => out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempAbove,    & ! intent(out): derivatives in the flux w.r.t. temperature in the layer above (J m-2 s-1 K-1)
    dFlux_dTempBelow     => out_snowLakeSoilGlceNrgFlux % dNrgFlux_dTempBelow,    & ! intent(out): derivatives in the flux w.r.t. temperature in the layer below (J m-2 s-1 K-1)
    dFlux_dWatAbove      => out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatAbove,     & ! intent(out): derivatives in the flux w.r.t. water state in the layer above (J m-2 s-1 K-1)
    dFlux_dWatBelow      => out_snowLakeSoilGlceNrgFlux % dNrgFlux_dWatBelow,     & ! intent(out): derivatives in the flux w.r.t. water state in the layer below (J m-2 s-1 K-1)
    mLayerLakeAdvNrgFlux => out_snowLakeSoilGlceNrgFlux % mLayerLakeAdvNrgFlux,   & ! intent(out): advective energy source in each lake layer (J m-3 s-1)
    dLakeAdvNrgFlux_dTemp=> out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dTemp,  & ! intent(out): derivative of the lake advective energy source w.r.t. temperature (J m-3 s-1 K-1)
    dLakeAdvNrgFlux_dLiq => out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dLiq,   & ! intent(out): derivative of the lake energy source w.r.t. the layer's liquid water at fixed liquid depth
    dLakeAdvNrgFlux_dDepth=> out_snowLakeSoilGlceNrgFlux % dLakeAdvNrgFlux_dDepth, & ! intent(out): derivative of the lake energy source w.r.t. the column liquid depth
    ! output: error control
    err                  => out_snowLakeSoilGlceNrgFlux % err,                    & ! intent(out): error code
    message              => out_snowLakeSoilGlceNrgFlux % cmessage                & ! intent(out): error message
    )  ! end association of local variables with information in the data structures
    ! ------------------------------------------------------------------------------------------------------------------------------------------------------
    ! initialize error control
    err=0; message='snowLakeSoilGlceNrgFlux/'

    ! conductive flux is missing at the upper boundary
    iLayerConductiveFlux(0) = realMissing
    iLayerAdvectiveFlux(:)  = 0._rkind     ! set in the soil once the soil water fluxes are known

    ! get the indices for the layers
    if (scalarSolution) then
      ixTop = ixLayerState(findloc(ixSnLaSoGlNrg/=integerMissing, .true., 1)) ! first layer with an energy state in the subset
      ixBot = ixTop
    else
      ixTop = 1
      ixBot = nLayers
    end if

    ! a prescribed temperature under MODFLOW GWE is the aquifer's, reached at the water table when it lies below the column
    aquiferBase = ix_bcLowrTdyn==prescribedTemp .and. ix_gwTemp==aquiferTempState .and. &
                  (ix_groundwatr==modflowCpl .or. ix_groundwatr==modLatflow)
    baseTemp = lowerBoundTemp
    baseDz   = mLayerDepth(nLayers)*0.5_rkind
    if(aquiferBase)then
      baseTemp = scalarAquiferTemp
      baseDz   = baseDz + max(0._rkind, -lowerBoundHead)
    end if

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the conductive fluxes at layer interfaces *****
    ! -------------------------------------------------------------------------------------------------------------------------
    zeroFlux_noThetaBdry = .false.
    if(nGlce>0)then ! check if liquid flux at the top of glacier ice (m s-1) for melting ice
      if (scalarGlceMelt < 0._rkind) zeroFlux_noThetaBdry = .true.
    end if
    ! under ice or snow the flowing water gives its heat above freezing to the base, which melts, h = C_wi*U^0.8/D^0.2 (Ashton, 1986)
    iceBase = integerMissing; hIceWater = 0._rkind
    if(domType==stream .and. nSnow+nLakeFrz>0 .and. nLakeFrz<nLake .and. scalarStreamDepth>0._rkind .and. scalarStreamVelocity>0._rkind)then
      iceBase   = nSnow + nLakeFrz
      hIceWater = C_wi*scalarStreamVelocity**0.8_rkind/scalarStreamDepth**0.2_rkind
    end if
    ! the water over bed ice gives it its heat above freezing the same way, with the bed ice at freezing; once the flow has cut
    ! down to the gravel it touches the ice along its banks only, 2*D/W of the area, with the wetted width W = Q/(U*D)
    hBedIce = 0._rkind
    if(domType==stream .and. scalarStreamBedIce>0._rkind .and. scalarStreamDepth>0._rkind .and. scalarStreamVelocity>0._rkind) &
      hBedIce = C_wi*scalarStreamVelocity**0.8_rkind/scalarStreamDepth**0.2_rkind &
                *min(1._rkind, 2._rkind*scalarStreamVelocity*scalarStreamDepth**2/max(scalarStreamOutflow, verySmall))
    ! the upland snow over a narrow reach takes heat the same way, over the share of the water it covers
    hSnowRoof = 0._rkind
    if(domType==stream)then
      if(scalarStreamSnowCover>0._rkind .and. scalarStreamDepth>0._rkind .and. scalarStreamVelocity>0._rkind) &
        hSnowRoof = scalarStreamSnowCover*C_wi*scalarStreamVelocity**0.8_rkind/scalarStreamDepth**0.2_rkind
    end if
    ! hyporheic flow enters a thawed bed at the water's temperature and returns at the bed's, rho*c*q*(T_water - T_bed) down
    bedTop = integerMissing; hHyp = 0._rkind
    if(domType==stream .and. ix_hyporhTdyn==hyporheicBed .and. nLakeFrz<nLake .and. nSoil>0 .and. DOMarea>0._rkind .and. scalarHypTemp>Tfreeze)then
      bedTop = nSnow + nLake
      hHyp   = iden_water*Cp_water*hypFrac*max(scalarStreamInflow + scalarStreamLatInflow, 0._rkind)/DOMarea
    end if
    do iLayer=ixTop,ixBot
      if(iLayer==nLayers-noThetaChange .and. zeroFlux_noThetaBdry)then
        iLayerConductiveFlux(iLayer) = 0._rkind ! all melt energy absorbed in top layers of glacier ice, note the flux is from the end of the previous time step
      elseif (iLayer==nLayers) then ! lower boundary fluxes -- positive downwards 
      ! flux depends on the type of lower boundary condition
        select case(ix_bcLowrTdyn) ! identify the lower boundary condition for thermodynamics
          case(prescribedTemp)
            if(aquiferBase .and. domType==stream)then
              iLayerConductiveFlux(iLayer) = 0._rkind ! a reach has no GWE cell beneath it
            else
              iLayerConductiveFlux(iLayer) = -iLayerThermalC(iLayer)*(baseTemp - mLayerTempTrial(iLayer))/baseDz
            end if
          case(zeroFlux);       iLayerConductiveFlux(iLayer) = 0._rkind
          ! geothermal heat enters from below, so it is negative here, and only under a soil column
          case(prescribedFlux)
            if(layerType(iLayer)==iname_soil)then
              iLayerConductiveFlux(iLayer) = -lowerBoundNrgFlux
            else
              iLayerConductiveFlux(iLayer) = 0._rkind
            end if
        end select  ! identifying the lower boundary condition for thermodynamics
      else ! domain boundary fluxes -- positive downwards
        iLayerConductiveFlux(iLayer)  = -iLayerThermalC(iLayer)*(mLayerTempTrial(iLayer+1) - mLayerTempTrial(iLayer)) / &
                                        (mLayerHeight(iLayer+1) - mLayerHeight(iLayer))
        if(iLayer==iceBase .and. mLayerTempTrial(iLayer+1)>Tfreeze) &
          iLayerConductiveFlux(iLayer) = iLayerConductiveFlux(iLayer) - hIceWater*(mLayerTempTrial(iLayer+1) - Tfreeze)
        if(iLayer==bedTop) iLayerConductiveFlux(iLayer) = iLayerConductiveFlux(iLayer) + hHyp*(mLayerTempTrial(iLayer) - mLayerTempTrial(iLayer+1))
      end if ! the type of layer
    end do  ! end looping through layers
    if(ixBot==nLayers) scalarLowerBoundNrgFlux = iLayerConductiveFlux(nLayers)

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the total fluxes at layer interfaces *****
    ! -------------------------------------------------------------------------------------------------------------------------
    ! NOTE: heat carried by water is added in computFlux once the water fluxes are known; meltwater in snow and ice is at freezing and carries none
    iLayerNrgFlux(0)           = groundNetFlux ! from vegNrgFlux module
    iLayerNrgFlux(ixTop:ixBot) = iLayerConductiveFlux(ixTop:ixBot)

    ! -------------------------------------------------------------------------------------------------------------------------
    ! ***** compute the advective energy source in the lake layers of a stream *****
    ! -------------------------------------------------------------------------------------------------------------------------
    ! a well-mixed column (Wanders et al. 2019, after van Beek et al. 2012), each inflow as theta_i*rho_w*c_p*Q*(T_in - T_i)/(A*h_liq) per unit layer volume
    ! plus the heat friction dissipates as the flow falls through the reach, spread the same way
    ! the ice cover, the top nLakeFrz lake layers, takes no part
    if(nLake>0)then
      mLayerLakeAdvNrgFlux(:)   = 0._rkind
      if(domType==stream)then; scalarStreamBedIceHeat = 0._rkind; scalarStreamSnowHeat = 0._rkind; end if
      dLakeAdvNrgFlux_dTemp(:)  = 0._rkind
      dLakeAdvNrgFlux_dLiq(:)   = 0._rkind
      dLakeAdvNrgFlux_dDepth(:) = 0._rkind
      if(domType==stream .or. domType==wetland)then
        lakeLiqDepth = sum(mLayerDepth(nSnow+nLakeFrz+1:nSnow+nLake)*mLayerVolFracLiqTrial(nSnow+nLakeFrz+1:nSnow+nLake))
        ! a reach's inflows spread over its wetted width only, the water it has at that flow
        wetArea = DOMarea
        if(domType==stream .and. scalarStreamWetFrac > 0._rkind .and. scalarStreamWetFrac < 1._rkind) wetArea = DOMarea*scalarStreamWetFrac
        if(lakeLiqDepth > verySmall .and. wetArea > 0._rkind)then
          advScale = Cp_water*iden_water/(wetArea*lakeLiqDepth)
          ! bed ice takes h*(T - Tfreeze) per unit area from the mixed water, shared by the liquid of each layer
          if(hBedIce > 0._rkind) scalarStreamBedIceHeat = hBedIce*sum(mLayerDepth(nSnow+nLakeFrz+1:nSnow+nLake)*mLayerVolFracLiqTrial(nSnow+nLakeFrz+1:nSnow+nLake) &
                                                                      *max(mLayerTempTrial(nSnow+nLakeFrz+1:nSnow+nLake) - Tfreeze, 0._rkind))/lakeLiqDepth
          if(hSnowRoof > 0._rkind) scalarStreamSnowHeat = hSnowRoof*sum(mLayerDepth(nSnow+nLakeFrz+1:nSnow+nLake)*mLayerVolFracLiqTrial(nSnow+nLakeFrz+1:nSnow+nLake) &
                                                                        *max(mLayerTempTrial(nSnow+nLakeFrz+1:nSnow+nLake) - Tfreeze, 0._rkind))/lakeLiqDepth
          do iLayer=nSnow+nLakeFrz+1,nSnow+nLake
            if(iLayer<ixTop .or. iLayer>ixBot) cycle ! scalar solution: only the layer being solved
            srcPerLiq = advScale*( scalarStreamInflow   *(scalarStreamInflowTemp    - mLayerTempTrial(iLayer)) &
                                 + scalarStreamLatInflow*(scalarStreamLatInflowTemp - mLayerTempTrial(iLayer)) &
                                 + scalarStreamSfcInflow*wetArea*(scalarStreamSfcInflowTemp - mLayerTempTrial(iLayer)) ) &
                      + scalarStreamFrictionHeat/lakeLiqDepth &
                      - (hBedIce + hSnowRoof)*max(mLayerTempTrial(iLayer) - Tfreeze, 0._rkind)/lakeLiqDepth
            mLayerLakeAdvNrgFlux(iLayer-nSnow)   = mLayerVolFracLiqTrial(iLayer)*srcPerLiq
            dLakeAdvNrgFlux_dTemp(iLayer-nSnow)  = -mLayerVolFracLiqTrial(iLayer)*advScale*(scalarStreamInflow + scalarStreamLatInflow + scalarStreamSfcInflow*wetArea)
            if(mLayerTempTrial(iLayer) > Tfreeze) dLakeAdvNrgFlux_dTemp(iLayer-nSnow) = dLakeAdvNrgFlux_dTemp(iLayer-nSnow) &
                                                                                         - mLayerVolFracLiqTrial(iLayer)*(hBedIce + hSnowRoof)/lakeLiqDepth
            ! the source also depends on the liquid water, directly and through the liquid depth it is spread over
            dLakeAdvNrgFlux_dLiq(iLayer-nSnow)   = srcPerLiq
            dLakeAdvNrgFlux_dDepth(iLayer-nSnow) = -mLayerLakeAdvNrgFlux(iLayer-nSnow)/lakeLiqDepth
          end do
        end if
      end if
    end if

    ! -------------------------------------------------------------------------------------------------------------------
    ! ***** compute the derivative in fluxes at layer interfaces w.r.t state in the layer above and the layer below *****
    ! -------------------------------------------------------------------------------------------------------------------

    ! initialize un-used elements
    ! ***** the upper boundary
    dFlux_dTempAbove(0) = 0._rkind ! this will be in canopy
    dFlux_dWatAbove(0) = 0._rkind ! this will be in canopy

    ! ***** the lower boundary
    dFlux_dTempBelow(nLayers) = -huge(lowerBoundTemp)  ! don't expect this to be used, so deliberately set to a ridiculous value to cause problems
    dFlux_dWatBelow(nLayers) = -huge(lowerBoundTemp)  ! don't expect this to be used, so deliberately set to a ridiculous value to cause problems

    ! ***** the upper boundary, always do
    select case(ix_bcUpprTdyn)

      ! * prescribed temperature at the upper boundary
      case(prescribedTemp)
        dz = mLayerHeight(1)*0.5_rkind
        dFlux_dWatBelow(0)  = -dThermalC_dWatBelow(0) * ( mLayerTempTrial(1) - upperBoundTemp )/dz
        dFlux_dTempBelow(0) = -dThermalC_dTempBelow(0) * ( mLayerTempTrial(1) - upperBoundTemp )/dz - iLayerThermalC(0)/dz

      ! * zero flux at the upper boundary
      case(zeroFlux)
        dFlux_dWatBelow(0) = 0._rkind
        dFlux_dTempBelow(0) = 0._rkind

      ! * compute flux inside vegetation energy flux routine, use here
      case(energyFlux)
        dFlux_dWatBelow(0) = 0._rkind
        dFlux_dTempBelow(0) = dGroundNetFlux_dGroundTemp

      case default; err=20; message=trim(message)//'unable to identify upper boundary condition for thermodynamics'; return

    end select  ! end identifying the upper boundary condition for thermodynamics
    dGroundNetFlux_dGroundTemp = dFlux_dTempBelow(0) ! may need this in vegNrgFlux

    ! loop through INTERFACES...
    do iLayer=ixTop,ixBot
      if(iLayer==nLayers-noThetaChange .and. zeroFlux_noThetaBdry)then
        dFlux_dWatAbove(iLayer)  = 0._rkind 
        dFlux_dTempAbove(iLayer) = 0._rkind
        dFlux_dWatBelow(iLayer)  = 0._rkind
        dFlux_dTempBelow(iLayer) = 0._rkind
      ! ***** the lower boundary
      elseif (iLayer==nLayers) then  ! if lower boundary
        ! identify the lower boundary condition
        select case(ix_bcLowrTdyn) ! prescribed temperature at the lower boundary
          case(prescribedTemp)
            if(aquiferBase .and. domType==stream)then
              dFlux_dWatAbove(iLayer)  = 0._rkind
              dFlux_dTempAbove(iLayer) = 0._rkind
            else
              dFlux_dWatAbove(iLayer)  = -dThermalC_dWatAbove(iLayer) * ( baseTemp - mLayerTempTrial(iLayer) )/baseDz
              dFlux_dTempAbove(iLayer) = -dThermalC_dTempAbove(iLayer) * ( baseTemp - mLayerTempTrial(iLayer) )/baseDz + iLayerThermalC(iLayer)/baseDz
            end if
          case(zeroFlux,prescribedFlux)  ! zero flux, or a prescribed (geothermal) flux: neither depends on the state
            dFlux_dWatAbove(iLayer) = 0._rkind
            dFlux_dTempAbove(iLayer) = 0._rkind
          case default; err=20; message=trim(message)//'unable to identify lower boundary condition for thermodynamics'; return
        end select  ! end identifying the lower boundary condition for thermodynamics
      ! ***** internal layers
      else
        dz = (mLayerHeight(iLayer+1) - mLayerHeight(iLayer))
        dFlux_dWatAbove(iLayer)  = -dThermalC_dWatAbove(iLayer) * ( mLayerTempTrial(iLayer+1) - mLayerTempTrial(iLayer) )/dz
        dFlux_dWatBelow(iLayer)  = -dThermalC_dWatBelow(iLayer) * ( mLayerTempTrial(iLayer+1) - mLayerTempTrial(iLayer) )/dz
        dFlux_dTempAbove(iLayer) = -dThermalC_dTempAbove(iLayer) * ( mLayerTempTrial(iLayer+1) - mLayerTempTrial(iLayer) )/dz + iLayerThermalC(iLayer)/dz
        dFlux_dTempBelow(iLayer) = -dThermalC_dTempBelow(iLayer) * ( mLayerTempTrial(iLayer+1) - mLayerTempTrial(iLayer) )/dz - iLayerThermalC(iLayer)/dz
        if(iLayer==iceBase .and. mLayerTempTrial(iLayer+1)>Tfreeze) dFlux_dTempBelow(iLayer) = dFlux_dTempBelow(iLayer) - hIceWater
        if(iLayer==bedTop)then
          dFlux_dTempAbove(iLayer) = dFlux_dTempAbove(iLayer) + hHyp
          dFlux_dTempBelow(iLayer) = dFlux_dTempBelow(iLayer) - hHyp
        end if
      end if  ! type of layer (upper, internal, or lower)
    end do  ! end looping through layers

  end associate ! end association of local variables with information in the data structures

end subroutine snowLakeSoilGlceNrgFlux

end module snowLakeSoilGlceNrgFlux_module


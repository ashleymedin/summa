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

module lakeIceCover_module
! The ice cover on the mixed water of a lake or stream (van Beek et al., 2012; Wanders et al., 2019). The top nLakeFrz
! lake layers are ice and the rest water; layerDivide and layerMerge never touch them.

USE nr_type
USE data_types,only:var_ilength,var_dlength,var_info ! data vectors with variable length dimension, and metadata
USE multiconst,only:Tfreeze,iden_ice,iden_water,Cp_ice,Cp_water,LH_fus ! physical constants
USE globalData,only:realMissing,integerMissing       ! missing values
USE globalData,only:iname_lake                       ! named variable for lake layers
USE globalData,only:iceResidWaterFrac                ! residual volumetric liquid water content in ice (-)
USE globalData,only:nLakeIceLayers_poss              ! number of ice cover layers a lake can grow
USE globalData,only:verySmall                        ! a small number
USE globalData,only:icefrz_mult                      ! freezing curve scaling factor multiplier of snow to ice
USE globalData,only:wetland                          ! horizontal domain type for a wetland
USE globalData,only:stream                           ! horizontal domain type for a stream reach
USE wetlandArea_module,only:wetMinLiquid             ! water depth a wetland keeps, liquid or ice (m)
USE wetlandArea_module,only:wetlandSill              ! mean depth of a wetland's water at its outlet (m)
USE layerMerge_module,only:rmLyAllVars                ! remove a layer from the data structures
USE globalData,only:prog_meta,diag_meta,flux_meta,indx_meta ! metadata, to resize the data structures
USE var_lookup,only:iLookPROG,iLookDIAG,iLookFLUX,iLookINDEX,iLookPARAM,iLookVarType ! named variables
USE snow_utils_module,only:isWhiteIce               ! a lake ice cover layer with air in it is white ice

implicit none
private
public::lakeIceCover
public::lakeIceRunIn
real(rkind),parameter :: floodSnowMax=0.99_rkind    ! share of the bottom snow layer one flooding takes, leaving the rest to layerMerge (-)
real(rkind),parameter :: floodSnowMin=1.e-3_rkind   ! flooded snow mass below which no white ice forms (kg m-2)
real(rkind),parameter :: overflowCold=0.5_rkind    ! coldest a cover layer can be and still go to the bed in an overflow (K below freezing)
real(rkind),parameter :: bankFastCoef=44._rkind    ! widest reach a cover 1 m thick stays fast to both banks of, a fit to Beltaos (2003) Fig. 2 (m)
real(rkind),parameter :: bankFastExp=0.75_rkind    ! exponent of that width on the cover's thickness in m (-)

contains

! ************************************************************************************************
! public subroutine lakeIceCover: move ice between the water and its cover, once per outer step
!   The cover is at most one layer of white ice, grown at its top, over one of black ice, grown at its base.
!   Black ice has no air, so its mass sets its depth and the expansion on freezing happens here, not in the solver;
!   white ice keeps its depth and the air its slush froze around (isWhiteIce).
! ************************************************************************************************
subroutine lakeIceCover(forceBreakup,mpar_data,indx_data,prog_data,diag_data,flux_data,modifiedLayers,floodSnow,iceRun,err,message)
  USE var_derive_module,only:calcHeight   ! compute the height at layer interfaces and layer mid-points
  implicit none
  logical(lgt),intent(in)         :: forceBreakup    ! flag to return the ice cover to the water whatever its thickness
  type(var_dlength),intent(in)    :: mpar_data       ! model parameters
  type(var_ilength),intent(inout) :: indx_data       ! model indices
  type(var_dlength),intent(inout) :: prog_data       ! model prognostic variables
  type(var_dlength),intent(inout) :: diag_data       ! model diagnostic variables
  type(var_dlength),intent(inout) :: flux_data       ! model fluxes
  logical(lgt),intent(out)        :: modifiedLayers  ! flag to denote that the layers were modified
  real(rkind),intent(out)         :: floodSnow       ! snow that left the snowpack for the water: flooded into white ice or run off with the cover (kg m-2)
  real(rkind),intent(out)         :: iceRun          ! ice of a broken stream cover leaving with the outflow, at freezing (kg m-2)
  integer(i4b),intent(out)        :: err             ! error code
  character(*),intent(out)        :: message         ! error message
  ! local variables
  character(len=256)              :: cmessage        ! error message of downwind routine
  integer(i4b)                    :: nSnow,nLake,nSoil,nGlce,nLayers,nLakeFrz ! layer counts
  integer(i4b)                    :: ixWat           ! index of the top water layer
  integer(i4b)                    :: iLayer          ! layer index
  integer(i4b)                    :: ixIce           ! index of the bottom ice layer (the one in contact with the water)
  real(rkind)                     :: massIce         ! ice mass moving between the water and the cover (kg m-2)
  real(rkind)                     :: massLiq         ! liquid mass moving with it (kg m-2)
  real(rkind)                     :: depthIce        ! thickness the ice takes at ice density (m)
  real(rkind)                     :: massIceCover    ! ice mass of the cover (kg m-2)
  real(rkind)                     :: massLiqCover    ! liquid mass of the cover (kg m-2)
  real(rkind)                     :: massLiqWat      ! liquid mass of the water layers (kg m-2)
  real(rkind)                     :: massIceWat      ! ice mass of the water layers (kg m-2)
  real(rkind)                     :: tempWat         ! liquid-weighted temperature of the water layers (K)
  real(rkind)                     :: depthWat        ! total depth of the water layers (m)
  logical(lgt)                    :: mixWat          ! flag to mix the ice and liquid over the water layers
  real(rkind)                     :: depthNew        ! updated layer depth (m)
  real(rkind)                     :: minMassIce      ! ice mass of a cover at the minimum thickness (kg m-2)
  real(rkind)                     :: keepIce         ! ice mass a wetland's water layers keep (kg m-2)
  logical(lgt)                    :: isWetland       ! flag for a wetland domain
  logical(lgt)                    :: newLayer        ! flag to grow a new black ice layer beneath the cover
  integer(i4b)                    :: ixTop           ! index of the top cover layer
  real(rkind)                     :: rhoWhite        ! density of white ice (kg m-3)
  real(rkind)                     :: rhoSnow         ! bulk density of the bottom snow layer (kg m-3)
  real(rkind)                     :: massSnowLyr     ! mass of the bottom snow layer (kg m-2)
  real(rkind)                     :: freeboard       ! height of the cover top above the water line (m)
  logical(lgt)                    :: grounded        ! flag for a cover held up by the bed or both banks
  real(rkind)                     :: massFlood       ! snow mass that floods (kg m-2)
  real(rkind)                     :: massFill        ! lake water that fills the flooded snow (kg m-2)
  real(rkind)                     :: availFill       ! lake water the flooding can take (kg m-2)
  real(rkind)                     :: iceSlush        ! ice mass of the slush and the white ice it joins (kg m-2)
  real(rkind)                     :: liqSlush        ! liquid mass of the slush and the white ice it joins (kg m-2)
  real(rkind)                     :: coldSlush       ! energy to bring them to the freezing point, liquid at 0 C (J m-2)
  real(rkind)                     :: frzSlush        ! liquid the cold content freezes (kg m-2)
  real(rkind)                     :: tempSlush       ! temperature of the white ice layer (K)
  real(rkind)                     :: depthWhite      ! depth of the white ice layer (m)
  real(rkind)                     :: coverWat        ! water the cover holds, ice and liquid, as liquid water depth (m)
  real(rkind)                     :: coldCover       ! energy to bring the cover to freezing (J m-2)
  real(rkind)                     :: frzBed          ! water the cover's cold content freezes onto it as it leaves the layers (kg m-2)
  real(rkind)                     :: coldSnow        ! energy to bring the snow layers on the cover to freezing (J m-2)
  real(rkind)                     :: frzSnow         ! water the snow's cold content freezes onto an ice run (kg m-2)
  real(rkind)                     :: massIceSnow     ! ice mass of the snow layers (kg m-2)
  real(rkind)                     :: massLiqSnow     ! liquid mass of the snow layers (kg m-2)
  real(rkind)                     :: iceThick        ! thickness of the cover (m)
  real(rkind)                     :: stageRise       ! rise of the stage since freeze-up from the change in flow (m)
  logical(lgt)                    :: isStream        ! flag for a stream domain
  logical(lgt)                    :: toBed           ! flag for a grounded cover that goes to the bed under the flow
  logical(lgt)                    :: toRun           ! flag for a floating cover that breaks up and runs downstream
  ! ----------------------------------------------------------------------------------------------------------------
  err=0; message='lakeIceCover/'
  modifiedLayers = .false.
  floodSnow = 0._rkind
  iceRun    = 0._rkind

  ! NOTE: the layer vectors are reallocated when a layer is added or removed, so they are referenced through the
  !       data structure rather than through an associate block
  nSnow    = indx_data%var(iLookINDEX%nSnow)%dat(1)
  nLake    = indx_data%var(iLookINDEX%nLake)%dat(1)
  nSoil    = indx_data%var(iLookINDEX%nSoil)%dat(1)
  nGlce    = indx_data%var(iLookINDEX%nGlce)%dat(1)
  nLayers  = indx_data%var(iLookINDEX%nLayers)%dat(1)
  nLakeFrz = indx_data%var(iLookINDEX%nLakeFrz)%dat(1)
  if(nLake==0) return
  if(nLakeFrz >= nLake)then; err=20; message=trim(message)//'the lake has no water layer beneath its ice'; return; end if

  ! minimum ice cover mass is sized for the minimum thickness at ice density, with no liquid
  minMassIce = mpar_data%var(iLookPARAM%lakeIceMinThick)%dat(1)*iden_ice*(1._rkind - iceResidWaterFrac)

  ! ***** a stream cover leaves the layers at freezing, its cold content freezing water onto it:
  !   overflow puts a grounded one fast to its banks, with no snow layers and warmed to near freezing, on the bed as scalarStreamBedIce, melted by
  !   the open water above; mechanical breakup sends a floating one downstream as an ice run, once more flow has
  !   raised the stage streamBreakupRatio ice thicknesses since freeze-up (Beltaos, 2003, eq 8), with any snow layers on it: their
  !   ice joins the run, their liquid the water, and their cold content freezes water too
  isStream = indx_data%var(iLookINDEX%domType)%dat(1)==stream
  if(nLakeFrz > 0 .and. isStream)then
    coverWat = 0._rkind; coldCover = 0._rkind; iceThick = 0._rkind; coldSnow = 0._rkind
    do iLayer=nSnow+1,nSnow+nLakeFrz
      coverWat  = coverWat + depth(iLayer)*(ice(iLayer)*iden_ice + liq(iLayer)*iden_water)/iden_water
      coldCover = coldCover + Cp_ice*depth(iLayer)*ice(iLayer)*iden_ice*max(Tfreeze - temp(iLayer), 0._rkind)
      iceThick  = iceThick + depth(iLayer)
    end do
    do iLayer=1,nSnow
      coldSnow = coldSnow + Cp_ice*depth(iLayer)*ice(iLayer)*iden_ice*max(Tfreeze - temp(iLayer), 0._rkind)
    end do
    ixWat = nSnow + nLakeFrz + 1
    massLiqWat = 0._rkind; tempWat = 0._rkind
    do iLayer=ixWat,nSnow+nLake
      massLiqWat = massLiqWat + depth(iLayer)*liq(iLayer)*iden_water
      tempWat    = tempWat    + depth(iLayer)*liq(iLayer)*iden_water*temp(iLayer)
    end do
    if(massLiqWat > verySmall) tempWat = tempWat/massLiqWat
    ! the cold content freezes water from beneath, which leaves its heat above freezing to the ice as well
    frzBed = coldCover/(LH_fus + Cp_water*max(tempWat - Tfreeze, 0._rkind))
    frzSnow = coldSnow/(LH_fus + Cp_water*max(tempWat - Tfreeze, 0._rkind))
    associate(flowDepth => diag_data%var(iLookDIAG%scalarStreamDepth)%dat(1), minDepth => mpar_data%var(iLookPARAM%streamMinDepth)%dat(1), &
              frzFlow => prog_data%var(iLookPROG%scalarStreamFrzFlow)%dat(1), outflow => flux_data%var(iLookFLUX%scalarStreamOutflow)%dat(1), &
              breakupRatio => mpar_data%var(iLookPARAM%streamBreakupRatio)%dat(1), reachWidth => diag_data%var(iLookDIAG%scalarStreamWidth)%dat(1), &
              jamIce => prog_data%var(iLookPROG%scalarStreamJamIce)%dat(1))
      ! a wider cover cracks along both banks and floats on the flow; ice jammed under it is not fast to them
      toBed = nSnow == 0 .and. reachWidth < bankFastCoef*max(iceThick - jamIce/iden_ice, 0._rkind)**bankFastExp .and. &
              flowDepth > minDepth .and. coverWat >= flowDepth .and. &
              all(prog_data%var(iLookPROG%mLayerTemp)%dat(nSnow+1:nSnow+nLakeFrz) >= Tfreeze - overflowCold)
      ! the stage rise is that of the flow alone, both flows at Manning depth under the present cover, so its friction adds none
      stageRise = 0._rkind
      if(frzFlow >= 0._rkind .and. outflow > frzFlow) stageRise = flowDepth*(1._rkind - (frzFlow/outflow)**0.6_rkind)
      toRun = breakupRatio >= 0._rkind .and. stageRise > 0._rkind .and. coverWat < flowDepth .and. stageRise >= breakupRatio*iceThick
      if(toRun) frzBed = frzBed + frzSnow
      if((toBed .or. toRun) .and. frzBed <= 0.5_rkind*massLiqWat)then
        ! the cover's ice and the frozen water go to the bed or downstream; its liquid joins the water at freezing
        massIceCover = 0._rkind; massLiqCover = 0._rkind
        do iLayer=nSnow+1,nSnow+nLakeFrz
          massIceCover = massIceCover + depth(iLayer)*ice(iLayer)*iden_ice
          massLiqCover = massLiqCover + depth(iLayer)*liq(iLayer)*iden_water
        end do
        if(toBed)then
          prog_data%var(iLookPROG%scalarStreamBedIce)%dat(1) = prog_data%var(iLookPROG%scalarStreamBedIce)%dat(1) + massIceCover + frzBed
        else
          ! the snow leaves the snowpack for the reach: its ice runs with the cover, its liquid joins the water
          massIceSnow = 0._rkind; massLiqSnow = 0._rkind
          do iLayer=1,nSnow
            massIceSnow = massIceSnow + depth(iLayer)*ice(iLayer)*iden_ice
            massLiqSnow = massLiqSnow + depth(iLayer)*liq(iLayer)*iden_water
          end do
          iceRun       = massIceCover + massIceSnow + frzBed
          floodSnow    = massIceSnow + massLiqSnow
          massLiqCover = massLiqCover + massLiqSnow
        end if
        do iLayer=ixWat,nSnow+nLake
          massLiq  = depth(iLayer)*liq(iLayer)*iden_water*(1._rkind - frzBed/massLiqWat) + massLiqCover*depth(iLayer)*liq(iLayer)*iden_water/massLiqWat
          massIce  = depth(iLayer)*ice(iLayer)*iden_ice
          depthNew = massLiq/iden_water + massIce/iden_ice
          if(massLiq > 0._rkind) call setTemp(iLayer, (depth(iLayer)*liq(iLayer)*iden_water*(1._rkind - frzBed/massLiqWat)*temp(iLayer) &
                                                       + massLiqCover*depth(iLayer)*liq(iLayer)*iden_water/massLiqWat*Tfreeze)/massLiq)
          call setLiq(iLayer, massLiq/(iden_water*depthNew))
          call setIce(iLayer, massIce/(iden_ice*depthNew))
          call setDepth(iLayer, depthNew)
        end do
        do iLayer=nSnow+nLakeFrz,nSnow+1,-1
          call rmLakeLayer(prog_data,prog_meta,iLayer,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLakeLayer(diag_data,diag_meta,iLayer,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLakeLayer(flux_data,flux_meta,iLayer,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLakeLayer(indx_data,indx_meta,iLayer,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          nLake = nLake - 1; nLayers = nLayers - 1
        end do
        nLakeFrz = 0
        do while(nSnow > 0)
          call rmLyAllVars(.false.,prog_data,prog_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLyAllVars(.false.,diag_data,diag_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLyAllVars(.false.,flux_data,flux_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call rmLyAllVars(.false.,indx_data,indx_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          nSnow = nSnow - 1; nLayers = nLayers - 1
          prog_data%var(iLookPROG%scalarSWE)%dat(1) = 0._rkind; prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) = 0._rkind
        end do
        modifiedLayers = .true.
      end if
    end associate
  end if

  ! ***** breakup in place: an ice cover thinner than lakeIceMinThick, or one that could not absorb the step's energy
  !   (forceBreakup), returns to the water beneath, mass and latent heat conserved
  if(nLakeFrz > 0)then
    ixIce = nSnow + nLakeFrz
    ixWat = ixIce + 1
    massIceCover = depth(ixIce)*ice(ixIce)*iden_ice
    if(massIceCover < minMassIce .or. forceBreakup)then
      massLiqCover = depth(ixIce)*liq(ixIce)*iden_water
      massLiqWat   = depth(ixWat)*liq(ixWat)*iden_water
      massIceWat   = depth(ixWat)*ice(ixWat)*iden_ice
      ! the water layer takes the ice (as ice, so the latent heat stays) and the liquid of the cover;
      ! its temperature is the liquid-weighted one (the cover's liquid is at the freezing point)
      depthNew = (massLiqWat + massLiqCover)/iden_water + (massIceWat + massIceCover)/iden_ice
      call setTemp(ixWat, (massLiqWat*temp(ixWat) + massLiqCover*Tfreeze)/max(massLiqWat + massLiqCover, verySmall))
      call setLiq(ixWat, (massLiqWat + massLiqCover)/(iden_water*depthNew))
      call setIce(ixWat, (massIceWat + massIceCover)/(iden_ice*depthNew))
      call setDepth(ixWat, depthNew)
      ! remove the ice layer from all model vectors
      call rmLakeLayer(prog_data,prog_meta,ixIce,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(diag_data,diag_meta,ixIce,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(flux_data,flux_meta,ixIce,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(indx_data,indx_meta,ixIce,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      nLake = nLake - 1; nLakeFrz = nLakeFrz - 1; nLayers = nLayers - 1
      modifiedLayers = .true.
    end if
  end if

  ! ***** white ice too thin to stand on its own joins the black ice beneath, mass conserved
  if(nLakeFrz > 1)then
    ixTop = nSnow + 1
    ixIce = ixTop + 1
    if(isWhiteIce(liq(ixTop),ice(ixTop)) .and. depth(ixTop)*ice(ixTop)*iden_ice < minMassIce)then
      massIce  = depth(ixTop)*ice(ixTop)*iden_ice + depth(ixIce)*ice(ixIce)*iden_ice
      massLiq  = depth(ixTop)*liq(ixTop)*iden_water + depth(ixIce)*liq(ixIce)*iden_water
      tempSlush = (depth(ixTop)*ice(ixTop)*temp(ixTop) + depth(ixIce)*ice(ixIce)*temp(ixIce))/(depth(ixTop)*ice(ixTop) + depth(ixIce)*ice(ixIce))
      depthNew = (massIce + massLiq)/iden_ice  ! liquid sized at the density of ice, as black ice is
      call setIce(ixIce, massIce/(iden_ice*depthNew))
      call setLiq(ixIce, massLiq/(iden_water*depthNew))
      call setDepth(ixIce, depthNew)
      call setTemp(ixIce, merge(iceTemp(liq(ixIce),ice(ixIce)), tempSlush, massLiq > 0._rkind))
      call rmLakeLayer(prog_data,prog_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(diag_data,diag_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(flux_data,flux_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call rmLakeLayer(indx_data,indx_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      nLake = nLake - 1; nLakeFrz = nLakeFrz - 1; nLayers = nLayers - 1
      modifiedLayers = .true.
    end if
  end if

  ! ***** snow layers left on a stream without a cover fall into the top water layer as slush, mass and heat conserved:
  !   their cold content freezes water, and the slush forms the next cover
  if(isStream .and. nLakeFrz==0 .and. nSnow>0)then
    ixWat      = nSnow + 1
    massIceWat = depth(ixWat)*ice(ixWat)*iden_ice
    massLiqWat = depth(ixWat)*liq(ixWat)*iden_water
    massIceSnow = 0._rkind; massLiqSnow = 0._rkind; coldSnow = 0._rkind
    do iLayer=1,nSnow
      massIceSnow = massIceSnow + depth(iLayer)*ice(iLayer)*iden_ice
      massLiqSnow = massLiqSnow + depth(iLayer)*liq(iLayer)*iden_water
      coldSnow    = coldSnow    + Cp_ice*depth(iLayer)*ice(iLayer)*iden_ice*max(Tfreeze - temp(iLayer), 0._rkind)
    end do
    frzSnow = coldSnow/(LH_fus + Cp_water*max(temp(ixWat) - Tfreeze, 0._rkind))
    if(frzSnow <= 0.5_rkind*massLiqWat)then
      massLiq  = massLiqWat - frzSnow + massLiqSnow
      massIce  = massIceWat + frzSnow + massIceSnow
      depthNew = massLiq/iden_water + massIce/iden_ice
      call setTemp(ixWat, ((massLiqWat - frzSnow)*temp(ixWat) + massLiqSnow*Tfreeze)/massLiq)
      call setLiq(ixWat, massLiq/(iden_water*depthNew))
      call setIce(ixWat, massIce/(iden_ice*depthNew))
      call setDepth(ixWat, depthNew)
      floodSnow = floodSnow + massIceSnow + massLiqSnow
      do while(nSnow > 0)
        call rmLyAllVars(.false.,prog_data,prog_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        call rmLyAllVars(.false.,diag_data,diag_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        call rmLyAllVars(.false.,flux_data,flux_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        call rmLyAllVars(.false.,indx_data,indx_meta,0,nSnow,nGlce,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        nSnow = nSnow - 1; nLayers = nLayers - 1
      end do
      prog_data%var(iLookPROG%scalarSWE)%dat(1) = 0._rkind; prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) = 0._rkind
      modifiedLayers = .true.
    end if
  end if

  ! ***** freeze-up: ice that formed in the water (well mixed, so in any water layer) rises into the cover
  ixWat = nSnow + nLakeFrz + 1
  massIceWat = 0._rkind; massLiqWat = 0._rkind; tempWat = 0._rkind; depthWat = 0._rkind
  do iLayer=ixWat,nSnow+nLake
    massIceWat = massIceWat + depth(iLayer)*ice(iLayer)*iden_ice
    massLiqWat = massLiqWat + depth(iLayer)*liq(iLayer)*iden_water
    tempWat    = tempWat    + depth(iLayer)*liq(iLayer)*iden_water*temp(iLayer)
    depthWat   = depthWat   + depth(iLayer)
  end do
  if(massLiqWat > verySmall) tempWat = tempWat/massLiqWat ! liquid-weighted temperature of the water
  ! a wetland's water layers keep wetMinLiquid of water, liquid or ice, so a shallow wetland freezes solid in them
  isWetland = indx_data%var(iLookINDEX%domType)%dat(1)==wetland
  keepIce   = 0._rkind
  if(isWetland) keepIce = min(max(wetMinLiquid - massLiqWat/iden_water, 0._rkind)*iden_ice, massIceWat)
  ! a new cover needs to be thick enough to stand (twice the breakup thickness, so it is not undone at once), and is not
  ! re-formed from ice a forced breakup just returned to the water; an existing cover takes whatever ice there is
  if( (nLakeFrz==0 .and. massIceWat - keepIce >= 2._rkind*minMassIce .and. .not.forceBreakup) .or. (nLakeFrz>0 .and. massIceWat - keepIce > 0._rkind) )then
    if(massLiqWat < verySmall .and. keepIce <= 0._rkind)then; err=20; message=trim(message)//'the lake water froze solid'; return; end if
    massIce  = massIceWat - keepIce
    ! the ice keeps a residual liquid fraction, taken from the water; the layer is sized for that liquid at the density
    ! of ice, so the ice fraction stays at or below one when the residual freezes later (iceReduce keeps the fractions
    ! as it thins)
    massLiq  = min(iceResidWaterFrac*massIce*(iden_water/iden_ice)/(1._rkind - iceResidWaterFrac), 0.5_rkind*massLiqWat)
    depthIce = (massIce + massLiq)/iden_ice
    ! the water is mixed: the liquid left shares out over the water layers by their depths, at full liquid density and at
    ! its liquid-weighted temperature, so a thin layer that froze solid is water again (its cold content went into the ice)
    massLiqWat = massLiqWat - massLiq
    do iLayer=ixWat,nSnow+nLake
      if(keepIce > 0._rkind)then ! the ice a wetland keeps mixes with the liquid on the freezing curve
        depthNew = (massLiqWat/iden_water + keepIce/iden_ice)*depth(iLayer)/depthWat
        call setLiq(iLayer, massLiqWat*depth(iLayer)/(depthWat*iden_water*depthNew))
        call setIce(iLayer, keepIce*depth(iLayer)/(depthWat*iden_ice*depthNew))
        call setDepth(iLayer, depthNew)
        call setTemp(iLayer, iceTemp(liq(iLayer),ice(iLayer)))
      else
        call setDepth(iLayer, massLiqWat*depth(iLayer)/(depthWat*iden_water))
        call setLiq(iLayer, 1._rkind)
        call setIce(iLayer, 0._rkind)
        call setTemp(iLayer, max(tempWat, Tfreeze))
      end if
    end do
    ! black ice grows beneath white ice as a layer of its own once it could stand alone
    newLayer = nLakeFrz==0
    if(nLakeFrz>0) newLayer = isWhiteIce(liq(nSnow+nLakeFrz),ice(nSnow+nLakeFrz)) .and. massIce >= 2._rkind*minMassIce &
                              .and. nLakeFrz < nLakeIceLayers_poss
    if(newLayer)then
      ! create the ice layer above the water layer, then set its state
      if(nLakeFrz >= nLakeIceLayers_poss)then; err=20; message=trim(message)//'no more ice layers allowed on the lake (nLakeIceLayers_poss)'; return; end if
      call addLakeLayer(prog_data,prog_meta,ixWat,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call addLakeLayer(diag_data,diag_meta,ixWat,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call addLakeLayer(flux_data,flux_meta,ixWat,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      call addLakeLayer(indx_data,indx_meta,ixWat,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
      nLake = nLake + 1; nLakeFrz = nLakeFrz + 1; nLayers = nLayers + 1
      ixIce = ixWat  ! the new layer took the water layer's place, the water layer is now beneath it
      if(nLakeFrz==1 .and. isStream) prog_data%var(iLookPROG%scalarStreamFrzFlow)%dat(1) = flux_data%var(iLookFLUX%scalarStreamOutflow)%dat(1)
      call setDepth(ixIce, depthIce)
      call setIce(ixIce, massIce/(iden_ice*depthIce))
      call setLiq(ixIce, massLiq/(iden_water*depthIce))
      call setTemp(ixIce, iceTemp(liq(ixIce),ice(ixIce)))
    else
      ! thicken the bottom ice layer with the new ice
      ! NOTE: a cover of more layers would divide this layer here once it is thick enough
      ixIce = nSnow + nLakeFrz
      massIceCover = depth(ixIce)*ice(ixIce)*iden_ice
      massLiqCover = depth(ixIce)*liq(ixIce)*iden_water
      if(isWhiteIce(liq(ixIce),ice(ixIce)))then
        depthNew = depth(ixIce) + depthIce  ! white ice keeps its air; the black ice beneath it adds its own depth
      else
        depthNew = (massIceCover + massIce + massLiqCover + massLiq)/iden_ice  ! liquid sized at the density of ice, as above
      end if
      call setIce(ixIce, (massIceCover + massIce)/(iden_ice*depthNew))
      call setLiq(ixIce, (massLiqCover + massLiq)/(iden_water*depthNew))
      call setDepth(ixIce, depthNew)
      call setTemp(ixIce, min(temp(ixIce), iceTemp(liq(ixIce),ice(ixIce))))
    end if
    modifiedLayers = .true.
  else if(nLakeFrz==0 .and. massIceWat > 0._rkind)then
    ! too little ice yet for a cover: a water layer that is more ice than water (a thin top layer freezes first) is no
    ! longer a water layer, so the ice and liquid mix over the water layers, as the frazil would in the flow
    mixWat = .false.
    do iLayer=ixWat,nSnow+nLake
      if(ice(iLayer) > liq(iLayer)) mixWat = .true.
    end do
    if(mixWat)then
      if(massLiqWat < verySmall .and. .not.isWetland)then; err=20; message=trim(message)//'the lake water froze solid'; return; end if
      do iLayer=ixWat,nSnow+nLake
        depthNew = (massLiqWat/iden_water + massIceWat/iden_ice)*depth(iLayer)/depthWat
        call setLiq(iLayer, massLiqWat*depth(iLayer)/(depthWat*iden_water*depthNew))
        call setIce(iLayer, massIceWat*depth(iLayer)/(depthWat*iden_ice*depthNew))
        call setDepth(iLayer, depthNew)
        call setTemp(iLayer, iceTemp(liq(iLayer),ice(iLayer))) ! on the freezing curve, as the solver left the layers
      end do
      modifiedLayers = .true.
    end if
  end if

  ! ***** white ice: the snow sinks the cover below the water line, the water floods the bottom snow layer from beneath, and
  ! the slush (the snow and the water filling it to the white-ice density) joins the white ice at the top of the cover;
  ! a wetland's cover holding more water than its outlet depth rests on the bed, so its snow does not flood,
  ! nor does the snow on a stream's cover fast to both banks, which carry its weight
  grounded = .false.
  if(isWetland .and. nLakeFrz > 0)then
    massIceCover = 0._rkind
    do iLayer=nSnow+1,nSnow+nLakeFrz
      massIceCover = massIceCover + depth(iLayer)*(ice(iLayer)*iden_ice + liq(iLayer)*iden_water)
    end do
    grounded = massIceCover/iden_water >= wetlandSill(mpar_data,prog_data,diag_data)
  end if
  if(isStream .and. nLakeFrz > 0)then
    iceThick = 0._rkind
    do iLayer=nSnow+1,nSnow+nLakeFrz
      iceThick = iceThick + depth(iLayer)
    end do
    grounded = diag_data%var(iLookDIAG%scalarStreamWidth)%dat(1) < &
               bankFastCoef*max(iceThick - prog_data%var(iLookPROG%scalarStreamJamIce)%dat(1)/iden_ice, 0._rkind)**bankFastExp
  end if
  if(nLakeFrz > 0 .and. nSnow > 0 .and. .not.grounded)then
    rhoWhite    = mpar_data%var(iLookPARAM%lakeWhiteIceDensity)%dat(1)
    massSnowLyr = depth(nSnow)*(ice(nSnow)*iden_ice + liq(nSnow)*iden_water)
    rhoSnow     = massSnowLyr/max(depth(nSnow), verySmall)
    freeboard   = 0._rkind
    do iLayer=1,nSnow+nLakeFrz
      freeboard = freeboard - depth(iLayer)*(ice(iLayer)*iden_ice + liq(iLayer)*iden_water)/iden_water
      if(iLayer > nSnow) freeboard = freeboard + depth(iLayer)
    end do
    if(freeboard < 0._rkind .and. rhoSnow < rhoWhite .and. massSnowLyr > floodSnowMin)then
      ! the snow that floods brings the cover top back to the water line: the slush fills the snow's volume at rhoWhite
      massFlood = min(-freeboard*rhoSnow*iden_water/(iden_water - rhoWhite + rhoSnow), floodSnowMax*massSnowLyr)
      massFill  = massFlood*(rhoWhite/rhoSnow - 1._rkind)
      ! the water comes from the liquid beneath the cover, half of it at most, and not from what a wetland keeps
      ixWat = nSnow + nLakeFrz + 1
      massLiqWat = 0._rkind; tempWat = 0._rkind
      do iLayer=ixWat,nSnow+nLake
        massLiqWat = massLiqWat + depth(iLayer)*liq(iLayer)*iden_water
        tempWat    = tempWat    + depth(iLayer)*liq(iLayer)*iden_water*temp(iLayer)
      end do
      if(massLiqWat > verySmall) tempWat = tempWat/massLiqWat
      availFill = 0.5_rkind*massLiqWat
      if(isWetland) availFill = min(availFill, max(massLiqWat - wetMinLiquid*iden_water, 0._rkind))
      if(massFill > availFill)then
        massFlood = massFlood*availFill/massFill
        massFill  = availFill
      end if
      ! the cold content of the snow and of any white ice it joins freezes the slush, the water warmer than 0 C melts it
      ixTop = nSnow + 1
      iceSlush = massFlood*depth(nSnow)*ice(nSnow)*iden_ice/massSnowLyr
      liqSlush = massFlood*depth(nSnow)*liq(nSnow)*iden_water/massSnowLyr + massFill
      coldSlush = Cp_ice*iceSlush*(Tfreeze - temp(nSnow)) - Cp_water*massFill*max(tempWat - Tfreeze, 0._rkind)
      depthWhite = (massFlood + massFill)/rhoWhite
      ! a full cover takes the slush into its top layer, which becomes white ice
      if(isWhiteIce(liq(ixTop),ice(ixTop)) .or. nLakeFrz >= nLakeIceLayers_poss)then
        iceSlush   = iceSlush + depth(ixTop)*ice(ixTop)*iden_ice
        liqSlush   = liqSlush + depth(ixTop)*liq(ixTop)*iden_water
        coldSlush  = coldSlush + Cp_ice*depth(ixTop)*ice(ixTop)*iden_ice*(Tfreeze - temp(ixTop))
        depthWhite = depthWhite + depth(ixTop)
        newLayer   = .false.
      else
        newLayer   = .true.
      end if
      frzSlush = coldSlush/LH_fus
      if(frzSlush >= liqSlush)then
        tempSlush = Tfreeze - (coldSlush - liqSlush*LH_fus)/(Cp_ice*(iceSlush + liqSlush))
        iceSlush  = iceSlush + liqSlush
        liqSlush  = 0._rkind
      else
        frzSlush  = max(frzSlush, -0.5_rkind*iceSlush)  ! water just above 0 C cannot melt the snow it floods
        iceSlush  = iceSlush + frzSlush
        liqSlush  = liqSlush - frzSlush
        tempSlush = realMissing  ! on the freezing curve, set below
      end if
      if(massFlood > floodSnowMin)then
        ! the snow layer and the snowpack lose the flooded snow, the water beneath the cover the water that filled it
        prog_data%var(iLookPROG%scalarSWE)%dat(1)       = prog_data%var(iLookPROG%scalarSWE)%dat(1) - massFlood
        prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) = prog_data%var(iLookPROG%scalarSnowDepth)%dat(1) - depth(nSnow)*massFlood/massSnowLyr
        call setDepth(nSnow, depth(nSnow)*(1._rkind - massFlood/massSnowLyr))
        do iLayer=ixWat,nSnow+nLake
          massLiq  = depth(iLayer)*liq(iLayer)*iden_water*(1._rkind - massFill/massLiqWat)
          massIce  = depth(iLayer)*ice(iLayer)*iden_ice
          depthNew = massLiq/iden_water + massIce/iden_ice
          call setLiq(iLayer, massLiq/(iden_water*depthNew))
          call setIce(iLayer, massIce/(iden_ice*depthNew))
          call setDepth(iLayer, depthNew)
          if(massIce > 0._rkind) call setTemp(iLayer, iceTemp(liq(iLayer),ice(iLayer)))
        end do
        if(newLayer)then ! a white ice layer on top of the black ice
          call addLakeLayer(prog_data,prog_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call addLakeLayer(diag_data,diag_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call addLakeLayer(flux_data,flux_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          call addLakeLayer(indx_data,indx_meta,ixTop,nSnow,nLake,nLayers,err,cmessage); if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
          nLake = nLake + 1; nLakeFrz = nLakeFrz + 1; nLayers = nLayers + 1
        end if
        call setDepth(ixTop, depthWhite)
        call setIce(ixTop, iceSlush/(iden_ice*depthWhite))
        call setLiq(ixTop, liqSlush/(iden_water*depthWhite))
        if(tempSlush < 0._rkind) tempSlush = iceTemp(liq(ixTop),ice(ixTop))
        call setTemp(ixTop, tempSlush)
        floodSnow = massFlood
        modifiedLayers = .true.
      end if
    end if
  end if

  ! a stream with no cover has no freeze-up flow and no jam
  if(nLakeFrz==0 .and. isStream)then
    prog_data%var(iLookPROG%scalarStreamFrzFlow)%dat(1) = realMissing
    prog_data%var(iLookPROG%scalarStreamJamIce)%dat(1)  = 0._rkind
  end if

  ! save the layer counts and types, and the heights that follow from the new depths
  if(modifiedLayers)then
    indx_data%var(iLookINDEX%layerType)%dat(nSnow+1:nSnow+nLake) = iname_lake
    indx_data%var(iLookINDEX%nSnow)%dat(1)    = nSnow
    indx_data%var(iLookINDEX%nLake)%dat(1)    = nLake
    indx_data%var(iLookINDEX%nLakeFrz)%dat(1) = nLakeFrz
    indx_data%var(iLookINDEX%nLayers)%dat(1)  = nLayers
    call calcHeight(indx_data,prog_data,err,cmessage)
    if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
  end if

contains

  ! accessors to the layer state, valid across the reallocation of the layer vectors
  function depth(i); integer(i4b),intent(in) :: i; real(rkind) :: depth; depth = prog_data%var(iLookPROG%mLayerDepth)%dat(i);      end function depth
  function temp(i);  integer(i4b),intent(in) :: i; real(rkind) :: temp;  temp  = prog_data%var(iLookPROG%mLayerTemp)%dat(i);       end function temp
  function liq(i);   integer(i4b),intent(in) :: i; real(rkind) :: liq;   liq   = prog_data%var(iLookPROG%mLayerVolFracLiq)%dat(i); end function liq
  function ice(i);   integer(i4b),intent(in) :: i; real(rkind) :: ice;   ice   = prog_data%var(iLookPROG%mLayerVolFracIce)%dat(i); end function ice
  subroutine setDepth(i,x); integer(i4b),intent(in) :: i; real(rkind),intent(in) :: x; prog_data%var(iLookPROG%mLayerDepth)%dat(i)      = x; end subroutine setDepth
  subroutine setTemp(i,x);  integer(i4b),intent(in) :: i; real(rkind),intent(in) :: x; prog_data%var(iLookPROG%mLayerTemp)%dat(i)       = x; end subroutine setTemp
  subroutine setLiq(i,x);   integer(i4b),intent(in) :: i; real(rkind),intent(in) :: x; prog_data%var(iLookPROG%mLayerVolFracLiq)%dat(i) = x; end subroutine setLiq
  subroutine setIce(i,x);   integer(i4b),intent(in) :: i; real(rkind),intent(in) :: x; prog_data%var(iLookPROG%mLayerVolFracIce)%dat(i) = x; end subroutine setIce

  ! the temperature at which the ice freezing curve holds the layer's liquid fraction, so the solver sees ice, not water at 0 C
  function iceTemp(volFracLiq,volFracIce)
    real(rkind),intent(in) :: volFracLiq,volFracIce ! volumetric fractions of liquid water and ice (-)
    real(rkind)            :: iceTemp               ! temperature (K)
    iceTemp = iceCurveTemp(volFracLiq,volFracIce,mpar_data%var(iLookPARAM%snowfrz_scale)%dat(1))
  end function iceTemp

end subroutine lakeIceCover

! ************************************************************************************************
! public subroutine lakeIceRunIn: the water layers of a stream take the ice arriving from upstream
!   The ice, at freezing, shares out over the water layers by their liquid, and each layer's heat above freezing melts what
!   it can. Under a cover the rest jams, staying in the layers on the ice freezing curve, where lakeIceCover raises it into the
!   cover; an open reach carries it on up to iceCap (streamIceJamConc of its outflow) and only the excess jams. Called before
!   the liquid depth is imposed, which keeps the layer temperatures and ice and sets the enthalpy.
! ************************************************************************************************
subroutine lakeIceRunIn(iceIn,iceCap,mpar_data,indx_data,prog_data,icePass)
  implicit none
  real(rkind),intent(in)          :: iceIn           ! ice arriving over the step (kg m-2)
  real(rkind),intent(in)          :: iceCap          ! ice an open reach carries on over the step, negative for no limit (kg m-2)
  type(var_dlength),intent(in)    :: mpar_data       ! model parameters
  type(var_ilength),intent(in)    :: indx_data       ! model indices
  type(var_dlength),intent(inout) :: prog_data       ! model prognostic variables
  real(rkind),intent(out)         :: icePass         ! arriving ice that runs on downstream, at freezing (kg m-2)
  integer(i4b)                    :: iLayer          ! layer index
  integer(i4b)                    :: ixWat,ixEnd     ! indices of the top and bottom water layers
  real(rkind)                     :: massLiqWat      ! liquid mass of the water layers (kg m-2)
  real(rkind)                     :: depthWat        ! total depth of the water layers (m)
  real(rkind)                     :: share           ! share of the ice a layer takes (-)
  real(rkind)                     :: massLiq,massIce ! liquid and ice mass of a layer (kg m-2)
  real(rkind)                     :: heatAbove       ! heat of a layer's liquid above freezing (J m-2)
  real(rkind)                     :: melt            ! arriving ice the layer melts (kg m-2)
  real(rkind)                     :: meltAll         ! arriving ice the water melts (kg m-2)
  real(rkind)                     :: keepFrac        ! share of the unmelted ice that jams in the reach (-)
  real(rkind)                     :: depthNew        ! updated layer depth (m)
  icePass = 0._rkind
  if(iceIn <= 0._rkind) return
  ixWat = indx_data%var(iLookINDEX%nSnow)%dat(1) + indx_data%var(iLookINDEX%nLakeFrz)%dat(1) + 1
  ixEnd = indx_data%var(iLookINDEX%nSnow)%dat(1) + indx_data%var(iLookINDEX%nLake)%dat(1)
  associate(depth => prog_data%var(iLookPROG%mLayerDepth)%dat, temp => prog_data%var(iLookPROG%mLayerTemp)%dat, &
            liq => prog_data%var(iLookPROG%mLayerVolFracLiq)%dat, ice => prog_data%var(iLookPROG%mLayerVolFracIce)%dat)
    massLiqWat = sum(depth(ixWat:ixEnd)*liq(ixWat:ixEnd))*iden_water
    depthWat   = sum(depth(ixWat:ixEnd))
    meltAll = 0._rkind
    do iLayer=ixWat,ixEnd
      share   = merge(depth(iLayer)*liq(iLayer)*iden_water/max(massLiqWat, verySmall), depth(iLayer)/depthWat, massLiqWat > verySmall)
      meltAll = meltAll + min(share*iceIn, Cp_water*depth(iLayer)*liq(iLayer)*iden_water*max(temp(iLayer) - Tfreeze, 0._rkind)/LH_fus)
    end do
    if(indx_data%var(iLookINDEX%nLakeFrz)%dat(1) == 0)then
      icePass = merge(iceIn - meltAll, min(iceIn - meltAll, iceCap), iceCap < 0._rkind)
    end if
    keepFrac = merge(1._rkind - icePass/(iceIn - meltAll), 0._rkind, iceIn - meltAll > verySmall)
    if(indx_data%var(iLookINDEX%nLakeFrz)%dat(1) > 0) &
      prog_data%var(iLookPROG%scalarStreamJamIce)%dat(1) = prog_data%var(iLookPROG%scalarStreamJamIce)%dat(1) + max(iceIn - meltAll, 0._rkind)*keepFrac
    do iLayer=ixWat,ixEnd
      share = merge(depth(iLayer)*liq(iLayer)*iden_water/max(massLiqWat, verySmall), depth(iLayer)/depthWat, massLiqWat > verySmall)
      massLiq   = depth(iLayer)*liq(iLayer)*iden_water
      massIce   = depth(iLayer)*ice(iLayer)*iden_ice
      heatAbove = Cp_water*massLiq*max(temp(iLayer) - Tfreeze, 0._rkind)
      melt      = min(share*iceIn, heatAbove/LH_fus)
      massLiq   = massLiq + melt
      massIce   = massIce + (share*iceIn - melt)*keepFrac
      depthNew  = massLiq/iden_water + massIce/iden_ice
      depth(iLayer) = depthNew
      liq(iLayer)   = massLiq/(iden_water*depthNew)
      ice(iLayer)   = massIce/(iden_ice*depthNew)
      if(massIce > 0._rkind)then
        temp(iLayer) = iceCurveTemp(liq(iLayer),ice(iLayer),mpar_data%var(iLookPARAM%snowfrz_scale)%dat(1))
      else
        temp(iLayer) = Tfreeze + (heatAbove - melt*LH_fus)/(Cp_water*massLiq)
      end if
    end do
  end associate
end subroutine lakeIceRunIn

! ************************************************************************************************
! private function iceCurveTemp: temperature at which the ice freezing curve holds a layer's liquid fraction (K)
! ************************************************************************************************
function iceCurveTemp(volFracLiq,volFracIce,snowfrz_scale)
  USE snow_utils_module,only:templiquid   ! temperature at which the freezing curve gives a liquid fraction
  implicit none
  real(rkind),intent(in) :: volFracLiq,volFracIce ! volumetric fractions of liquid water and ice (-)
  real(rkind),intent(in) :: snowfrz_scale         ! snow freezing curve scaling parameter (K-1)
  real(rkind)            :: iceCurveTemp          ! temperature (K)
  real(rkind)            :: fLiq                  ! liquid fraction of the total water, by mass (-)
  fLiq = volFracLiq/(volFracLiq + volFracIce*(iden_ice/iden_water))
  iceCurveTemp = templiquid(max(fLiq,1.e-6_rkind), snowfrz_scale*icefrz_mult)
end function iceCurveTemp

! ************************************************************************************************
! private subroutine addLakeLayer: insert a lake layer at index ixInsert, copying that layer's state
!   Follows addModelLayer of layerDivide, for the lake dimension: the original moves to ixInsert+1.
! ************************************************************************************************
subroutine addLakeLayer(dataStruct,metaStruct,ixInsert,nSnow,nLake,nLayers,err,message)
  USE f2008_funcs_module,only:cloneStruc               ! used to "clone" data structures
  implicit none
  class(*),intent(inout)          :: dataStruct        ! data structure
  type(var_info),intent(in)       :: metaStruct(:)     ! metadata structure
  integer(i4b),intent(in)         :: ixInsert          ! index of the layer to duplicate (in the whole column)
  integer(i4b),intent(in)         :: nSnow,nLake,nLayers ! number of snow layers, lake layers, total number of layers
  integer(i4b),intent(out)        :: err               ! error code
  character(*),intent(out)        :: message           ! error message
  integer(i4b)                    :: iVar              ! index of model variable
  integer(i4b)                    :: ix_lower,ix_upper ! bounds of the vector
  integer(i4b)                    :: ix_divide         ! index of the layer to duplicate within the vector
  logical(lgt)                    :: stateVariable     ! .true. if variable is a state variable
  real(rkind),allocatable         :: tempVec_rkind(:)  ! temporary vector (double precision)
  integer(i4b),allocatable        :: tempVec_i4b(:)    ! temporary vector (integer)
  character(LEN=256)              :: cmessage          ! error message of downwind routine
  err=0; message='addLakeLayer/'

  do iVar=1,size(metaStruct)
    select case(metaStruct(iVar)%varType)
      case(iLookVarType%midLake); ix_lower=1; ix_upper=nLake;   ix_divide=ixInsert-nSnow
      case(iLookVarType%midToto); ix_lower=1; ix_upper=nLayers; ix_divide=ixInsert
      case(iLookVarType%ifcLake); ix_lower=0; ix_upper=nLake;   ix_divide=ixInsert-nSnow
      case(iLookVarType%ifcToto); ix_lower=0; ix_upper=nLayers; ix_divide=ixInsert
      case default; cycle
    end select
    select case(trim(metaStruct(iVar)%varName))
      case('mLayerDepth','mLayerTemp','mLayerVolFracIce','mLayerVolFracLiq','layerType'); stateVariable=.true.
      case default; stateVariable=.false.
    end select

    select type(dataStruct)
      type is (var_dlength)
        if(.not.allocated(dataStruct%var(iVar)%dat))then; err=20; message=trim(message)//'data vector is not allocated'; return; end if
        call cloneStruc(tempVec_rkind, ix_lower, source=dataStruct%var(iVar)%dat, err=err, message=cmessage)
        if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        deallocate(dataStruct%var(iVar)%dat); allocate(dataStruct%var(iVar)%dat(ix_lower:ix_upper+1),stat=err)
        if(err/=0)then; err=20; message=trim(message)//'problem reallocating data vector'; return; end if
        if(stateVariable)then
          dataStruct%var(iVar)%dat(ix_lower:ix_divide) = tempVec_rkind(ix_lower:ix_divide)
          dataStruct%var(iVar)%dat(ix_divide+1)        = tempVec_rkind(ix_divide)
          if(ix_upper > ix_divide) dataStruct%var(iVar)%dat(ix_divide+2:ix_upper+1) = tempVec_rkind(ix_divide+1:ix_upper)
        else
          dataStruct%var(iVar)%dat(:) = realMissing
        end if
        deallocate(tempVec_rkind)
      type is (var_ilength)
        if(.not.allocated(dataStruct%var(iVar)%dat))then; err=20; message=trim(message)//'data vector is not allocated'; return; end if
        call cloneStruc(tempVec_i4b, ix_lower, source=dataStruct%var(iVar)%dat, err=err, message=cmessage)
        if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        deallocate(dataStruct%var(iVar)%dat); allocate(dataStruct%var(iVar)%dat(ix_lower:ix_upper+1),stat=err)
        if(err/=0)then; err=20; message=trim(message)//'problem reallocating data vector'; return; end if
        if(stateVariable)then
          dataStruct%var(iVar)%dat(ix_lower:ix_divide) = tempVec_i4b(ix_lower:ix_divide)
          dataStruct%var(iVar)%dat(ix_divide+1)        = tempVec_i4b(ix_divide)
          if(ix_upper > ix_divide) dataStruct%var(iVar)%dat(ix_divide+2:ix_upper+1) = tempVec_i4b(ix_divide+1:ix_upper)
        else
          dataStruct%var(iVar)%dat(:) = integerMissing
        end if
        deallocate(tempVec_i4b)
      class default; err=20; message=trim(message)//'unable to identify the data structure type'; return
    end select
  end do
end subroutine addLakeLayer

! ************************************************************************************************
! private subroutine rmLakeLayer: remove the lake layer at index ixRemove from all model vectors
! ************************************************************************************************
subroutine rmLakeLayer(dataStruct,metaStruct,ixRemove,nSnow,nLake,nLayers,err,message)
  USE f2008_funcs_module,only:cloneStruc               ! used to "clone" data structures
  implicit none
  class(*),intent(inout)          :: dataStruct        ! data structure
  type(var_info),intent(in)       :: metaStruct(:)     ! metadata structure
  integer(i4b),intent(in)         :: ixRemove          ! index of the layer to remove (in the whole column)
  integer(i4b),intent(in)         :: nSnow,nLake,nLayers ! number of snow layers, lake layers, total number of layers
  integer(i4b),intent(out)        :: err               ! error code
  character(*),intent(out)        :: message           ! error message
  integer(i4b)                    :: iVar              ! index of model variable
  integer(i4b)                    :: ix_lower,ix_upper ! bounds of the vector
  integer(i4b)                    :: ix_rm             ! index of the layer to remove within the vector
  real(rkind),allocatable         :: tempVec_rkind(:)  ! temporary vector (double precision)
  integer(i4b),allocatable        :: tempVec_i4b(:)    ! temporary vector (integer)
  character(LEN=256)              :: cmessage          ! error message of downwind routine
  err=0; message='rmLakeLayer/'

  do iVar=1,size(metaStruct)
    select case(metaStruct(iVar)%varType)
      case(iLookVarType%midLake); ix_lower=1; ix_upper=nLake;   ix_rm=ixRemove-nSnow
      case(iLookVarType%midToto); ix_lower=1; ix_upper=nLayers; ix_rm=ixRemove
      case(iLookVarType%ifcLake); ix_lower=0; ix_upper=nLake;   ix_rm=ixRemove-nSnow
      case(iLookVarType%ifcToto); ix_lower=0; ix_upper=nLayers; ix_rm=ixRemove
      case default; cycle
    end select
    ! NOTE: interface vectors drop the interface below the removed layer (the layers above and below share the remaining one)
    select type(dataStruct)
      type is (var_dlength)
        if(.not.allocated(dataStruct%var(iVar)%dat))then; err=20; message=trim(message)//'data vector is not allocated'; return; end if
        call cloneStruc(tempVec_rkind, ix_lower, source=dataStruct%var(iVar)%dat, err=err, message=cmessage)
        if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        deallocate(dataStruct%var(iVar)%dat); allocate(dataStruct%var(iVar)%dat(ix_lower:ix_upper-1),stat=err)
        if(err/=0)then; err=20; message=trim(message)//'problem reallocating data vector'; return; end if
        dataStruct%var(iVar)%dat(ix_lower:ix_rm-1) = tempVec_rkind(ix_lower:ix_rm-1)
        if(ix_upper > ix_rm) dataStruct%var(iVar)%dat(ix_rm:ix_upper-1) = tempVec_rkind(ix_rm+1:ix_upper)
        deallocate(tempVec_rkind)
      type is (var_ilength)
        if(.not.allocated(dataStruct%var(iVar)%dat))then; err=20; message=trim(message)//'data vector is not allocated'; return; end if
        call cloneStruc(tempVec_i4b, ix_lower, source=dataStruct%var(iVar)%dat, err=err, message=cmessage)
        if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
        deallocate(dataStruct%var(iVar)%dat); allocate(dataStruct%var(iVar)%dat(ix_lower:ix_upper-1),stat=err)
        if(err/=0)then; err=20; message=trim(message)//'problem reallocating data vector'; return; end if
        dataStruct%var(iVar)%dat(ix_lower:ix_rm-1) = tempVec_i4b(ix_lower:ix_rm-1)
        if(ix_upper > ix_rm) dataStruct%var(iVar)%dat(ix_rm:ix_upper-1) = tempVec_i4b(ix_rm+1:ix_upper)
        deallocate(tempVec_i4b)
      class default; err=20; message=trim(message)//'unable to identify the data structure type'; return
    end select
  end do
end subroutine rmLakeLayer

end module lakeIceCover_module

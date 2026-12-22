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

module streamTemp_module
! Water is routed by mizuRoute; heat is routed here. Each GRU may hold one stream HRU: a river-only HRU whose 
! stream domain is the water column of the reach the GRU drains to. The physics of that column live in the
! usual SUMMA routines. This module does the network part, following Wanders et al. (2019, WRR, DynWat) after 
! van Beek et al. (2012, WRR): once the land HRUs have run and mizuRoute has routed this step's runoff, it 
! walks the reaches from upstream to downstream and
!   * mixes the outflow of the upstream reaches into the temperature of the inflow,
!   * hands the stream domain its reach inflow, lateral inflow and their temperatures, its outflow and
!     the reach depth and velocity, and runs the column 
!   * reads back the column temperature as the temperature of the water leaving the reach, and its liquid
!     depth and ice cover, from which the coupling sets the roughness of the reach for the next routing step.
! Ice of a broken cover runs from reach to reach here too, within the walk: mizuRoute carries its mass as water in the
! runoff of the reach it left, and the reach that takes it gives that mass back while it holds the ice.

! data types
USE nr_type
USE data_types,only:stream_network        ! per-reach hydraulics and temperatures
USE data_types,only:gru2hru_map           ! GRU-to-HRU mapping
USE data_types,only:var_i                 ! x%var(:)            (i4b)
USE data_types,only:var_d                 ! x%var(:)            (rkind)
USE data_types,only:gru_hru_i             ! x%gru(:)%hru(:)     (i4b)
USE data_types,only:gru_hru_dom_d         ! x%gru(:)%hru(:)%dom(:) (rkind)
USE data_types,only:gru_hru_int           ! x%gru(:)%hru(:)%var(:) (i4b)
USE data_types,only:gru_hru_double        ! x%gru(:)%hru(:)%var(:) (rkind)
USE data_types,only:gru_hru_dom_doubleVec ! x%gru(:)%hru(:)%dom(:)%var(:)%dat (rkind)
USE data_types,only:gru_hru_dom_intVec    ! x%gru(:)%hru(:)%dom(:)%var(:)%dat (i4b)
USE data_types,only:gru_hru_dom_z_vLookup ! x%gru(:)%hru(:)%dom(:)%z(:)%var(:)%lookup(:)
USE data_types,only:gru_doubleVec         ! x%gru(:)%var(:)%dat (rkind)
USE data_types,only:hru_dom_doubleVec     ! x%hru(:)%dom(:)%var(:)%dat (rkind)
USE data_types,only:hru_dom_intVec        ! x%hru(:)%dom(:)%var(:)%dat (i4b)
USE data_types,only:var_dlength           ! x%var(:)%dat        (rkind)
USE data_types,only:var_ilength           ! x%var(:)%dat        (i4b)

! physical constants
USE multiconst,only:Tfreeze               ! freezing point of pure water (K)
USE multiconst,only:iden_water            ! intrinsic density of liquid water (kg m-3)
USE multiconst,only:gravity               ! acceleration of gravity (m s-2)
USE multiconst,only:Cp_water              ! specific heat of liquid water (J kg-1 K-1)
USE multiconst,only:iden_ice              ! intrinsic density of ice (kg m-3)
USE multiconst,only:LH_fus                ! latent heat of fusion (J kg-1)
USE multiconst,only:Cp_ice                ! specific heat of ice (J kg-1 K-1)

! named variables
USE var_lookup,only:iLookTYPE             ! look-up values for classification of veg, soils etc.
USE var_lookup,only:iLookFLUX             ! look-up values for local column model fluxes
USE var_lookup,only:iLookDIAG             ! look-up values for local column model diagnostic variables
USE var_lookup,only:iLookPROG             ! look-up values for local column model prognostic variables
USE var_lookup,only:iLookBVAR             ! look-up values for basin-average variables
USE var_lookup,only:iLookATTR             ! look-up values for local attributes
USE var_lookup,only:iLookPARAM            ! look-up values for model parameters
USE var_lookup,only:iLookINDEX            ! look-up values for layer indices
USE var_lookup,only:iLookFORCE            ! look-up values for forcing data

! constants
USE globalData,only:yes,no                ! .true. and .false.
USE globalData,only:stream                ! horizontal domain type for a stream reach
USE globalData,only:upland                ! horizontal domain type for the land beside it
USE globalData,only:data_step             ! length of the time step (s)

implicit none
private
public :: stream_domain_map
public :: run_streamNetwork
public :: stream_water_only

contains

! ************************************************************************************************
! public subroutine stream_domain_map: locate the stream HRU and domain of each GRU
! ************************************************************************************************
subroutine stream_domain_map(nGRU,gru_struc,typeStruct,streamSegId,ixStreamHRU,ixStreamDOM,nStream)
  implicit none
  integer(i4b),intent(in)          :: nGRU              ! number of GRUs
  type(gru2hru_map),intent(in)     :: gru_struc(:)      ! gru-hru mapping structure
  type(gru_hru_int),intent(in)     :: typeStruct        ! local classification of soil veg etc. for each HRU
  integer(i4b),intent(out)         :: streamSegId(nGRU) ! reach id of the stream HRU (0 = reach mapped from the GRU id)
  integer(i4b),intent(out)         :: ixStreamHRU(nGRU) ! index of the stream HRU within the GRU (0 = none)
  integer(i4b),intent(out)         :: ixStreamDOM(nGRU) ! index of the stream domain within that HRU (0 = none)
  integer(i4b),intent(out)         :: nStream           ! number of stream HRUs
  integer(i4b)                     :: iGRU,iHRU,iDOM    ! loop indices
  streamSegId(:) = 0; ixStreamHRU(:) = 0; ixStreamDOM(:) = 0; nStream = 0 ! initialize
  ! check_icond has already made sure there is at most one stream HRU per GRU.
  do iGRU=1,nGRU
    do iHRU=1,gru_struc(iGRU)%hruCount
      do iDOM=1,gru_struc(iGRU)%hruInfo(iHRU)%domCount
        if(gru_struc(iGRU)%hruInfo(iHRU)%domInfo(iDOM)%dom_type==stream)then
          ixStreamHRU(iGRU) = iHRU
          ixStreamDOM(iGRU) = iDOM
          streamSegId(iGRU) = typeStruct%gru(iGRU)%hru(iHRU)%var(iLookTYPE%streamSegId)
          nStream = nStream + 1
        end if
      end do
    end do
  end do
end subroutine stream_domain_map

! ************************************************************************************************
! public subroutine run_streamNetwork: the network pass over the stream domains
! ************************************************************************************************
subroutine run_streamNetwork(&
                      ! the river network
                      net,                & ! intent(inout): per-reach hydraulics (in) and temperatures (out)
                      ! model control
                      gru_struc,          & ! intent(inout): HRU information for each GRU (# HRUs, #layers)
                      computeVegFlux,     & ! intent(inout): flag to indicate if we are computing fluxes over vegetation
                      ! data structures (input)
                      typeStruct,         & ! intent(in):    local classification of soil veg etc. for each HRU
                      attrStruct,         & ! intent(in):    local attributes for each HRU
                      lookupStruct,       & ! intent(in):    local lookup tables for each HRU
                      ! data structures (input-output)
                      mparStruct,         & ! intent(in):    local model parameters
                      indxStruct,         & ! intent(inout): model indices
                      forcStruct,         & ! intent(inout): model forcing data
                      progStruct,         & ! intent(inout): prognostic variables for a local HRU
                      diagStruct,         & ! intent(inout): diagnostic variables for a local HRU
                      fluxStruct,         & ! intent(inout): model fluxes for a local HRU
                      bvarStruct,         & ! intent(inout): basin-average variables
                      ! error control
                      err,message)          ! intent(out):   error control
  USE run_oneHRU_module,only:run_oneHRU   ! module to run for one HRU
  implicit none
  ! the river network
  type(stream_network),intent(inout)        :: net                  ! per-reach hydraulics and temperatures
  ! model control
  type(gru2hru_map),intent(inout)           :: gru_struc(:)         ! HRU information for each GRU
  type(gru_hru_i),intent(inout)             :: computeVegFlux       ! flag to indicate if we are computing fluxes over vegetation
  ! data structures (input)
  type(gru_hru_int),intent(in)              :: typeStruct           ! local classification of soil veg etc. for each HRU
  type(gru_hru_double),intent(in)           :: attrStruct           ! local attributes for each HRU
  type(gru_hru_dom_z_vLookup),intent(in)    :: lookupStruct         ! lookup tables for each HRU
  ! data structures (input-output)
  type(gru_hru_dom_doubleVec),intent(in)    :: mparStruct           ! local model parameters
  type(gru_hru_dom_intVec),intent(inout)    :: indxStruct           ! model indices
  type(gru_hru_double),intent(inout)        :: forcStruct           ! model forcing data
  type(gru_hru_dom_doubleVec),intent(inout) :: progStruct           ! model prognostic (state) variables
  type(gru_hru_dom_doubleVec),intent(inout) :: diagStruct           ! model diagnostic variables
  type(gru_hru_dom_doubleVec),intent(inout) :: fluxStruct           ! model fluxes
  type(gru_doubleVec),intent(inout)         :: bvarStruct           ! basin-average variables
  ! error control
  integer(i4b),intent(out)                  :: err                  ! error code
  character(*),intent(out)                  :: message              ! error message
  ! local variables
  character(len=256)                        :: cmessage             ! error message of downwind routine
  integer(i4b)                              :: iSeq,iSeg,iUps       ! loop indices
  integer(i4b)                              :: jSeg                 ! index of an upstream reach
  integer(i4b)                              :: iGRU,iHRU,iDOM       ! indices of the stream domain
  real(rkind)                               :: qUpSum,eUpSum        ! discharge and energy flux arriving from upstream
  real(rkind)                               :: iceUpSum             ! ice arriving from upstream, at freezing (kg s-1)
  real(rkind)                               :: heatAbove            ! heat of the mixed water above freezing (W)
  real(rkind)                               :: iceMelt              ! arriving ice the mixed water melts (kg s-1)
  real(rkind)                               :: drop                 ! fall the reach's flow dissipates (m)
  real(rkind)                               :: bankMelt             ! upland snow the reach melted over itself (kg, then kg m-2 s-1)
  real(rkind)                               :: qFall                ! discharge that falls the whole drop (m3 s-1)
  logical(lgt)                              :: computeVegFluxFlag   ! flag to indicate if we are computing fluxes over vegetation
  real(rkind),parameter                     :: minFlow=1.e-12_rkind ! flow below which a temperature is not defined (m3 s-1)
  ! ----------------------------------------------------------------------------------------------------------------------
  err=0; message='run_streamNetwork/'

  ! walk the reaches from upstream to downstream, so the outflow temperature of every upstream reach is known
  do iSeq=1,net%nSeg
    iSeg = net%rchOrder(iSeq)

    ! temperature of the water arriving from upstream: flow-weighted over the upstream reaches
    qUpSum = 0._rkind; eUpSum = 0._rkind; iceUpSum = 0._rkind
    do iUps=1,net%nUps(iSeg)
      jSeg     = net%ixUps(iUps,iSeg)
      qUpSum   = qUpSum + net%qOut(jSeg)
      eUpSum   = eUpSum + net%qOut(jSeg)*net%tOut(jSeg)
      iceUpSum = iceUpSum + net%iceOut(jSeg)
    end do
    if(qUpSum > minFlow)then
      net%tUp(iSeg) = eUpSum/qUpSum
    else
      net%tUp(iSeg) = net%tLat(iSeg)
    end if
    net%qUp(iSeg) = qUpSum ! consistent with the temperature weighting (the routing sees the same upstream discharge)

    if(net%ixDOM(iSeg) > 0)then
      ! ***** a stream domain stands for this reach: run its water column
      iGRU = net%ixGRU(iSeg); iHRU = net%ixHRU(iSeg); iDOM = net%ixDOM(iSeg)
      associate(fluxDOM => fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM), diagDOM => diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM))
        ! snow or ice over the reach spans its channel, so the water spreads under all of it at the same volume
        if(net%wetFrac(iSeg) < 1._rkind .and. (progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%scalarSWE)%dat(1) > 0._rkind .or. &
           diagDOM%var(iLookDIAG%scalarLakeIceThick)%dat(1) > 0._rkind))then
          net%depth(iSeg)   = net%depth(iSeg)*net%wetFrac(iSeg)
          net%wetFrac(iSeg) = 1._rkind
        end if
        fluxDOM%var(iLookFLUX%scalarStreamInflow)%dat(1)        = net%qUp(iSeg)
        fluxDOM%var(iLookFLUX%scalarStreamInflowTemp)%dat(1)    = net%tUp(iSeg)
        fluxDOM%var(iLookFLUX%scalarStreamLatInflow)%dat(1)     = net%qLat(iSeg)
        fluxDOM%var(iLookFLUX%scalarStreamLatInflowTemp)%dat(1) = net%tLat(iSeg)
        fluxDOM%var(iLookFLUX%scalarStreamOutflow)%dat(1)       = net%qOut(iSeg)
        fluxDOM%var(iLookFLUX%scalarStreamIceInflow)%dat(1)     = iceUpSum
        diagDOM%var(iLookDIAG%scalarStreamDepth)%dat(1)         = net%depth(iSeg)
        diagDOM%var(iLookDIAG%scalarStreamVelocity)%dat(1)      = net%velocity(iSeg)
        diagDOM%var(iLookDIAG%scalarStreamWetFrac)%dat(1)       = net%wetFrac(iSeg)
        ! friction turns the fall into heat: upstream inflow falls the reach's open length, lateral inflow spread along it half that;
        ! below a glacier front given an outlet elevation, all the water falls from the front to the outlet
        drop = net%slope(iSeg)*net%length(iSeg)*min(1._rkind, progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1) &
                                                              /attrStruct%gru(iGRU)%hru(iHRU)%var(iLookATTR%HRUarea))
        qFall = net%qUp(iSeg) + 0.5_rkind*net%qLat(iSeg)
        associate(outletElev => mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPARAM%reachOutletElev)%dat(1), &
                  frontElev => bvarStruct%gru(iGRU)%var(iLookBVAR%basin__TerminusElev)%dat(1))
          if(outletElev > 0._rkind .and. frontElev > outletElev)then
            drop  = frontElev - outletElev
            qFall = net%qUp(iSeg) + net%qLat(iSeg)
          end if
        end associate
        fluxDOM%var(iLookFLUX%scalarStreamFrictionHeat)%dat(1)  = iden_water*gravity*max(qFall, 0._rkind)*drop &
                                                                  /(progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)*net%wetFrac(iSeg))
        ! a reach narrower than streamSnowWidth lies under the snow of its GRU's upland
        diagDOM%var(iLookDIAG%scalarStreamSnowCover)%dat(1) = 0._rkind
        fluxDOM%var(iLookFLUX%scalarStreamBankMelt)%dat(1)  = 0._rkind ! none unless the reach melts some this step
        if(attrStruct%gru(iGRU)%hru(iHRU)%var(iLookATTR%HRUarea) < mparStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPARAM%streamSnowWidth)%dat(1)*net%length(iSeg)) &
          diagDOM%var(iLookDIAG%scalarStreamSnowCover)%dat(1) = bankSnowShare(gru_struc(iGRU),indxStruct%gru(iGRU),progStruct%gru(iGRU))
      end associate
      computeVegFluxFlag = (computeVegFlux%gru(iGRU)%hru(iHRU) == yes)
      call run_oneHRU(&
                     ! model control
                     gru_struc(iGRU)%hruInfo(iHRU)%hru_nc,   & ! intent(in):    hru count Id
                     gru_struc(iGRU)%hruInfo(iHRU)%hru_id,   & ! intent(in):    hruId
                     computeVegFluxFlag,                     & ! intent(inout): flag to indicate if we are computing fluxes over vegetation
                     gru_struc(iGRU)%hruInfo(iHRU)%domCount, & ! intent(in):    total number of domains
                     gru_struc(iGRU)%hruInfo(iHRU)%domInfo,  & ! intent(inout): domain type and layer information
                     ! data structures (input)
                     typeStruct%gru(iGRU)%hru(iHRU),         & ! intent(in):    local classification of soil veg etc. for each HRU
                     attrStruct%gru(iGRU)%hru(iHRU),         & ! intent(in):    local attributes for each HRU
                     lookupStruct%gru(iGRU)%hru(iHRU),       & ! intent(in):    local lookup tables for each HRU
                     bvarStruct%gru(iGRU),                   & ! intent(in):    basin-average model variables
                     ! data structures (input-output)
                     mparStruct%gru(iGRU)%hru(iHRU),         & ! intent(in):    model parameters
                     indxStruct%gru(iGRU)%hru(iHRU),         & ! intent(inout): model indices
                     forcStruct%gru(iGRU)%hru(iHRU),         & ! intent(inout): model forcing data
                     progStruct%gru(iGRU)%hru(iHRU),         & ! intent(inout): model prognostic variables for a local HRU
                     diagStruct%gru(iGRU)%hru(iHRU),         & ! intent(inout): model diagnostic variables for a local HRU
                     fluxStruct%gru(iGRU)%hru(iHRU),         & ! intent(inout): model fluxes for a local HRU
                     ! error control
                     err,cmessage,                           & ! intent(out):   error control
                     streamPass=.true.)                        ! intent(in):    only the stream domain
      if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
      ! the heat the water gave the snow over it melts that snow, and the melt joins the reach at the next step
      if(diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarStreamSnowCover)%dat(1) > 0._rkind)then
        associate(fluxDOM => fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM), diagDOM => diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM), &
                  DOMarea => progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1))
          call meltBankSnow(fluxDOM%var(iLookFLUX%scalarStreamSnowHeat)%dat(1)*DOMarea*net%wetFrac(iSeg)*data_step, &
                            gru_struc(iGRU),indxStruct%gru(iGRU),progStruct%gru(iGRU),bankMelt,err,cmessage)
          if(err/=0)then; err=20; message=trim(message)//trim(cmessage); return; endif
          bankMelt = bankMelt/(DOMarea*data_step) ! kg m-2 s-1
          fluxDOM%var(iLookFLUX%scalarStreamBankMelt)%dat(1)  = bankMelt/iden_water
          fluxDOM%var(iLookFLUX%scalarStreamRunoff)%dat(1)    = fluxDOM%var(iLookFLUX%scalarStreamRunoff)%dat(1) + bankMelt/iden_water
          diagDOM%var(iLookDIAG%scalarTotalMassChange)%dat(1) = diagDOM%var(iLookDIAG%scalarTotalMassChange)%dat(1) - bankMelt ! left the upland after its own balance
        end associate
      end if
      ! the column temperature is the temperature of the water leaving the reach; its liquid depth and ice cover set
      ! the roughness of the reach at the next routing step
      net%tOut(iSeg)     = diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarStreamTemp)%dat(1)
      net%liqDepth(iSeg) = diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarLakeLiqDepth)%dat(1)
      net%iceThick(iSeg) = diagStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookDIAG%scalarLakeIceThick)%dat(1)
      ! a broken cover runs downstream as ice
      net%iceOut(iSeg)   = fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarStreamIceRun)%dat(1) &
                           *progStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)

    else
      ! ***** no stream domain: the reach only mixes what reaches it (no exchange with the atmosphere or bed); the mixed water's
      ! heat above freezing melts the ice arriving, and the rest runs on
      net%iceOut(iSeg) = iceUpSum
      if(net%qUp(iSeg) + net%qLat(iSeg) > minFlow)then
        net%tOut(iSeg) = (net%qUp(iSeg)*net%tUp(iSeg) + net%qLat(iSeg)*net%tLat(iSeg))/(net%qUp(iSeg) + net%qLat(iSeg))
        if(iceUpSum > 0._rkind)then
          heatAbove = iden_water*Cp_water*(net%qUp(iSeg) + net%qLat(iSeg))*max(net%tOut(iSeg) - Tfreeze, 0._rkind)
          iceMelt   = min(iceUpSum, heatAbove/LH_fus)
          net%iceOut(iSeg) = iceUpSum - iceMelt
          if(heatAbove > 0._rkind) net%tOut(iSeg) = Tfreeze + (heatAbove - iceMelt*LH_fus)/(iden_water*Cp_water*(net%qUp(iSeg) + net%qLat(iSeg)))
        end if
      else
        net%tOut(iSeg) = net%tLat(iSeg)
      end if
    end if
    net%tOut(iSeg) = max(net%tOut(iSeg), Tfreeze)

  end do ! (looping through reaches)

end subroutine run_streamNetwork

! ************************************************************************************************
! private function bankSnowShare: share of a GRU's upland under snow (-)
! ************************************************************************************************
! Upland with less than minSWE counts as bare, so the snow is always far more than a reach melts in a step.
pure function bankSnowShare(gruInfo,indxGRU,progGRU) result(share)
  implicit none
  type(gru2hru_map),intent(in)          :: gruInfo              ! HRU information of the GRU
  type(hru_dom_intVec),intent(in)       :: indxGRU              ! model indices
  type(hru_dom_doubleVec),intent(in)    :: progGRU              ! prognostic variables
  real(rkind)                           :: share                ! share of the upland area under snow (-)
  real(rkind)                           :: total,covered        ! upland area, and that of it under snow (m2)
  integer(i4b)                          :: iHRU,iDOM            ! loop indices
  total = 0._rkind; covered = 0._rkind
  do iHRU=1,gruInfo%hruCount
    do iDOM=1,gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=upland) cycle
      total = total + progGRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)
      if(hasBankSnow(indxGRU%hru(iHRU)%dom(iDOM),progGRU%hru(iHRU)%dom(iDOM))) covered = covered + progGRU%hru(iHRU)%dom(iDOM)%var(iLookPROG%DOMarea)%dat(1)
    end do
  end do
  share = 0._rkind
  if(total > 0._rkind) share = covered/total
end function bankSnowShare

! ************************************************************************************************
! private function hasBankSnow: flag for upland with snow enough to cover a reach
! ************************************************************************************************
pure function hasBankSnow(indx,prog) result(snowy)
  implicit none
  type(var_ilength),intent(in) :: indx                          ! model indices of the domain
  type(var_dlength),intent(in) :: prog                          ! prognostic variables of the domain
  logical(lgt)                 :: snowy                         ! flag for enough snow, in layers
  real(rkind),parameter        :: minSWE=10._rkind              ! least snow that counts (kg m-2)
  snowy = indx%var(iLookINDEX%nSnow)%dat(1) > 0 .and. prog%var(iLookPROG%scalarSWE)%dat(1) > minSWE .and. prog%var(iLookPROG%DOMarea)%dat(1) > 0._rkind
end function hasBankSnow

! ************************************************************************************************
! private subroutine meltBankSnow: melt upland snow with the heat of the reach under it
! ************************************************************************************************
! Every snow layer of the GRU's snowy upland loses the same small fraction of its depth, a strip along the channel, so its
! density and temperature stay as they are. The heat warms that snow to freezing and melts it; its water leaves with it.
subroutine meltBankSnow(heat,gruInfo,indxGRU,progGRU,melt,err,message)
  USE var_derive_module,only:calcHeight                         ! layer heights from layer depths
  implicit none
  real(rkind),intent(in)                :: heat                 ! heat from the reach over the step (J)
  type(gru2hru_map),intent(in)          :: gruInfo              ! HRU information of the GRU
  type(hru_dom_intVec),intent(in)       :: indxGRU              ! model indices
  type(hru_dom_doubleVec),intent(inout) :: progGRU              ! prognostic variables
  real(rkind),intent(out)               :: melt                 ! water that left the snow (kg)
  integer(i4b),intent(out)              :: err                  ! error code
  character(*),intent(out)              :: message              ! error message
  character(len=256)                    :: cmessage             ! error message of downwind routine
  real(rkind)                           :: heatAll              ! heat that would melt all of the snow (J)
  real(rkind)                           :: frac                 ! fraction of the snow melted (-)
  integer(i4b)                          :: iHRU,iDOM,nSnow      ! loop indices, number of snow layers
  err=0; message='meltBankSnow/'; melt = 0._rkind
  if(heat <= 0._rkind) return
  heatAll = 0._rkind
  do iHRU=1,gruInfo%hruCount
    do iDOM=1,gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=upland) cycle
      if(.not.hasBankSnow(indxGRU%hru(iHRU)%dom(iDOM),progGRU%hru(iHRU)%dom(iDOM))) cycle
      nSnow = indxGRU%hru(iHRU)%dom(iDOM)%var(iLookINDEX%nSnow)%dat(1)
      associate(prog => progGRU%hru(iHRU)%dom(iDOM)%var)
        heatAll = heatAll + prog(iLookPROG%DOMarea)%dat(1)*iden_ice*sum(prog(iLookPROG%mLayerDepth)%dat(1:nSnow)*prog(iLookPROG%mLayerVolFracIce)%dat(1:nSnow) &
                                                                       *(LH_fus + Cp_ice*(Tfreeze - prog(iLookPROG%mLayerTemp)%dat(1:nSnow))))
      end associate
    end do
  end do
  if(heatAll <= heat)then; err=20; message=trim(message)//'the reach melts more than the snow over it'; return; end if
  frac = heat/heatAll
  do iHRU=1,gruInfo%hruCount
    do iDOM=1,gruInfo%hruInfo(iHRU)%domCount
      if(gruInfo%hruInfo(iHRU)%domInfo(iDOM)%dom_type/=upland) cycle
      if(.not.hasBankSnow(indxGRU%hru(iHRU)%dom(iDOM),progGRU%hru(iHRU)%dom(iDOM))) cycle
      nSnow = indxGRU%hru(iHRU)%dom(iDOM)%var(iLookINDEX%nSnow)%dat(1)
      associate(prog => progGRU%hru(iHRU)%dom(iDOM)%var)
        melt = melt + frac*prog(iLookPROG%DOMarea)%dat(1)*prog(iLookPROG%scalarSWE)%dat(1)
        prog(iLookPROG%mLayerDepth)%dat(1:nSnow) = prog(iLookPROG%mLayerDepth)%dat(1:nSnow)*(1._rkind - frac)
        prog(iLookPROG%scalarSnowDepth)%dat(1)   = prog(iLookPROG%scalarSnowDepth)%dat(1)*(1._rkind - frac)
        prog(iLookPROG%scalarSWE)%dat(1)         = prog(iLookPROG%scalarSWE)%dat(1)*(1._rkind - frac)
      end associate
      call calcHeight(indxGRU%hru(iHRU)%dom(iDOM),progGRU%hru(iHRU)%dom(iDOM),err,cmessage)
      if(err/=0)then; message=trim(message)//trim(cmessage); return; end if
    end do
  end do
end subroutine meltBankSnow

! ************************************************************************************************
! public subroutine stream_water_only: the water a stream domain adds to its reach, without its column
! ************************************************************************************************
! Stands in for run_streamNetwork when the stream temperature is not wanted: precipitation on the
! reach joins the flow at the next step, and the reach is routed without ice cover.
subroutine stream_water_only(net,forcStruct,fluxStruct)
  implicit none
  type(stream_network),intent(inout)        :: net                  ! per-reach hydraulics and temperatures
  type(gru_hru_double),intent(in)           :: forcStruct           ! model forcing data
  type(gru_hru_dom_doubleVec),intent(inout) :: fluxStruct           ! model fluxes
  integer(i4b)                              :: iSeg                 ! reach index
  do iSeg=1,net%nSeg
    if(net%ixDOM(iSeg) < 1) cycle
    associate(iGRU => net%ixGRU(iSeg), iHRU => net%ixHRU(iSeg), iDOM => net%ixDOM(iSeg))
      fluxStruct%gru(iGRU)%hru(iHRU)%dom(iDOM)%var(iLookFLUX%scalarStreamRunoff)%dat(1) = &
        forcStruct%gru(iGRU)%hru(iHRU)%var(iLookFORCE%pptrate)/iden_water
    end associate
    net%liqDepth(iSeg) = net%depth(iSeg)
    net%iceThick(iSeg) = 0._rkind
    net%iceOut(iSeg)   = 0._rkind
  end do
end subroutine stream_water_only

end module streamTemp_module

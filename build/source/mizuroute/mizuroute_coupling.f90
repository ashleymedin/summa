module mizuroute_coupling

  USE nr_type, only: i4b, i8b, rkind
  USE summa_type, only:summa1_type_dec

  ! mizuRoute public interface
  use public_var, only: integerMissing

  implicit none
  private

  ! SUMMA physical constants, restated here because this module must not see the SUMMA module
  ! tree (multiconst sits next to globalData and var_lookup, whose names mizuRoute shares)
  real(rkind), parameter :: iden_water = 1000._rkind   ! intrinsic density of liquid water (kg m-3), as multiconst
  real(rkind), parameter :: Cp_water   = 4181._rkind   ! specific heat of liquid water (J kg-1 K-1), as multiconst
  real(rkind), parameter :: Tfreeze    = 273.16_rkind  ! freezing point of pure water (K), as multiconst

  public :: init_mizuroute_from_summa
  public :: route_mizuroute_from_summa
  public :: define_mizuroute_output_from_summa
  public :: write_mizuroute_output_from_summa
  public :: get_mizuroute_streamflow
  public :: get_mizuroute_stream_temp
  public :: mizuroute_has_stream_temp
  public :: get_mizuroute_reach_index
  public :: init_stream_network_from_summa
  public :: get_mizuroute_reach_hydraulics
  public :: set_mizuroute_reach_roughness
  public :: remap_lateral_energy
  public :: init_mizuroute_wq_from_summa

  ! *****************************************************************************
  ! SUMMA--mizuRoute coupling interface
  ! *****************************************************************************
  !
  ! This module provides the thin interface between SUMMA and mizuRoute.
  ! It translates between the SUMMA host-model interface and explicitly named
  ! mizuRoute interfaces, but should not contain implementation logic belonging
  ! to either model.
  !
  ! IMPORTANT:
  ! Do not USE modules with names shared by SUMMA and mizuRoute in this module
  ! (e.g., globalData, var_lookup, read_param_module, popMetadat_module).
  ! Both models define modules with these names, and exposing them in the
  ! coupling layer can result in ambiguous or incorrect module resolution.
  !
  ! Native SUMMA logic should remain in SUMMA routines, and native mizuRoute
  ! logic should remain in routines compiled as part of the MIZUROUTE target.
  ! This coupling module should only:
  !
  !   - access the SUMMA structure exposed at the coupling interface;
  !   - transfer data between SUMMA and mizuRoute structures; and
  !   - call uniquely named mizuRoute initialization, routing, and I/O routines.
  !
  ! Keeping this interface thin isolates the SUMMA and mizuRoute module
  ! namespaces and avoids the need to rename shared module names in either model.
  ! *****************************************************************************

  ! *****************************************************************************
  ! Spatial organization of runoff passed from SUMMA to mizuRoute
  ! *****************************************************************************
  !
  ! SUMMA uses a hierarchical spatial structure in which one or more HRUs are
  ! contained within each GRU:
  !
  !       SUMMA HRU_1 ----\
  !       SUMMA HRU_2 -----+--> SUMMA GRU
  !             ...       /
  !       SUMMA HRU_n ----/
  !
  ! SUMMA can optionally simulate lateral flow among HRUs within a GRU. Runoff
  ! from the HRUs is then aggregated to the GRU level. SUMMA subsequently
  ! applies its runoff-routing calculation, which represents the time delay
  ! associated with routing through the unresolved river network.
  !
  ! The current coupling therefore supplies one routed runoff value per
  ! SUMMA GRU:
  !
  !       SUMMA HRUs
  !            |
  !            | optional lateral flow among HRUs
  !            v
  !       aggregate runoff to SUMMA GRU
  !            |
  !            | SUMMA time-delay routing through
  !            | the unresolved river network
  !            v
  !       SUMMA GRU runoff
  !            |
  !            | ------------------
  !            | coupling interface
  !            | ------------------
  !            v
  !       mizuRoute host-model runoff
  !            |
  !            | optional spatial remapping
  !            v
  !       mizuRoute river-network HRU runoff
  !            |
  !            | aggregate runoff to reaches
  !            v
  !       lateral inflow to river reaches
  !            |
  !            | route through explicit river network
  !            v
  !       routed streamflow
  !
  !
  ! Coupling interface
  ! ------------------
  !
  ! The coupling interface contains the runoff values and corresponding SUMMA
  ! GRU identifiers:
  !
  !       coupling(:)%id      SUMMA GRU IDs
  !       coupling(:)%qsim    routed SUMMA GRU runoff [m s-1]
  !
  ! These are transferred to the native mizuRoute runoff structure:
  !
  !       runoff%hru_id(:)    IDs of the host-model runoff elements
  !       runoff%sim(:)       runoff on those elements [m s-1]
  !
  ! Thus:
  !
  !       coupling(:)%id   --> runoff%hru_id(:)
  !       coupling(:)%qsim --> runoff%sim(:)
  !
  ! For lakes, SUMMA supplies precipitation and Oudin evaporation [m s-1] for
  ! each water-class HRU. These are area-averaged onto their GRU and then
  ! remapped like runoff:
  !
  !       coupling_lake(:)%precip --> driver%host_precip(:)
  !       coupling_lake(:)%evap   --> driver%host_evapo(:)
  !
  ! The name runoff%hru_id can be confusing in the coupled configuration.
  ! It does not imply that these IDs are the mizuRoute river-network HRU IDs.
  ! Rather, runoff%hru_id identifies the spatial elements on which runoff is
  ! supplied by the host land model. For the current SUMMA coupling these
  ! elements are GRUs, so runoff%hru_id contains SUMMA GRU IDs.
  !
  !
  ! Spatial remapping
  ! -----------------
  !
  ! mizuRoute may receive runoff on a spatial domain that differs from the
  ! HRUs associated with its river network. When this occurs, runoff is
  ! spatially remapped before river-network routing:
  !
  !       runoff%hru_id / runoff%sim
  !       host-model runoff elements
  !                    |
  !                    | spatial remapping
  !                    v
  !       runoff%basinRunoff
  !       runoff on river-network HRUs
  !
  ! Within the remapping machinery, the host-model runoff elements are called
  ! qHRUs ("runoff HRUs") to distinguish them from the destination
  ! river-network HRUs. The remapping structure therefore contains:
  !
  !       remap%qhru_id(:)    IDs of source runoff elements (qHRUs)
  !       remap%hru_id(:)     IDs of destination river-network HRUs
  !
  ! The qHRU terminology is specific to the remapping relationship.
  ! remap%qhru_id refers back to the host-model IDs stored in runoff%hru_id.
  ! The IDs in remap%qhru_id are matched against runoff%hru_id to locate the
  ! corresponding values in runoff%sim. Those values are then remapped onto
  ! the river-network HRUs identified by remap%hru_id.
  !
  ! For example, if SUMMA supplies runoff from a single GRU with ID 101 that
  ! contributes to multiple mizuRoute river-network HRUs:
  !
  !       runoff%hru_id       = [101]
  !       runoff%sim          = [runoff from SUMMA GRU 101]
  !
  !       remap%qhru_id       = [101, 101, 101, ...]
  !       remap%hru_id        = [river-network HRU IDs ...]
  !
  ! Each occurrence of qhru_id=101 therefore refers to the same source runoff
  ! value stored in runoff%sim(1). The remapping weights distribute that runoff
  ! onto the corresponding river-network HRUs, producing runoff%basinRunoff.
  !
  ! Spatial remapping is optional. If the host land model already supplies
  ! runoff on the mizuRoute river-network HRUs, the remapping step is skipped
  ! and runoff%sim is used directly as runoff%basinRunoff.
  !
  !
  ! River-network routing
  ! ---------------------
  !
  ! After the optional spatial-remapping step, the coupled workflow is:
  !
  !       runoff%sim
  !       runoff supplied by SUMMA
  !              |
  !              | optional spatial remapping
  !              v
  !       runoff%basinRunoff
  !       runoff on river-network HRUs
  !              |
  !              | basin2reach:
  !              | aggregate river-network HRUs to reaches and
  !              | convert runoff depth to lateral reach inflow
  !              v
  !       lateral inflow to river reaches
  !              |
  !              | route_network
  !              v
  !       routed streamflow
  !
  ! Spatial remapping and river-network routing are therefore distinct
  ! operations. Spatial remapping only reconciles the spatial discretization
  ! of runoff supplied by the host land model with the HRUs associated with
  ! the mizuRoute river network. It can be omitted when those spatial
  ! discretizations already coincide.
  !
  ! The coupled implementation does not include the mizuRoute runoff-routing
  ! routine for the unresolved river network. That component is deliberately
  ! excluded from the set of mizuRoute source files compiled and linked into
  ! SUMMA, because the corresponding time-delay routing is always performed by
  ! SUMMA before runoff crosses the coupling interface.
  !
  ! In the coupled configuration, mizuRoute therefore begins with the runoff
  ! supplied by SUMMA and is responsible only for spatial remapping (when
  ! required), aggregation of runoff to river reaches, and routing through the
  ! explicit river network.
  !
  ! Stream temperature exchange
  ! ---------------------------
  !
  ! When SUMMA carries stream domains (the reach water column of a GRU), a
  ! second exchange runs after the routing step. mizuRoute hands back, per
  ! reach, the discharge leaving the reach, the water volume and the lateral
  ! inflow it received (get_mizuroute_reach_hydraulics), and the energy flux
  ! carried by the GRU runoff (coupling(:)%esim) is remapped onto the reaches
  ! exactly like the runoff itself (remap_lateral_energy). SUMMA then walks
  ! the reaches in routing order and solves the water column of each stream
  ! domain, so temperature is routed downstream by SUMMA while water is routed
  ! by mizuRoute. The per-reach arrays live in summaStruct%stream_net; this
  ! module only fills the mizuRoute side of them.
  !
  ! The reach volume mizuRoute carries is the liquid water of the reach. The
  ! column holds its ice apart: water that freezes leaves the reach through
  ! the GRU runoff, and the melt of the cover returns to it the same way.
  ! What the routing sees of the ice is the roughness: before each routing
  ! step the Manning n of a reach with an ice cover is raised for the friction
  ! of the cover and the wetted perimeter it adds (set_mizuroute_reach_roughness,
  ! Wanders et al. 2019 eqs 12-13).
  !
  ! Possible HRU-level coupling
  ! ---------------------------
  !
  ! Although the current implementation passes runoff at SUMMA GRU resolution,
  ! the coupling interface is not fundamentally restricted to GRUs. SUMMA
  ! runoff could instead be supplied directly at HRU resolution, with SUMMA
  ! HRU IDs stored in runoff%hru_id. In that configuration the SUMMA HRUs would
  ! be the source qHRUs and mizuRoute could perform the required spatial
  ! aggregation and routing through the unresolved river network. HRU-level
  ! coupling is not currently implemented.
  !
  ! *****************************************************************************
contains
  
  !-----------------------------------------------------------------------
  ! Initialize mizuRoute within the SUMMA data structures
  !-----------------------------------------------------------------------
  subroutine init_mizuroute_from_summa(summaStruct, ierr, message)
  USE public_var,     only: iulog
  USE nr_utils,       only: match_index
  USE init_mizuRoute, only: init_mizuroute_domain 

  type(summa1_type_dec), intent(inout) :: summaStruct
  integer,               intent(out)   :: ierr
  character(*),          intent(out)   :: message
  real(rkind)                          :: length_conv
  real(rkind)                          :: time_conv
  integer(i4b)                         :: iGRU
  integer(i4b)                         :: nSpace(1:2) = integerMissing
  integer(i4b)                         :: n_write
  character(len=256)                   :: cmessage
  
  ierr = 0
  message = 'init_mizuroute_from_summa/'
  associate(info => summaStruct%config%mizu_info, domain => summaStruct%mizu_domain)

  ! -----------------------------------------------------------------------
  ! Define host-model information required by mizuRoute
  ! -----------------------------------------------------------------------
 
  ! general info
  info%is_print     = .true.
  info%do_mizuroute = .true.
  info%do_remapping = allocated(info%remap%remap_file)
 
  ! logging
  iulog = summaStruct%config%iulog_summa

  ! time information
  n_write           = summaStruct%n_write
  info%dt_landmodel = summaStruct%data_step
  
  ! SUMMA provides runoff on a one-dimensional basin (GRU) domain 
  nSpace(1) = summaStruct%nGRU_local
  nSpace(2) = integerMissing
  info%is_gridded = (nSpace(2) /= integerMissing)
  
  ! ---- initialize unit conversions (multipliers) ----
  length_conv = 1._rkind   ! no conversion needed: summa runoff length = m
  time_conv   = 1._rkind   ! no conversion needed: summa runoff time = s-1
 
  ! -----------------------------------------------------------------------
  ! Initialize the mizuRoute domain: configuration, river-network topology and data structures,
  ! runoff and routing arrays, host-model runoff IDs, and the spatial remapping when required
  ! -----------------------------------------------------------------------
  call init_mizuroute_domain(summaStruct%instance_parallel%rank, &
                             info, domain, nSpace, n_write,      &
                             summaStruct%coupling(:)%id,         &
                             length_conv, time_conv,             &
                             ierr, cmessage)
  if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

  end associate
  
  end subroutine init_mizuroute_from_summa
  
  !-----------------------------------------------------------------------
  ! Network routing in mizuRoute
  !-----------------------------------------------------------------------
  subroutine route_mizuroute_from_summa(modelTimeStep, simDate, summaStruct, ierr, message)
  USE network_routing_module, only: network_routing
  USE network_routing_module, only: combine_water_hrus
  integer(i4b),          intent(in)    :: modelTimeStep
  integer(i4b),          intent(in)    :: simDate(5)     ! SUMMA time stamp: year, month, day, hour, minute
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  integer(i4b)       :: iGRU
  integer(i4b)       :: idx_buff
  character(len=256) :: cmessage
  
  ierr    = 0
  message = 'route_mizuroute_from_summa/'
  associate(info => summaStruct%config%mizu_info, domain => summaStruct%mizu_domain)
  
    ! Determine the index of the output buffer (if writePerStep n_write=1)
    idx_buff = merge(1, modelTimeStep, summaStruct%n_write == 1)
  
    ! Transfer summa routed runoff into the mizuRoute runoff structure
    domain%river_network%core%runoff%sim(:) = summaStruct%coupling(:)%qsim

    ! Transfer lake precipitation and evaporation of the water-class HRUs
    call combine_water_hrus(summaStruct%coupling_lake(:)%ixGRU,        &
                            summaStruct%coupling_lake(:)%area,         &
                            summaStruct%coupling_lake(:)%precip,       &
                            summaStruct%coupling_lake(:)%evap,         &
                            domain%river_network%driver%host_precip(:), &
                            domain%river_network%driver%host_evapo(:))

    ! Route the complete runoff field
    call network_routing(modelTimeStep,        &
                         simDate,              &
                         idx_buff,             &
                         domain%river_network, &
                         domain%remap%routing, &
                         info%do_remapping,    &
                         ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif
  
  end associate
  
  end subroutine route_mizuroute_from_summa
  
  !-----------------------------------------------------------------------
  ! Define mizuRoute output based on the SUMMA model structure
  !-----------------------------------------------------------------------
  subroutine define_mizuroute_output_from_summa(ncid, summaStruct, ierr, message)
  USE mizuroute_output_module, only: define_mizuroute_output
  integer(i4b),          intent(in)  :: ncid
  type(summa1_type_dec), intent(in)  :: summaStruct
  integer(i4b),          intent(out) :: ierr
  character(*),          intent(out) :: message
  character(len=256) :: cmessage
  
  ierr = 0
  message = 'define_mizuroute_output_from_summa/'
  call define_mizuroute_output(ncid, summaStruct%config%mizu_info, summaStruct%mizu_domain, ierr, cmessage, &
                               write_stream=any(summaStruct%stream_net%ixDOM > 0) .and. summaStruct%config%stream_temp)
  if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif
  
  end subroutine define_mizuroute_output_from_summa

  !-----------------------------------------------------------------------
  ! Write mizuRoute output from the SUMMA model structure
  !-----------------------------------------------------------------------
  subroutine write_mizuroute_output_from_summa(ncid, istart, numtim, summaStruct, ierr, message)
  USE mizuroute_output_module, only: write_mizuroute_output
  integer(i4b),          intent(in)    :: ncid
  integer(i4b),          intent(in)    :: istart
  integer(i4b),          intent(in)    :: numtim
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  character(len=256) :: cmessage

  ierr = 0
  message = 'write_mizuroute_output_from_summa/'
  if(any(summaStruct%stream_net%ixDOM > 0) .and. summaStruct%config%stream_temp)then ! as defined in define_mizuroute_output_from_summa
    call write_mizuroute_output(ncid, istart, numtim, summaStruct%config%mizu_info, summaStruct%mizu_domain, ierr, cmessage, &
                                tReach=summaStruct%stream_net%tOutHist, vReach=summaStruct%stream_net%velHist,           &
                                nReach=summaStruct%stream_net%manNHist, iceReach=summaStruct%stream_net%iceHist)
  else
    call write_mizuroute_output(ncid, istart, numtim, summaStruct%config%mizu_info, summaStruct%mizu_domain, ierr, cmessage)
  endif
  if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

  end subroutine write_mizuroute_output_from_summa

  !-----------------------------------------------------------------------
  ! Get mizuRoute streamflow (m3/s) at a reach, the network outlet unless
  ! ixReach names another (an index from get_mizuroute_reach_index)
  !-----------------------------------------------------------------------
  subroutine get_mizuroute_streamflow(modelTimeStep, summaStruct, simFlow, ixReach)
  integer(i4b),           intent(in)  :: modelTimeStep
  type(summa1_type_dec),  intent(in)  :: summaStruct
  real(rkind),            intent(out) :: simFlow
  integer(i4b), optional, intent(in)  :: ixReach
  integer(i4b) :: idx_buff
  integer(i4b) :: ixSeg

  idx_buff = merge(1, modelTimeStep, summaStruct%n_write == 1)
  ixSeg    = summaStruct%config%mizu_info%ntopo%ixSegOut
  if(present(ixReach)) ixSeg = ixReach
  simFlow = summaStruct%mizu_domain%river_network%driver%method(1)%streamflow(ixSeg,idx_buff)

  end subroutine get_mizuroute_streamflow

  !-----------------------------------------------------------------------
  ! Get the routed water temperature (degC) leaving a reach, ixReach an
  ! index from get_mizuroute_reach_index, for the step just run
  !-----------------------------------------------------------------------
  subroutine get_mizuroute_stream_temp(summaStruct, ixReach, simTemp)
  type(summa1_type_dec),  intent(in)  :: summaStruct
  integer(i4b),           intent(in)  :: ixReach
  real(rkind),            intent(out) :: simTemp
  real(rkind), parameter :: kelvinAtZeroC = 273.15_rkind

  simTemp = summaStruct%stream_net%tOut(ixReach) - kelvinAtZeroC

  end subroutine get_mizuroute_stream_temp

  !-----------------------------------------------------------------------
  ! Report whether the river network carries stream temperature, which it
  ! does only when some reach is represented by a stream domain
  !-----------------------------------------------------------------------
  logical function mizuroute_has_stream_temp(summaStruct)
  type(summa1_type_dec),  intent(in)  :: summaStruct

  mizuroute_has_stream_temp = .false.
  if(allocated(summaStruct%stream_net%ixDOM)) mizuroute_has_stream_temp = any(summaStruct%stream_net%ixDOM > 0)

  end function mizuroute_has_stream_temp

  !-----------------------------------------------------------------------
  ! Index of the reach with a given id in the river network, refusing an
  ! id the network does not hold
  !-----------------------------------------------------------------------
  subroutine get_mizuroute_reach_index(summaStruct, segId, ixReach, ierr, message)
  type(summa1_type_dec), intent(in)  :: summaStruct
  integer(i8b),          intent(in)  :: segId
  integer(i4b),          intent(out) :: ixReach
  integer(i4b),          intent(out) :: ierr
  character(*),          intent(out) :: message

  ierr = 0
  message = 'get_mizuroute_reach_index/'
  ixReach = findloc(summaStruct%mizu_domain%river_network%driver%seg_id, int(segId,i4b), dim=1)
  if(ixReach < 1)then
    write(message,'(a,i0,a)') trim(message)//'reach ',segId,' is not a reach of the river network'
    ierr=20; return
  endif

  end subroutine get_mizuroute_reach_index

  !-----------------------------------------------------------------------
  ! Build the river network as seen by the stream temperature model
  !-----------------------------------------------------------------------
  ! The SUMMA side supplies, per GRU, the reach id its stream HRU stands for
  ! (0 = the reach the GRU drains to) and where that stream domain lives.
  ! Everything else comes from the mizuRoute topology.
  subroutine init_stream_network_from_summa(summaStruct, streamSegId, ixStreamHRU, ixStreamDOM, domArea, widthMultip, widthExp, refRunoff, ierr, message)
  USE var_lookup, only: ixNTOPO, ixHRU2SEG
  USE public_var, only: realMissing, iulog
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(in)    :: streamSegId(:)   ! per GRU: reach id of the stream HRU (0 = reach mapped from the GRU id)
  integer(i4b),          intent(in)    :: ixStreamHRU(:)   ! per GRU: index of the stream HRU within the GRU (0 = none)
  integer(i4b),          intent(in)    :: ixStreamDOM(:)   ! per GRU: index of the stream domain within that HRU
  real(rkind),           intent(in)    :: domArea(:)       ! per GRU: planform area of the stream domain (m2)
  real(rkind),           intent(in)    :: widthMultip(:)   ! per GRU: multiplier on the width of the reach of its stream domain (-)
  real(rkind),           intent(in)    :: widthExp(:)      ! per GRU: exponent of discharge its reach's wetted width follows (-)
  real(rkind),           intent(in)    :: refRunoff(:)     ! per GRU: runoff per upstream area at which its reach fills its width (m s-1)
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  integer(i4b)                         :: iGRU, iSeg, iHRU, jSeg, nUps, maxUps
  real(rkind)                          :: reachArea        ! reach planform area from the routing geometry (m2)

  ierr = 0
  message = 'init_stream_network_from_summa/'
  associate(net => summaStruct%stream_net, core => summaStruct%mizu_domain%river_network%core, &
            driver => summaStruct%mizu_domain%river_network%driver)

  net%nSeg = core%topology%n_seg
  maxUps = 0
  do iSeg=1,net%nSeg
    maxUps = max(maxUps, size(core%ntopo(iSeg)%UREACHI))
  end do
  allocate(net%segId(net%nSeg), net%rchOrder(net%nSeg), net%nUps(net%nSeg), net%ixUps(max(maxUps,1),net%nSeg), &
           net%ixGRU(net%nSeg), net%ixHRU(net%nSeg), net%ixDOM(net%nSeg), net%length(net%nSeg), net%slope(net%nSeg), &
           net%qUp(net%nSeg), net%qLat(net%nSeg), net%qOut(net%nSeg), net%vol(net%nSeg), net%depth(net%nSeg),     &
           net%velocity(net%nSeg), net%wetFrac(net%nSeg), net%widthExp(net%nSeg), net%refFlow(net%nSeg), net%eLat(net%nSeg), net%tLat(net%nSeg), net%tUp(net%nSeg), net%tOut(net%nSeg), net%iceOut(net%nSeg),   &
           net%manN(net%nSeg), net%manNeff(net%nSeg), net%liqDepth(net%nSeg), net%iceThick(net%nSeg),               &
           net%tOutHist(net%nSeg,summaStruct%n_write), net%velHist(net%nSeg,summaStruct%n_write),                   &
           net%manNHist(net%nSeg,summaStruct%n_write), net%iceHist(net%nSeg,summaStruct%n_write), stat=ierr)
  if(ierr/=0)then; message=trim(message)//'problem allocating the stream network'; return; endif
  net%tOutHist(:,:) = Tfreeze; net%velHist(:,:) = 0._rkind; net%manNHist(:,:) = 0._rkind; net%iceHist(:,:) = 0._rkind
  net%wetFrac(:) = 1._rkind; net%widthExp(:) = 0._rkind; net%refFlow(:) = 0._rkind

  ! topology
  net%ixUps(:,:) = 0
  do iSeg=1,net%nSeg
    net%segId(iSeg)    = core%ntopo(iSeg)%REACHID
    net%rchOrder(iSeg) = core%topology%ntopo(iSeg)%var(ixNTOPO%rchOrder)%dat(1)
    net%length(iSeg)   = core%param(iSeg)%RLENGTH
    net%slope(iSeg)    = core%param(iSeg)%R_SLOPE
    nUps = size(core%ntopo(iSeg)%UREACHI)
    net%nUps(iSeg) = nUps
    if(nUps>0) net%ixUps(1:nUps,iSeg) = core%ntopo(iSeg)%UREACHI(1:nUps)
  end do

  ! the stream domain standing for each reach
  net%ixGRU(:) = 0; net%ixHRU(:) = 0; net%ixDOM(:) = 0
  do iGRU=1,summaStruct%nGRU_local
    if(ixStreamHRU(iGRU) < 1) cycle
    if(streamSegId(iGRU) > 0)then
      jSeg = findloc(driver%seg_id, streamSegId(iGRU), dim=1)
      if(jSeg < 1)then
        write(message,'(a,i0,a,i0,a)') trim(message)//'streamSegId ',streamSegId(iGRU),' of the stream HRU in GRU ',summaStruct%gru_struc(iGRU)%gru_id,' is not a reach of the river network'
        ierr=20; return
      endif
    else
      ! the reach the GRU drains to: the routing HRU with the GRU id (only meaningful without spatial remapping)
      iHRU = findloc(driver%hru_id, int(summaStruct%gru_struc(iGRU)%gru_id,kind=i4b), dim=1)
      if(iHRU < 1)then
        write(message,'(a,i0,a)') trim(message)//'GRU ',summaStruct%gru_struc(iGRU)%gru_id,' has a stream HRU but no routing HRU with its id; give the reach with streamSegId'
        ierr=20; return
      endif
      jSeg = core%topology%hru2seg(iHRU)%var(ixHRU2SEG%hruSegIndex)%dat(1)
    endif
    if(net%ixGRU(jSeg) > 0)then
      write(message,'(a,i0,a)') trim(message)//'reach ',net%segId(jSeg),' is represented by more than one stream HRU'
      ierr=20; return
    endif
    net%ixGRU(jSeg) = iGRU
    net%ixHRU(jSeg) = ixStreamHRU(iGRU)
    net%ixDOM(jSeg) = ixStreamDOM(iGRU)
    core%param(jSeg)%R_WIDTH = core%param(jSeg)%R_WIDTH*widthMultip(iGRU)
    net%widthExp(jSeg) = widthExp(iGRU)
    net%refFlow(jSeg)  = refRunoff(iGRU)*core%param(jSeg)%TOTAREA
    ! the column is the reach: its area should be the reach planform area, or the residence time is off by the ratio
    reachArea = core%param(jSeg)%RLENGTH*core%param(jSeg)%R_WIDTH
    if(abs(domArea(iGRU) - reachArea) > 0.1_rkind*reachArea) &
      write(iulog,'(a,i0,a,es10.3,a,es10.3,a)') ' WARNING: stream domain of GRU ',summaStruct%gru_struc(iGRU)%gru_id, &
        ' has area ',domArea(iGRU),' m2 but its reach is ',reachArea,' m2 (length x width); the reach volume per unit area uses the reach'
  end do

  ! initial values; the bed roughness is the routing parameter, kept here since the routing is handed the effective one
  net%qUp(:) = 0._rkind; net%qLat(:) = 0._rkind; net%qOut(:) = 0._rkind
  net%vol(:) = realMissing; net%depth(:) = 0._rkind; net%velocity(:) = 0._rkind
  net%eLat(:) = 0._rkind; net%tLat(:) = Tfreeze; net%tUp(:) = Tfreeze; net%tOut(:) = Tfreeze; net%iceOut(:) = 0._rkind
  net%manN(:) = core%param(:)%R_MAN_N; net%manNeff(:) = net%manN(:); net%liqDepth(:) = 0._rkind; net%iceThick(:) = 0._rkind

  end associate
  end subroutine init_stream_network_from_summa

  !-----------------------------------------------------------------------
  ! Reach hydraulics after a routing step: discharge, lateral inflow, volume, depth, velocity
  !-----------------------------------------------------------------------
  ! Uses the first configured routing method (KW, MC or DW). The reach volume
  ! is the Manning flow area along the method's sub-reach discharge profile,
  ! with the lateral inflow the method adds at the outlet spread evenly along
  ! the reach; a reach the method does not route is at the outflow's normal
  ! depth. mizuRoute's REACH_VOL is not used: these methods route
  ! discharge, and its running sum of inflow minus outflow keeps their
  ! volume error. The depth passed to SUMMA is that volume over the wetted
  ! planform area (length x wetted width), so the SUMMA column has the mean
  ! depth of the reach, the depth of its liquid water.
  subroutine get_mizuroute_reach_hydraulics(summaStruct, ierr, message)
  USE public_var, only: kinematicWave, muskingumCunge, diffusiveWave
  USE globalData, only: routeMethods, nMolecule
  USE hydraulic,  only: flow_depth, flow_area
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  integer(i4b)                         :: iSeg, iNode, nNode
  real(rkind)                          :: yNorm, aFlow, reachArea, wetWidth, qLatOut, qNode, yNode
  real(rkind), allocatable             :: qProfile(:)              ! routed discharge at the sub-reach nodes, inlet to outlet (m3 s-1)
  real(rkind), allocatable             :: aNode(:)                 ! flow area at the sub-reach nodes (m2)
  real(rkind), parameter               :: wetFracMin = 0.05_rkind  ! narrowest wetted width, over the full width (-)
  real(rkind), parameter               :: minVol = 1.e-6_rkind

  ierr = 0
  message = 'get_mizuroute_reach_hydraulics/'
  associate(net => summaStruct%stream_net, core => summaStruct%mizu_domain%river_network%core)

  do iSeg=1,net%nSeg
    net%qOut(iSeg) = core%flux(iSeg)%ROUTE(1)%REACH_Q
    net%qUp(iSeg)  = core%flux(iSeg)%ROUTE(1)%REACH_INFLOW
    net%qLat(iSeg) = core%flux(iSeg)%BASIN_QR(1)
    ! the wetted width follows the discharge below the reference flow, w = W*min(1, (Q/Q_ref)^b)
    net%wetFrac(iSeg) = 1._rkind
    if(net%widthExp(iSeg) > 0._rkind .and. net%refFlow(iSeg) > 0._rkind) &
      net%wetFrac(iSeg) = max(min((max(net%qOut(iSeg), 0._rkind)/net%refFlow(iSeg))**net%widthExp(iSeg), 1._rkind), wetFracMin)
    wetWidth  = core%param(iSeg)%R_WIDTH*net%wetFrac(iSeg)
    reachArea = net%length(iSeg)*wetWidth
    ! Manning normal depth for the outflow, the floor for the velocity
    yNorm = 0._rkind
    if(net%qOut(iSeg) > 0._rkind) &
      yNorm = flow_depth(net%qOut(iSeg), wetWidth, core%param(iSeg)%SIDE_SLOPE, &
                         core%param(iSeg)%R_SLOPE, core%param(iSeg)%R_MAN_N, &
                         zf=core%param(iSeg)%FLDP_SLOPE, bankDepth=core%param(iSeg)%R_DEPTH)
    ! KW and DW keep one node past the outlet; MC keeps the inflow and outflow
    select case(routeMethods(1))
      case(kinematicWave);  qProfile = core%state(iSeg)%KW_ROUTE%molecule%Q(1:nMolecule%KW_ROUTE-1)
      case(diffusiveWave);  qProfile = core%state(iSeg)%DW_ROUTE%molecule%Q(1:nMolecule%DW_ROUTE-1)
      case(muskingumCunge); qProfile = core%state(iSeg)%MC_ROUTE%molecule%Q(1:nMolecule%MC_ROUTE)
      case default; ierr=20; message=trim(message)//'reach depth needs the KW, MC or DW routing method'; return
    end select
    nNode = size(qProfile)
    if(maxval(qProfile) > 0._rkind .and. reachArea > 0._rkind)then
      qLatOut = max(net%qOut(iSeg) - qProfile(nNode), 0._rkind)
      if(allocated(aNode)) deallocate(aNode)
      allocate(aNode(nNode))
      do iNode=1,nNode
        qNode = max(qProfile(iNode), 0._rkind) + qLatOut*real(iNode-1,rkind)/real(nNode-1,rkind)
        yNode = 0._rkind
        if(qNode > 0._rkind) &
          yNode = flow_depth(qNode, wetWidth, core%param(iSeg)%SIDE_SLOPE, core%param(iSeg)%R_SLOPE, core%param(iSeg)%R_MAN_N, &
                             zf=core%param(iSeg)%FLDP_SLOPE, bankDepth=core%param(iSeg)%R_DEPTH)
        aNode(iNode) = flow_area(yNode, wetWidth, core%param(iSeg)%SIDE_SLOPE, zf=core%param(iSeg)%FLDP_SLOPE, bankDepth=core%param(iSeg)%R_DEPTH)
      end do
      ! trapezoid rule over the evenly spaced nodes
      net%vol(iSeg)   = net%length(iSeg)*(sum(aNode) - 0.5_rkind*(aNode(1) + aNode(nNode)))/real(nNode-1,rkind)
      net%depth(iSeg) = net%vol(iSeg)/reachArea
    else
      ! a headwater reach fed at its outlet, or a reach too short to route: the outflow at normal depth
      net%depth(iSeg) = yNorm
      net%vol(iSeg)   = yNorm*reachArea
    endif
    if(net%qOut(iSeg) > 0._rkind)then
      aFlow = flow_area(max(net%depth(iSeg),yNorm), wetWidth, core%param(iSeg)%SIDE_SLOPE, &
                        zf=core%param(iSeg)%FLDP_SLOPE, bankDepth=core%param(iSeg)%R_DEPTH)
      net%velocity(iSeg) = net%qOut(iSeg)/max(aFlow, minVol)
    else
      net%velocity(iSeg) = 0._rkind
    endif
  end do

  end associate
  end subroutine get_mizuroute_reach_hydraulics

  !-----------------------------------------------------------------------
  ! Reach roughness before a routing step: the ice cover of the stream column
  !-----------------------------------------------------------------------
  ! Wanders et al. (2019), after Winsemius et al. (2013): the Manning n of the
  ! reach is the composite of the bed and the surfaces the water also touches,
  ! weighted by their wetted perimeters,
  !     n = [ (Pc nc^1.5 + Pf nf^1.5 + w ni^1.5) / (Pc + Pf + w) ]^(1/1.5)
  ! with Pc the wetted perimeter of the channel, Pf that of the floodplain
  ! (eq 11, nf = 0.1 for floodways with timber and underbrush) and w the width
  ! of the ice cover, which rests on the whole water surface (eq 12), with the
  ! roughness of the underside of the ice from Nezhikovskiy (1964),
  !     ni = 0.0493 h^-0.23 z^0.57                                     (eq 13)
  ! for a water depth h and an ice thickness z. The cover also adds w to the
  ! wetted perimeter; the routing computes its hydraulic radius from the bed
  ! alone, so the perimeter it adds goes into the n it is handed, n_eff = n
  ! [(Pc+Pf+w)/(Pc+Pf)]^(2/3), which gives the same Manning velocity. A cover
  ! thinner than the breakup thickness is not there (the column removed it):
  ! broken ice moves with the water and does not change the roughness. The
  ! floodplain term is inert until the coupled build exposes the floodplain
  ! geometry (the bankfull depth is then far above the water). The depth and
  ! cover are those the column had after the last network pass.
  subroutine set_mizuroute_reach_roughness(summaStruct, ierr, message)
  USE hydraulic, only: Pwet, Btop
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  integer(i4b)                         :: iSeg
  real(rkind)                          :: h, z             ! water depth beneath the ice, ice thickness (m)
  real(rkind)                          :: Pc, Pf, w        ! wetted perimeters of the channel and floodplain, width of the ice cover (m)
  real(rkind)                          :: ni, n            ! Manning n of the ice underside and of the composite (s m-1/3)
  real(rkind), parameter               :: nFloodplain = 0.1_rkind  ! Manning n of the floodplain (s m-1/3), Wanders et al. (2019)
  real(rkind), parameter               :: minDepth = 0.01_rkind    ! depth below which the ice roughness is not evaluated (m)

  ierr = 0
  message = 'set_mizuroute_reach_roughness/'
  associate(net => summaStruct%stream_net, core => summaStruct%mizu_domain%river_network%core)

  do iSeg=1,net%nSeg
    if(net%ixDOM(iSeg) < 1) cycle
    z = net%iceThick(iSeg)
    h = max(net%liqDepth(iSeg), minDepth)
    associate(b => core%param(iSeg)%R_WIDTH, zc => core%param(iSeg)%SIDE_SLOPE, &
              zf => core%param(iSeg)%FLDP_SLOPE, bankDepth => core%param(iSeg)%R_DEPTH)
      Pc = Pwet(min(h, bankDepth), b, zc, zf=zf, bankDepth=bankDepth)
      Pf = Pwet(h, b, zc, zf=zf, bankDepth=bankDepth) - Pc
      w  = merge(Btop(h, b, zc, zf=zf, bankDepth=bankDepth), 0._rkind, z > 0._rkind)
    end associate
    if(z > 0._rkind)then
      ni = 0.0493_rkind * h**(-0.23_rkind) * z**0.57_rkind
    else
      ni = 0._rkind
    end if
    n = ( (Pc*net%manN(iSeg)**1.5_rkind + Pf*nFloodplain**1.5_rkind + w*ni**1.5_rkind)/(Pc + Pf + w) )**(1._rkind/1.5_rkind)
    net%manNeff(iSeg) = n * ((Pc + Pf + w)/(Pc + Pf))**(2._rkind/3._rkind)
    core%param(iSeg)%R_MAN_N = net%manNeff(iSeg)
  end do

  end associate
  end subroutine set_mizuroute_reach_roughness

  !-----------------------------------------------------------------------
  ! Remap the energy flux carried by the GRU runoff onto the reaches
  !-----------------------------------------------------------------------
  ! The energy flux density (W m-2) goes through the same spatial remapping
  ! and basin-to-reach aggregation as the runoff depth, so dividing by the
  ! reach lateral inflow gives its flow-weighted temperature.
  subroutine remap_lateral_energy(summaStruct, ierr, message)
  USE process_remap_module, only: remap_runoff
  USE process_remap_module, only: basin2reach
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  real(rkind), allocatable             :: qSave(:)         ! the runoff, put back after the remapping
  real(rkind), allocatable             :: basinNrg(:)      ! energy flux density on the routing HRUs (W m-2)
  real(rkind), parameter               :: rhoCp = iden_water*Cp_water ! rho_w * Cp_w (J m-3 K-1)
  real(rkind), parameter               :: minFlow = 1.e-12_rkind
  integer(i4b)                         :: iSeg
  character(len=256)                   :: cmessage

  ierr = 0
  message = 'remap_lateral_energy/'
  associate(net => summaStruct%stream_net, info => summaStruct%config%mizu_info, &
            core => summaStruct%mizu_domain%river_network%core, domain => summaStruct%mizu_domain)

  allocate(basinNrg(size(core%runoff%basinRunoff)), stat=ierr)
  if(ierr/=0)then; message=trim(message)//'problem allocating basinNrg'; return; endif

  ! the energy flux density takes the place of the runoff for the remapping, then the runoff is restored
  qSave = core%runoff%sim
  core%runoff%sim(:) = summaStruct%coupling(:)%esim
  if(info%do_remapping)then
    call remap_runoff(core%runoff, domain%remap%routing, basinNrg, ierr, cmessage)
    if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif
  else
    basinNrg = core%runoff%sim
  endif
  core%runoff%sim = qSave

  ! aggregate to the reaches (W), no lower limit since this is not a runoff
  call basin2reach(basinNrg, core%ntopo, core%param, net%eLat, ierr, cmessage, limitRunoff=.false.)
  if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

  do iSeg=1,net%nSeg
    if(net%qLat(iSeg) > minFlow)then
      net%tLat(iSeg) = max(net%eLat(iSeg)/(rhoCp*net%qLat(iSeg)), Tfreeze)
    else
      net%tLat(iSeg) = Tfreeze
    endif
  end do

  end associate
  end subroutine remap_lateral_energy

  !----------------------------------------------------------------------- 
  ! Switch on the reach water budget and runoff delivery map used by a water-quality coupler
  !-----------------------------------------------------------------------
  subroutine init_mizuroute_wq_from_summa(summaStruct, ierr, message)
  USE wq_exchange_module, only: init_wq_exchange
  type(summa1_type_dec), intent(inout) :: summaStruct
  integer(i4b),          intent(out)   :: ierr
  character(*),          intent(out)   :: message
  character(len=256) :: cmessage

  ierr = 0
  message = 'init_mizuroute_wq_from_summa/'
  if(summaStruct%config%mizu_info%mrout%is_lake_sim)then
    message=trim(message)//'OpenWQ cannot be used with mizuRoute lakes (is_lake_sim): the reach water budget has no lake precipitation or evaporation'
    ierr=20; return
  endif
  call init_wq_exchange(summaStruct%mizu_domain%river_network, &
                        summaStruct%mizu_domain%remap%routing, &
                        summaStruct%config%mizu_info%do_remapping, &
                        ierr, cmessage)
  if(ierr/=0)then; message=trim(message)//trim(cmessage); return; endif

  end subroutine init_mizuroute_wq_from_summa

end module mizuroute_coupling

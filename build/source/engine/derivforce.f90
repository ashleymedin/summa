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

module derivforce_module

! data types
USE nr_type
USE build_options,only:ngen_forcing_active                  ! flag for forcing supplied by the NextGen framework
USE data_types,only:var_dlength                             ! data structure: x%var(:)%dat (rkind)
USE data_types,only:var_d                                   ! data structure: x%var(:)     (rkind)
USE data_types,only:var_i                                   ! data structure: x%var(:)     (i4b)

! model constants
USE multiconst,only:Tfreeze                                 ! freezing point of pure water (K)
USE multiconst,only:sb                                      ! Stefan Boltzman constant (W m-2 K-4)
USE multiconst,only:secprday                                ! number of seconds in a day
USE multiconst,only:secprhour                               ! number of seconds in an hour
USE multiconst,only:minprhour                               ! number of minutes in an hour

! global time information
USE globalData,only:refJulDay                               ! reference time (fractional julian days)
USE globalData,only:data_step                               ! length of the data step (s)
USE globalData,only:nSpecBand                               ! number of spectral bands
USE globalData,only:realMissing                             ! missing real number

! model decisions
USE globalData,only:model_decisions                         ! model decision structure
USE var_lookup,only:iLookDECISIONS                          ! named variables for elements of the decision structure

! named variables for structure elements
USE var_lookup,only:iLookTIME,iLookATTR                     ! named variables for structure elements
USE var_lookup,only:iLookPARAM,iLookFORCE                   ! named variables for structure elements
USE var_lookup,only:iLookPROG,iLookDIAG,iLookFLUX           ! named variables for structure elements

! look-up values for the choice of the time zone information
USE globalData,only:ncTime,utcTime,localTime                ! time zone info: as in NetCDF file, UTC, or local

! look-up values for the choice of snow albedo options
USE mDecisions_module,only:  &
 constDens,                  &    ! Constant new snow density
 anderson,                   &    ! Anderson 1976
 hedAndPom,                  &    ! Hedstrom and Pomeroy (1998), expoential increase
 pahaut_76                        ! Pahaut 1976, wind speed dependent (derived from Col de Porte, French Alps)

! privacy
implicit none
private
public::derivforce
public::calcPotentialEvap_Oudin2005
contains

 ! ************************************************************************************************
 ! public subroutine derivforce: compute derived forcing data
 ! ************************************************************************************************
 subroutine derivforce(is_glac, is_wetland, on_water, has_canopy, uplandSWE, forc_data,attr_data,mpar_data, prog_data,diag_data,flux_data,tmZoneOffsetFracDay,err,message)
 USE sunGeomtry_module,only:clrsky_rad                            ! compute cosine of the solar zenith angle
 USE convert_funcs_module,only:vapPress                           ! compute vapor pressure of air (Pa)
 USE convert_funcs_module,only:SPHM2RELHM,RELHM2SPHM,WETBULBTMP   ! conversion functions
 USE convert_funcs_module,only:MSLP2AIRP,AIRP2MSLP                ! compute air pressure using mean sea level pressure and elevation
 USE snow_utils_module,only:templiquid                            ! functions to compute temperature/liquid water
 USE time_utils_module,only:compcalday                            ! convert julian day to calendar date
 USE summaFileManager,only: NC_TIME_ZONE                          ! time zone option from control file
 ! compute derived forcing data variables
 implicit none
 ! input variables
 logical(lgt),intent(in)              :: is_glac                       ! clean-ice glacier domain: glacier wind and air cooling apply (debris recouples the air)
 logical(lgt),intent(in)              :: is_wetland                    ! flag to indicate if is a wetland domain
 logical(lgt),intent(in)              :: on_water                      ! flag for a wetland or stream domain, whose snow falls on water or its ice
 logical(lgt),intent(in)              :: has_canopy                    ! flag to indicate if the domain can have a vegetation canopy
 real(rkind),intent(in)               :: uplandSWE                     ! SWE of the HRU's upland domain, 0 without one (kg m-2)
 type(var_d),intent(inout)            :: forc_data                     ! vector of forcing data for a given time step
 type(var_d),intent(in)               :: attr_data                     ! vector of model attributes
 type(var_dlength),intent(in)         :: mpar_data                     ! vector of model parameters
 type(var_dlength),intent(in)         :: prog_data                     ! data structure of model prognostic variables for a local HRU
 ! output variables
 type(var_dlength),intent(inout)      :: diag_data                     ! data structure of model diagnostic variables for a local HRU
 type(var_dlength),intent(inout)      :: flux_data                     ! data structure of model fluxes for a local HRU
 real(rkind),intent(inout)            :: tmZoneOffsetFracDay           ! time zone offset in fraction of days
 integer(i4b),intent(out)             :: err                           ! error code
 character(*),intent(out)             :: message                       ! error message
 ! local time
 integer(i4b)                         :: jyyy,jm,jd                    ! year, month, day
 integer(i4b)                         :: jh,jmin                       ! hour, minute
 real(rkind)                          :: dsec                          ! double precision seconds (not used)
 real(rkind)                          :: timeOffset                    ! time offset from Grenwich (days)
 real(rkind)                          :: julianTime                    ! local julian time
 ! cosine of the solar zenith angle
 real(rkind)                          :: ahour                         ! hour at start of time step
 real(rkind)                          :: dataStep                      ! data step (hours)
 real(rkind)                          :: slope                         ! slope of the domain's mean gradient (degrees)
 real(rkind)                          :: hriSlope                      ! average radiation index on the slope over time step DT
 real(rkind)                          :: cosSlope                      ! average cosine of the sun's incidence on the slope over time step DT (not used)
 real(rkind)                          :: directRatio                   ! direct beam on the slope relative to flat ground, per horizontal area (-)
 real(rkind)                          :: slopeRatio                    ! total shortwave on the slope relative to flat ground (-)
 real(rkind),parameter                :: solarConstant=1367._rkind     ! direct beam above the atmosphere (W m-2)
 real(rkind)                          :: hri                           ! average radiation index over time step DT
 ! general local variables
 character(len=256)                   :: cmessage                      ! error message for downwind routine
 real(rkind),parameter                :: co2Factor=355.e-6_rkind       ! empirical factor to obtain partial pressure of co2
 real(rkind),parameter                :: o2Factor=0.209_rkind          ! empirical factor to obtain partial pressure of o2
 real(rkind),parameter                :: minMeasHeight=1._rkind        ! minimum measurement height (m)
 real(rkind),parameter                :: bareMeasHeight=2._rkind       ! measurement height over a domain without a canopy (m), that of the on-ice air the glacier factors give at Gulkana Site B
 real(rkind)                          :: relhum                        ! relative humidity (-)
 real(rkind)                          :: spechumAloft                  ! specific humidity above the shallow surface layer (g g-1)
 real(rkind)                          :: spechumSfc                    ! specific humidity at saturation over melting ice (g g-1)
 real(rkind)                          :: fracrain                      ! fraction of precipitation that falls as rain
 real(rkind)                          :: maxFrozenSnowTemp             ! maximum temperature of snow when the snow is predominantely frozen (K)
 real(rkind),parameter                :: unfrozenLiq=0.01_rkind        ! unfrozen liquid water used to compute maxFrozenSnowTemp (-)
 real(rkind),parameter                :: eps=epsilon(fracrain)         ! a number that is almost negligible
 real(rkind)                          :: Tmin,Tmax                     ! minimum and maximum wet bulb temperature in the time step (K)
 real(rkind),parameter                :: pomNewSnowDenMax=150._rkind   ! Upper limit for new snow density limit in Hedstrom and Pomeroy 1998. 150 was used because at was the highest observed density at air temperatures used in this study. See Figure 4 of Hedstrom and Pomeroy (1998).
 real(rkind),parameter                :: andersonWarmDenLimit=2._rkind ! Upper air temperature limit in Anderson (1976) new snow density (C)
 real(rkind),parameter                :: andersonColdDenLimit=15._rkind! Lower air temperature limit in Anderson (1976) new snow density (C)
 real(rkind),parameter                :: andersonDenScal=1.5_rkind     ! Scalar parameter in Anderson (1976) new snow density function (-)
 real(rkind),parameter                :: pahautDenWindScal=0.5_rkind   ! Scalar parameter for wind impacts on density using Pahaut (1976) function (-)
 real(rkind)                          :: airpres_base                  ! air pressure at the base elevation (Pa)
 real(rkind)                          :: katabaticCooling              ! air temperature removed by the surface layer, glacier or pooled cold air (K)
 real(rkind)                          :: fetch                         ! open distance over the water, a reach's width or the root of a wetland's area (m)
 real(rkind),parameter                :: fullFetch=300._rkind          ! fetch at which blowing snow is 95% developed (Takeuchi, 1980) (m)
 real(rkind),parameter                :: poolSnowFull=50._rkind        ! upland SWE above which the pooling is full (kg m-2)
 real(rkind)                          :: airtempHRU                    ! air temperature at the HRU elevation (K)
 real(rkind)                          :: airpresHRU                    ! air pressure at the HRU elevation (Pa)
 real(rkind)                          :: airtempDOM                    ! air temperature lapsed to the domain elevation, before katabatic cooling (K)
 ! ************************************************************************************************
 ! associate local variables with the information in the data structures
 associate(&
 ! model parameters
 Frad_vis                => mpar_data%var(iLookPARAM%Frad_vis)%dat(1)             , & ! fraction radiation absorbed in visible part of spectrum (-)
 directScale             => mpar_data%var(iLookPARAM%directScale)%dat(1)          , & ! scaling factor for fractional driect radiaion parameterization (-)
 Frad_direct             => mpar_data%var(iLookPARAM%Frad_direct)%dat(1)          , & ! maximum fraction direct radiation (-)
 minwind                 => mpar_data%var(iLookPARAM%minwind)%dat(1)              , & ! minimum windspeed (m s-1)
 snowfrz_scale           => mpar_data%var(iLookPARAM%snowfrz_scale)%dat(1)        , & ! freezing curve parameter for snow (K-1)
 tempCritRain            => mpar_data%var(iLookPARAM%tempCritRain)%dat(1)         , & ! critical temperature where precipitation is rain (K)
 tempRangeTimestep       => mpar_data%var(iLookPARAM%tempRangeTimestep)%dat(1)    , & ! temperature range over the time step (K)
 frozenPrecipMultip      => mpar_data%var(iLookPARAM%frozenPrecipMultip)%dat(1)   , & ! frozen precipitation multiplier (-)
 liquidPrecipMultip      => mpar_data%var(iLookPARAM%liquidPrecipMultip)%dat(1)   , & ! rainfall multiplier (-)
 newSnowDenMin           => mpar_data%var(iLookPARAM%newSnowDenMin)%dat(1)        , & ! minimum new snow density (kg m-3)
 lakeSnowDensity         => mpar_data%var(iLookPARAM%lakeSnowDensity)%dat(1)      , & ! density of new snow on a wide wetland or stream, wind-packed (kg m-3)
 newSnowDenMult          => mpar_data%var(iLookPARAM%newSnowDenMult)%dat(1)       , & ! multiplier for new snow density (kg m-3)
 newSnowDenScal          => mpar_data%var(iLookPARAM%newSnowDenScal)%dat(1)       , & ! scaling factor for new snow density (K)
 constSnowDen            => mpar_data%var(iLookPARAM%constSnowDen)%dat(1)         , & ! Constant new snow density (kg m-3)
 newSnowDenAdd           => mpar_data%var(iLookPARAM%newSnowDenAdd)%dat(1)        , & ! Pahaut 1976, additive factor for new snow density (kg m-3)
 newSnowDenMultTemp      => mpar_data%var(iLookPARAM%newSnowDenMultTemp)%dat(1)   , & ! Pahaut 1976, multiplier for new snow density applied to air temperature (kg m-3 K-1)
 newSnowDenMultWind      => mpar_data%var(iLookPARAM%newSnowDenMultWind)%dat(1)   , & ! Pahaut 1976, multiplier for new snow density applied to wind speed (kg m-7/2 s-1/2)
 newSnowDenMultAnd       => mpar_data%var(iLookPARAM%newSnowDenMultAnd)%dat(1)    , & ! Anderson 1976, multiplier for new snow density for Anderson function (K-1)
 newSnowDenBase          => mpar_data%var(iLookPARAM%newSnowDenBase)%dat(1)       , & ! Anderson 1976, base value that is rasied to the (3/2) power (K)
 glacierWindFactor       => mpar_data%var(iLookPARAM%glacierWindFactor)%dat(1)    , & ! wind speed factor to account for glacier sheltering and katabatic wind profile (-)
 glacierTempReduction    => mpar_data%var(iLookPARAM%glacierTempReduction)%dat(1) , & ! air temperature factor decrease to account for down-glacier katabatic wind (-)
 wetlandPoolCooling      => mpar_data%var(iLookPARAM%wetlandPoolCooling)%dat(1)   , & ! cold-air pooling over a wetland while its HRU's upland holds snow (K)
 streamShadeFrac         => mpar_data%var(iLookPARAM%streamShadeFrac)%dat(1)      , & ! fraction of a stream's sky hidden by its banks and valley walls (-)
 precipElevGrad          => mpar_data%var(iLookPARAM%precipElevGrad)%dat(1)       , & ! fractional change in precipitation per metre above the HRU elevation (m-1)
 tempLapseRate           => mpar_data%var(iLookPARAM%tempLapseRate)%dat(1)        , & ! air temperature decrease per metre above the HRU elevation (K m-1)
 ! radiation geometry variables
 latitude                => attr_data%var(iLookATTR%latitude)                     , & ! latitude (degrees north)
 longitude               => attr_data%var(iLookATTR%longitude)                    , & ! longitude (degrees east)
 net_slope               => prog_data%var(iLookPROG%DOMnet_slope)%dat(1)          , & ! tan slope of the domain's mean gradient (-)
 DOMarea                 => prog_data%var(iLookPROG%DOMarea)%dat(1)               , & ! area of the domain (m2)
 streamWidth             => diag_data%var(iLookDIAG%scalarStreamWidth)%dat(1)     , & ! full width of the reach (m)
 aspect                  => prog_data%var(iLookPROG%DOMaspect)%dat(1)             , & ! azimuth the domain's mean gradient falls toward, degrees E of N (degrees)
 cosZenith               => diag_data%var(iLookDIAG%scalarCosZenith)%dat(1)       , & ! average cosine of the zenith angle over time step DT
 ! elevation variables to adjust forcings (assuming forcings are at the HRU mean elevation)
 elevation               => attr_data%var(iLookATTR%elevation)                    , & ! mean elevation of HRU (m)
 DOMelev                 => prog_data%var(iLookPROG%DOMelev)%dat(1)               , & ! mean elevation of the domain in the HRU (m)
 ! measurement height
 mHeight                 => attr_data%var(iLookATTR%mHeight)                      , & ! measurement height (m)
 adjMeasHeight           => diag_data%var(iLookDIAG%scalarAdjMeasHeight)%dat(1)   , & ! adjusted measurement height for cases snowDepth>mHeight (m)
 scalarSnowDepth         => prog_data%var(iLookPROG%scalarSnowDepth)%dat(1)       , & ! snow depth on the ground surface (m)
 heightCanopyTop         => mpar_data%var(iLookPARAM%heightCanopyTop)%dat(1)      , & ! height of the top of the canopy layer (m)
 ! model time
 secondsSinceRefTime     => forc_data%var(iLookFORCE%time)                        , & ! time = seconds since reference time
 ! model forcing data
 SWRadAtm                => forc_data%var(iLookFORCE%SWRadAtm)                    , & ! downward shortwave radiation (W m-2)
 LWRadAtm                => forc_data%var(iLookFORCE%LWRadAtm)                    , & ! downward longwave radiation (W m-2)
 airtemp                 => forc_data%var(iLookFORCE%airtemp)                     , & ! air temperature at 2 meter height (K)
 windspd                 => forc_data%var(iLookFORCE%windspd)                     , & ! wind speed at 10 meter height (m s-1)
 airpres                 => forc_data%var(iLookFORCE%airpres)                     , & ! air pressure at 2 meter height (Pa)
 spechum                 => forc_data%var(iLookFORCE%spechum)                     , & ! specific humidity at 2 meter height (g g-1)
 pptrate                 => forc_data%var(iLookFORCE%pptrate)                     , & ! precipitation rate (kg m-2 s-1)
 ! derived model forcing data
 scalarO2air             => diag_data%var(iLookDIAG%scalarO2air)%dat(1)           , & ! atmospheric o2 concentration (Pa)
 scalarCO2air            => diag_data%var(iLookDIAG%scalarCO2air)%dat(1)          , & ! atmospheric co2 concentration (Pa)
 windspd_x               => diag_data%var(iLookDIAG%windspd_x)%dat(1)             , & ! wind speed at 10 meter height in x-direction (m s-1)
 windspd_y               => diag_data%var(iLookDIAG%windspd_y)%dat(1)             , & ! wind speed at 10 meter height in y-direction (m s-1)
 ! radiation variables
 scalarFractionDirect    => diag_data%var(iLookDIAG%scalarFractionDirect)%dat(1)  , & ! fraction of direct radiation (0-1)
 spectralIncomingDirect  => flux_data%var(iLookFLUX%spectralIncomingDirect)%dat   , & ! downwelling direct shortwave radiation for each waveband (W m-2)
 spectralIncomingDiffuse => flux_data%var(iLookFLUX%spectralIncomingDiffuse)%dat  , & ! downwelling diffuse shortwave radiation for each waveband (W m-2)
 ! snow accumulation variables
 rainfall                => flux_data%var(iLookFLUX%scalarRainfall)%dat(1)        , & ! computed rainfall rate (kg m-2 s-1)
 snowfall                => flux_data%var(iLookFLUX%scalarSnowfall)%dat(1)        , & ! computed snowfall rate (kg m-2 s-1)
 VPair                   => diag_data%var(iLookDIAG%scalarVPair)%dat(1)           , & ! vapor pressure of the air above the vegetation canopy (Pa)
 twetbulb                => diag_data%var(iLookDIAG%scalarTwetbulb)%dat(1)        , & ! wet bulb temperature (K)
 snowfallTemp            => diag_data%var(iLookDIAG%scalarSnowfallTemp)%dat(1)    , & ! computed temperature of fresh snow (K)
 newSnowDensity          => diag_data%var(iLookDIAG%scalarNewSnowDensity)%dat(1)    & ! computed density of new snow (kg m-3)
 ) ! (associating local variables with the information in the data structures)

 ! initialize error control
 err=0; message="derivforce/"

 ! the forcing as given, at the HRU elevation
 airtempHRU = airtemp
 airpresHRU = airpres

 ! NGEN wants the wind inputted as two components, if not inputting NGEN forcing let the y direction be 0
 if(ngen_forcing_active)then
   windspd = sqrt(windspd_x**2_i4b + windspd_y**2_i4b)
 else
   windspd_x = windspd
   windspd_y = 0._rkind
 endif
 
 ! adjust wind speed and air temperature for glacier katabatic winds, should be related to fetch length
 ! NOTE: Eventually want to have a separate katabatic wind model, but this is a simple first-order approach 
 ! see e.g. Radic et al., 2017, https://doi.org/10.5194/tc-11-2897-2017, following Oerlemans and Grisogono (2002)
 ! NOTE2: Should make dependent on the glacier geometry so wind speed increases and temperature decreases are larger down-glacier
 katabaticCooling = 0._rkind
 if (is_wetland) then ! cold air drains off snow-covered slopes and pools over the water, fading as the upland snow goes
  katabaticCooling = wetlandPoolCooling*min(1._rkind, uplandSWE/poolSnowFull)
  airtemp = airtemp - katabaticCooling
 endif
 if (is_glac) then
  windspd   = windspd   * glacierWindFactor
  windspd_x = windspd_x * glacierWindFactor
  windspd_y = windspd_y * glacierWindFactor
  if (airtemp>Tfreeze) then
   katabaticCooling = (1._rkind - glacierTempReduction)*(airtemp - Tfreeze)
   airtemp = airtemp - katabaticCooling
  endif
 endif

 ! ensure wind speed is above a prescribed minimum value
 if(windspd < minwind) then
   if(ngen_forcing_active)then
     if (windspd .ne. 0) then
       windspd_x = windspd_x * (minwind/windspd)
       windspd_y = windspd_y * (minwind/windspd)
     else
       windspd_x = minwind
       windspd_y = 0._rkind
     endif
   else
     windspd_x = minwind
     windspd_y = 0._rkind
   endif
   windspd=minwind 
 endif

 ! check spectral dimension
 if(size(spectralIncomingDirect) /= nSpecBand .or. size(spectralIncomingDiffuse) /= nSpecBand)then
  write(message,'(a,i0,a)') trim(message)//'expect ', nSpecBand, 'spectral classes for radiation'
  err=20; return
 end if

 ! Ensure measurement height is above the snow surface
 ! a domain without a canopy (glacier, wetland, stream) takes screen-level air above its snow, not the HRU's height above its vegetation
 if (.not. has_canopy) then
  adjMeasHeight = scalarSnowDepth + bareMeasHeight
 else
  adjMeasHeight = max(mHeight, scalarSnowDepth + minMeasHeight)
 endif
 
 ! Ensure measurement height is above the vegetation canopy
 if(has_canopy)then
   adjMeasHeight = max(adjMeasHeight, heightCanopyTop + minMeasHeight)
 endif
 
 ! Air pressure is assumed to be at the HRU mean elevation, so adjust to the domain mean elevation.
 if(DOMelev /= elevation)then
  airpres_base = AIRP2MSLP(airpres, elevation)
  airpres = MSLP2AIRP(airpres_base, DOMelev)
 endif

 ! compute the partial pressure of o2 and co2
 scalarCO2air = co2Factor * airpres  ! atmospheric co2 concentration (Pa)
 scalarO2air  = o2Factor * airpres   ! atmospheric o2 concentration (Pa)

 ! determine timeOffset based on tmZoneInfo option number`
 select case(trim(NC_TIME_ZONE))
  ! Time zone information from NetCDF file
  case('ncTime')
   timeOffset = longitude/360._rkind - tmZoneOffsetFracDay ! time offset in days
  ! All times in UTC
  case('utcTime')
   timeOffset = longitude/360._rkind  ! time offset in days
  ! All times local
  case('localTime')
   timeOffset = 0._rkind  ! time offset in days
  case default; message=trim(message)//'unable to identify option for tmZoneInfo'; err=20; return
 end select ! identifying option tmZoneInfo

 ! constrain timeOffset so that it is in the [-0.5, 0.5] range
 if(timeOffset<-0.5)then
  timeOffset = timeOffset+1
 else if(timeOffset>0.5)then
  timeOffset = timeOffset-1
 endif

 ! compute the local time
 julianTime = secondsSinceRefTime/secprday + refJulDay ! julian time (days)

 ! convert julian day to year/month/day/hour/minute
 call compcalday(julianTime+timeOffset,          & ! input  = julian day
                 jyyy,jm,jd,jh,jmin,dsec,        & ! output = year, month, day, hour, minute, second
                 err,cmessage)                     ! output = error control
 if(err/=0)then; message=trim(message)//trim(cmessage); return; end if

 ! compute the decimal hour at the start of the time step
 dataStep = data_step/secprhour  ! time step (hours)
 ahour    = real(jh,kind(rkind)) + real(jmin,kind(rkind))/minprhour - data_step/secprhour  ! decimal hour (start of the step)

 ! compute the cosine of the solar zenith angle (the radiation index of flat ground)
 call clrsky_rad(jm,jd,ahour,dataStep,         &  ! intent(in): time variables
                 0._rkind,0._rkind,latitude,   &  ! intent(in): location variables
                 hri,cosZenith)                   ! intent(out): radiation index and cosine of the solar zenith angle

 ! ensure solar radiation is non-negative
 if(SWRadAtm < 0._rkind) SWRadAtm = 0._rkind
 ! compute the fraction of direct radiation using the parameterization of Nijssen and Lettenmaier (1999)
 if(cosZenith > 0._rkind)then
  scalarFractionDirect = Frad_direct*cosZenith/(cosZenith + directScale)
 else
  scalarFractionDirect = 0._rkind
 end if

 ! the direct beam falls on the domain's slope, no stronger than the beam above the atmosphere; flat ground if the aspect is 0 or missing
 if(aspect > 0._rkind .and. net_slope > 0._rkind .and. SWRadAtm*scalarFractionDirect > 0._rkind)then
  slope = atan(net_slope)*180._rkind/PI_D
  call clrsky_rad(jm,jd,ahour,dataStep, slope,aspect,latitude, hriSlope,cosSlope)
  directRatio = max(0._rkind, min(hriSlope/cosZenith, solarConstant*hriSlope/(SWRadAtm*scalarFractionDirect)))
  slopeRatio  = 1._rkind - scalarFractionDirect + scalarFractionDirect*directRatio
  scalarFractionDirect = scalarFractionDirect*directRatio/max(slopeRatio, tiny(slopeRatio))
  SWRadAtm    = SWRadAtm*slopeRatio
 end if

 ! compute direct shortwave and diffuse radiation, in the visible and near-infra-red part of the spectrum
 spectralIncomingDirect(1)  = SWRadAtm*scalarFractionDirect*Frad_vis                         ! (direct vis)
 spectralIncomingDirect(2)  = SWRadAtm*scalarFractionDirect*(1._rkind - Frad_vis)               ! (direct nir)
 spectralIncomingDiffuse(1) = SWRadAtm*(1._rkind - scalarFractionDirect)*Frad_vis              ! (diffuse vis)
 spectralIncomingDiffuse(2) = SWRadAtm*(1._rkind - scalarFractionDirect)*(1._rkind - Frad_vis)    ! (diffuse nir)

 ! adjust the air temperature to the domain mean elevation
 airtemp = airtemp - (DOMelev - elevation) * tempLapseRate
 ! linear in elevation, so the area-weighted domains keep the HRU's precipitation; a wetland takes the HRU's own
 if(.not.is_wetland) pptrate = pptrate * max(0._rkind, 1._rkind + precipElevGrad * (DOMelev - elevation))
 ! the HRU's relative humidity and sky emissivity carried to the domain's temperature and pressure
 if(DOMelev /= elevation)then
  airtempDOM = airtempHRU - (DOMelev - elevation) * tempLapseRate
  spechum  = RELHM2SPHM(min(1._rkind, SPHM2RELHM(spechum, airpresHRU, airtempHRU)), airpres, airtempDOM)
  LWRadAtm = LWRadAtm * (airtempDOM/airtempHRU)**4
 endif

 ! a stream's banks and valley walls hide part of its sky: they block that share of the sun and radiate at the air temperature
 if(on_water .and. .not.is_wetland .and. streamShadeFrac > 0._rkind)then
  SWRadAtm                = (1._rkind - streamShadeFrac)*SWRadAtm
  spectralIncomingDirect  = (1._rkind - streamShadeFrac)*spectralIncomingDirect
  spectralIncomingDiffuse = (1._rkind - streamShadeFrac)*spectralIncomingDiffuse
  LWRadAtm                = (1._rkind - streamShadeFrac)*LWRadAtm + streamShadeFrac*sb*airtemp**4
 endif

 ! the shallow surface layer over melting ice is as much closer in vapour to the saturated surface as in temperature
 spechumAloft = spechum
 if(is_glac .and. katabaticCooling > 0._rkind)then
  spechumSfc = RELHM2SPHM(1._rkind, airpres, Tfreeze)
  spechum    = spechumSfc + glacierTempReduction*(spechum - spechumSfc)
 end if

 ! compute relative humidity (-)
 relhum   = SPHM2RELHM(spechum, airpres, airtemp)
 ! if relative humidity exceeds saturation, then set relative and specific humidity to saturation
 if(relhum > 1._rkind)then
  relhum  = 1._rkind
  spechum = RELHM2SPHM(relhum, airpres, airtemp)
 end if

 ! compute vapor pressure of the air above the vegetation canopy (Pa)
 VPair = vapPress(spechum,airpres)

 ! compute wet bulb temperature (K), above the shallow surface layer, so the phase is set by the air aloft
 if(katabaticCooling > 0._rkind)then
  twetbulb = WETBULBTMP(airtemp + katabaticCooling, min(1._rkind, SPHM2RELHM(spechumAloft, airpres, airtemp + katabaticCooling)), airpres)
 else
  twetbulb = WETBULBTMP(airtemp, relhum, airpres)
 end if

 ! compute the maximum temperature of snow when the snow is predominantely frozen (K)
 maxFrozenSnowTemp = templiquid(unfrozenLiq,snowfrz_scale)

 ! compute fraction of rain and temperature of fresh snow
 Tmin = twetbulb - tempRangeTimestep/2._rkind
 Tmax = twetbulb + tempRangeTimestep/2._rkind
 if(Tmax < tempCritRain)then
  fracrain     = 0._rkind
  snowfallTemp = twetbulb
 elseif(Tmin > tempCritRain)then
  fracrain     = 1._rkind
  snowfallTemp = maxFrozenSnowTemp
 else
  fracrain     = (Tmax - tempCritRain)/(Tmax - Tmin)
  snowfallTemp = 0.5_rkind*(Tmin + maxFrozenSnowTemp)
 end if

 ! ensure that snowfall temperature creates predominantely solid precipitation
 snowfallTemp      = min(maxFrozenSnowTemp,snowfallTemp) ! snowfall temperature

 ! ensure precipitation rate can be resolved by the data model
 if(pptrate<eps)then
  ! set rainfall and snowfall to zero
  rainfall     = 0._rkind
  snowfall     = 0._rkind
 else
  ! compute rainfall and snowfall
  rainfall = fracrain*pptrate*liquidPrecipMultip
  snowfall = (1._rkind - fracrain)*pptrate*frozenPrecipMultip
 end if

 ! compute density of new snow
 if(snowfall > tiny(fracrain))then
  ! Determine which method to use
  select case(model_decisions(iLookDECISIONS%snowDenNew)%iDecision)
   ! Hedstrom and Pomeroy 1998
   case(hedAndPom)
    newSnowDensity = min(pomNewSnowDenMax,newSnowDenMin + newSnowDenMult*exp((airtemp-Tfreeze)/newSnowDenScal))  ! new snow density (kg m-3)
   ! Pahaut 1976 (Boone et al. 2002)
   case(pahaut_76)
    newSnowDensity = max(newSnowDenMin,newSnowDenAdd + (newSnowDenMultTemp * (airtemp-Tfreeze))+(newSnowDenMultWind*((windspd)**pahautDenWindScal))); ! new snow density (kg m-3)
   ! Anderson 1976
   case(anderson)
    if(airtemp>(Tfreeze+andersonWarmDenLimit))then
     newSnowDensity = newSnowDenMin + newSnowDenMultAnd*(newSnowDenBase)**(andersonDenScal) ! new snow density (kg m-3)
    elseif(airtemp<=(Tfreeze-andersonColdDenLimit))then
     newSnowDensity = newSnowDenMin ! new snow density (kg m-3)
    else
     newSnowDensity = newSnowDenMin + newSnowDenMultAnd*(airtemp-Tfreeze+newSnowDenBase)**(andersonDenScal) ! new snow density (kg m-3)
    end if
   ! Constant new snow density
   case(constDens)
    newSnowDensity = constSnowDen ! new snow density (kg m-3)
   case default; message=trim(message)//'unable to identify option for new snow density'; err=20; return
  end select ! identifying option for new snow density
  ! the wind packs the snow that falls on open water or ice, more the farther it blows over it (SnowTran-3D's rise of transport with fetch)
  if(on_water)then
   fetch = merge(sqrt(max(DOMarea, 0._rkind)), max(streamWidth, 0._rkind), is_wetland)
   newSnowDensity = newSnowDensity + max(lakeSnowDensity - newSnowDensity, 0._rkind)*(1._rkind - exp(-3._rkind*fetch/fullFetch))
  end if
 else
  newSnowDensity = realMissing
  rainfall = rainfall + snowfall ! in most cases snowfall will be zero here
  snowfall = 0._rkind
 end if

 ! end association of local variables with the information in the data structures
 end associate

 end subroutine derivforce

 ! ************************************************************************************************
 ! public function calcPotentialEvap_Oudin2005: compute potential evaporation for HDS pond calculations
 ! ************************************************************************************************
 function calcPotentialEvap_Oudin2005(SWRadAtm, airtemp, K1, K2) result(potentialEvap)
  ! calculate potential evaporation using the Oudin et al. (2005) formula for a specific HRU
  USE multiconst,only:LH_vap,  & ! latent heat of vaporization   (J kg-1)
                      iden_water ! intrinsic density of water    (kg m-3)
  implicit none
  ! function arguments
  real(rkind),  intent(in)     :: SWRadAtm                ! downwelling shortwave radiation (W m-2)
  real(rkind),  intent(in)     :: airtemp                 ! air temperature (K)
  real(rkind),  intent(in)     :: K1                      ! scaling factor (deg C)
  real(rkind),  intent(in)     :: K2                      ! minimum value of air temperature for which PE is not zero (deg C)
  ! function result
  real(rkind)                  :: potentialEvap           ! potential evaporation (mm s-1)

  ! Oudin et al. (2005) formula
  potentialEvap = 1000._rkind * &
                  (SWRadAtm * 1.e-6_rkind / &                  ! W m-2 to MJ m-2 s-1
                  (LH_vap * 1.e-6_rkind * iden_water)) * &     ! J kg-1 to MJ kg-1
                  ((airtemp - 273.15_rkind + K2)/K1)            ! K to deg C

  ! check for negative values
  potentialEvap = max(potentialEvap, 0._rkind)

 end function calcPotentialEvap_Oudin2005


end module derivforce_module

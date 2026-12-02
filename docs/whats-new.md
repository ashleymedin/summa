# What's new
This page provides simple, high-level documentation about what has changed in each new release of SUMMA. Please add any changes made in pull requests to under the `Pre-release` header. Use `Minor changes` sub-heading for changes that do not affect science outputs or are likely to affect only a minority of users. Use `Major changes` for anything else.

A commit-level list of every change on the 4.x line is kept in
[`docs/assets/changes_fromV3Summa.txt`](assets/changes_fromV3Summa.txt); the summary below only
covers the user-facing highlights.

## Version 4.0.0 (experimental)

### Build system
- SUMMA is now built with CMake. Options select the SUNDIALS solvers (`-DUSE_SUNDIALS=ON`),
  the NextGen framework (`-DUSE_NEXTGEN=ON`), the OpenWQ water-quality coupling
  (`-DUSE_OPENWQ=ON`), MPI (`-DUSE_MPI=ON`), mizuRoute (`-DUSE_MIZUROUTE=ON`), and the build
  type (`-DCMAKE_BUILD_TYPE=Release|Debug`). See the
  [installation instructions](installation/SUMMA_installation.md).
- Executable names record the options they were built with (`summa_sundials_mizuroute.exe`,
  and so on), so differently configured builds can share `bin/` without overwriting one
  another. `CMAKE_BUILD_TYPE` is not part of the name, so Debug and Release builds of the
  same options still collide; give them separate build directories. Each build script also
  takes a `clean` argument.

### Numerical solution
- New `num_method` options `kinsol` and `ida` use the SUNDIALS KINSOL and IDA solvers
  (require a SUNDIALS build). The built-in backward-Euler solver is `homegrown` (the legacy
  name `itertive` still works).
- `fDerivMeth` now selects a numerical vs. analytical Jacobian; the in-flux-routine numerical
  derivatives were removed. Analytical derivatives are required for `kinsol`/`ida`.
- New `nrgConserv` decision (renamed from `howHeatCap`): temperature/closed-form heat capacity
  vs. an enthalpy formulation with a soil temperature–enthalpy lookup table or analytical
  relation.
- New solver-control parameters for the backward-Euler step count and for SUNDIALS
  relative/absolute tolerances and IDA controls; all have sensible defaults.
- The moisture-based form of Richards' equation was removed — `f_Richards` only does the
  mixed form now.

### Spatial representation
- HRUs can be subdivided into multiple spatial **domains** (upland plus glacier
  accumulation / clean-ablation / debris-ablation columns; wetland and lake columns are
  scaffolded but not yet active). Data structures gained a `dom` dimension throughout; the
  restart and attributes files gained `dom`, `glac` and glacier-grid variables. Runs without
  glaciers or wetlands are unchanged.
- Glacier area evolves during a run: once a year a shallow-ice flow model with debris
  transport is run on a per-glacier grid and the glacier domains are rebuilt from the result
  (see [glacier geometry updates](configuration/SUMMA_configuration.md#glacier-geometry-updates)).
  Four new GRU parameters control the debris model; all have defaults.
- The number of soil layers no longer has to be the same in every HRU.

### Parallelization
- New horizontal (spatial) HRU/GRU domain decomposition: a build configured with
  `-DUSE_MPI=ON` distributes GRUs across MPI ranks, each writing its own range of GRUs/HRUs
  to output, alongside the existing serial executable (PR #631). Reassembled MPI output is
  bit-identical to serial output.
- Spatial indexing distinguishes three reference domains throughout: the *file* domain
  (`nGRU_file`), the *run* domain selected with `-g` (`startGRU_domain`, `nGRU_domain`), and
  the *local* domain assigned to a rank (`startGRU_local`, `nGRU_local`).
- A second level of parallelism runs concurrent calibration trials across ranks, alongside
  the domain decomposition within each trial (PR #639).

### Calibration and objective functions
- SUMMA can evaluate a streamflow objective function at the end of a run and write it to the
  output file: `kge`, `kgep`, `nse`, `mae` or `rmse`, with optional `log`, `power` or
  `box-cox` transformation of the flows, over a chosen evaluation period (PR #637). It is
  computed only when observations are configured, so ordinary runs are unaffected.
- Model parameters can be overridden from the command line with `--param <name> <value>`,
  without editing the trial-parameter file (PR #637).
- The simulation lifecycle is now reusable in-process (`initialize_summa` / `run_summa` /
  `finalize_summa`), so one executable can run many parameter sets without restarting
  (PR #637).
- New automatic calibration driver (`summa[_sundials]_opt.exe`) using DDS sampling, with
  parameter transformations, ordered-parameter constraints, a shared spinup restart, and
  NetCDF output of every trial (PR #639).
- Many basins can be calibrated in one job through a manifest file (`--manifest`) that lists
  cases and a configuration template (PR #639).
- Calibration parameters are listed in `[calibration.parameters]`, one entry per parameter,
  with optional `lower`, `upper` and `transformation`. Anything left out comes from the SUMMA
  parameter files (or code defaults) and the transformation defaults to `none`, so
  `theta_sat = {}` is enough. The older `param_list`, `parameter_transformations`,
  `parameter_bounds` and ordered-chain `sample_gaps` keys are refused (PR #671).
- `[calibration.spatial_multipliers]` and `[calibration.parameter_ratios]` search a factor on a
  parameter's initialized field, or on another parameter, so spatial and layer patterns are kept
  (PR #671).
- A calibration target with `weight = 0.0` is scored and saved as a diagnostic without steering
  DDS, and the Box-Cox exponent is set with `boxcox_lambda` (PR #671).
- `[[parameter_dependencies.remainder]]` sets a parameter to a total minus other parameters,
  e.g. `frac_silt = 1 - frac_sand - frac_clay`; a candidate leaving a negative remainder is
  rejected.
- Equal `lower` and `upper` bounds pin a calibration parameter. Layered parameters may be
  empty in domains without those layers, so soil parameters calibrate on glacier-ice HRUs.
- A failed trial's `rerun.sh` replays it with `--param` overrides when every calibrated
  parameter is a physical value.
- `calibration.resume` continues a DDS or NSGA-II search in a new job from the calibration
  file of an earlier one, which is synced after every trial, so searches can outlast a job's
  time limit.
- Calibration user guide under [calibration](calibration/index.md): parameters, constraints,
  objectives, algorithms, parallel runs, outputs and example configurations (PR #675).

### Process options
- New `infRateMax` decision for the maximum infiltration rate (`topmodel_GA`, `GreenAmpt`,
  `noInfExc`), and new `surfRun_SE` decision for saturation-excess surface runoff
  (`homegrown_SE`, `FUSEPRMS`, `FUSEAVIC`, `FUSETOPM`, `zero_SE`). Distinct
  `scalarSurfaceRunoff_IE` / `scalarSurfaceRunoff_SE` output fluxes were added.
- New `aquiferIni` decision (`fullStart` / `emptyStart`). `emptyStart` empties the aquifer on a
  cold start only: restart files carry an `aqEmptyStarted` attribute, and a run that reads one
  keeps the aquifer storage the file holds.
- Wind-profile / stability changes to fix over-estimated snow sublimation (affects
  `veg_traits = CM_QJRMS1988` most).
- Soil and snow longwave emissivity updated (0.98/0.99 → 0.96/0.98).

### Input / output
- Simulation start/end time (`simStartTime`, `simEndTime`) and `tmZoneInfo` are set in the
  file manager, not the model decisions file. The file manager version string is
  `SUMMA_FILE_MANAGER_V3.0.0`.
- Configuration can now be given as a TOML file passed with `-c`, covering the paths and
  settings the file manager held plus the mizuRoute, observation and calibration settings.
  The legacy control file is still accepted (`-m`, now also spelled `--control`)
  (PRs #632, #639).
- New `read_force` decision (buffered vs. per-step forcing reads; was `readForcing`) and
  `write_buff` decision (buffered vs. per-step output writes; was `writeOutput`).
- Fluxes and soil compression are written as means over the output window rather than the
  value at the end of the last sub-step.
- New energy/mass balance output variables (`balanceCasNrg`, `balanceVegNrg`, `balanceSnowNrg`,
  `balanceSoilNrg`, `balanceVegMass`, `balanceSnowMass`, `balanceSoilMass`, `balanceAqMass`),
  `meanStepSize`, and the GRU-level `basin__StorageChange`.
- Routing-histogram variables are no longer written by default (set `allowRoutingOutput` to
  re-enable). Several derived heat-capacity/conductivity scalars that no longer point to
  anything were removed from the output list.

### Other
- Optional coupling to mizuRoute for river network routing of basin runoff
  (`-DUSE_MIZUROUTE=ON`), adding `Q_reach`, `q_basin` and `upArea` output. Coupled mizuRoute
  needs the whole domain on one process, so it rejects `-g` and MPI domain parallelism
  (PR #632).
- Stream temperature on the coupled river network: a GRU may hold a **stream HRU** whose
  `stream` domain (`domType` 6) is the water column of its reach (lake layers over soil and
  aquifer). mizuRoute routes the water and hands back reach discharge, volume and lateral
  inflow; SUMMA solves the column energy balance with the heat advected from upstream reaches
  and from the GRU runoff (surface runoff at the top-layer temperature, drainage and baseflow
  at the bottom-soil temperature, routed through the same unit hydrograph), and walks the
  reaches upstream to downstream after each routing step. Ice that forms in the water rises
  into an ice cover (a lake layer treated like glacier ice, `nLakeFrz` in the restart file)
  that breaks up below `lakeIceMinThick`; snow can build on it. The reach volume holds the
  ice too (the column takes it off before imposing its liquid), and the routing sees the
  cover through the Manning n of the reach (composite of bed and ice underside, Wanders
  eqs. 12-13). Follows Wanders et al. (2019, WRR) after van Beek et al. (2012, WRR).
  New output `T_reach`, `v_reach`, `n_reach`, `ice_reach`, `scalarStreamTemp`,
  `scalarLakeIceThick`, `averageRoutedRunoffTemp` and the
  `scalarStream*` fluxes; new attribute `streamSegId`; new parameters `streamMinDepth`,
  `lakeMixingThermalC` and `lakeIceMinThick`; new restart variables `routingNrgFuture` and
  `nLakeFrz`. Runs without stream HRUs are unchanged.
  Test: `utils/test/test_mizuroute/test_streamtemp_bundled.sh`.
- New `bcLowrTdyn` option `presFlux` prescribes an energy flux into the base of the soil column
  (new parameter `lowerBoundNrgFlux`, W m-2, default 0.06, the continental geothermal heat
  flux), so a deep column keeps a realistic temperature at depth instead of being insulated
  (`zeroFlux`) or pinned to `lowerBoundTemp` (`presTemp`). This matters for permafrost and
  cold-region runs, where the temperature at the base of the column sets the temperature of the
  water draining from it. The flux is applied only where the bottom layer is soil; glacier and
  lake columns keep zero flux. Existing parameter files need no change (the parameter has a
  default).
- New `gwTemp` decision sets the temperature of the water groundwater hands to the channel.
  `soilBase` (the default) is the previous behaviour, the deepest soil layer that carries water,
  now floored at freezing since the water leaving is liquid even where the layer it left is frozen.
  `aquiferTemp` gives the aquifer its own temperature `scalarAquiferTemp` (a new, optional restart
  variable): recharge arrives at the temperature of the deepest soil layer that carries water and
  mixes into the top `gwMixDepth` of the store (new parameter, m; 0, the default, for all of it)
  while the outflows leave at the store's temperature, so the store damps and lags the seasonal
  cycle. It needs `groundwatr = bigBuckt`, or a MODFLOW aquifer, where GWE carries the temperature. `airTemp` is the
  coefficient of Wade et al. (2024), which scales the air temperature between its annual mean
  (deep groundwater) and a smoothed daily mean (the ground surface), with the new basin
  parameter `C_ATGW`, the new parameter `gwTempWindow`, and new optional restart variables
  `scalarAirTempWindow` and `scalarAirTempAnnual`. In permafrost `airTemp` needs care: its
  deep-groundwater bound is the mean annual air temperature, which is below freezing in the
  colder zones, so the result is mostly clipped at 0 C. Existing configurations get `soilBase`
  and are unchanged except for the freezing floor.
- Fixed: writing a restart file failed with "String match to name in use" for any run with more
  than one GRU and a glacier grid, because the grid write was called once per GRU when it
  already loops over every GRU itself.
- New frozen-ground diagnostics `scalarFrostTableDepth` (depth to the top of the shallowest
  frozen soil layer, the freezing front working down from the surface) and
  `scalarActiveLayerDepth` (the thickness of soil above the perennially frozen ground below it).
  The two differ whenever a column freezes from both ends, which is the autumn state of a
  permafrost column and the one a single thaw depth cannot describe. Both are missing when the
  column has no such boundary.
- Lateral flow out of a frozen soil layer is now impeded by its ice: the TOPMODEL transmissivity
  of each layer is scaled by the same `10**(-f_impede * volFracIce)` factor `soilLiqFlux`
  applies to the vertical conductivity, with the matching derivatives. Before this, a frozen
  layer still drained laterally at its full rate, since the transmissivity profile is built from
  the saturated conductivity alone. Affects `groundwatr = qTopmodl` runs with frozen soil.
- A stream domain's reach grows as the glacier leaves it: the new optional grid attribute `reachDist`
  gives each glacier-grid cell on the reach path its distance from the reach outlet, and after each
  glacier update the stream domain takes the part of its HRU up to the lowest of those cells that
  holds ice, the rest of the HRU staying with its upland domain. The routing length is unchanged.
  Without `reachDist` the reach keeps its area.
- The wetland domain now runs: a water column over soil inside an HRU, its water a linear reservoir updated once
  per data step (`wetlandStorageK`, `wetlandMinDepth`), with the column's energy solved like a stream's. A GRU's routed
  glacier runoff passes through its wetland, entering at the freezing point, and the wetland's outflow reaches the
  channel at the column temperature. A wetland frozen nearly solid keeps 1 cm of liquid, taken from its outflow.
- New `groundwatr` option `bbLatflow`: as `bigBuckt`, but the upland soil also drains laterally
  to the channel, at each layer's own temperature, as `qTopmodl` and `modLatflow` do, while its
  base still recharges the bucket. `bigBuckt` is unchanged, bit for bit.
- New `hyporhTdyn` decision adds the conceptual hyporheic exchange of Wade et al. (2024) to a
  stream domain: `proxy` returns a fraction `hypFrac` of the reach flow at the temperature the
  reach had `hypLag` hours ago, written as one more inflow exchange so no water moves. It damps
  the diurnal swing without changing the mean; on the bundled stream test with `hypFrac` 0.4 and
  `hypLag` 12 h the outlet's mean daily range falls from 0.76 K to 0.35 K. New parameters
  `hypFrac` and `hypLag`, new restart variable `hypTempPast`, and the diagnostic
  `scalarHypTemp`. The default `none` is the previous zero-exchange behaviour.
- New `deepTherml` decision sets what lies below the soil column; `bedrockLyrs` extends it into bedrock: the deepest
  `nBedrock` soil layers carry heat but no water, as the layers at the base of a glacier column
  do. `nBedrock` is a new optional initial-conditions variable. With `bcLowrTdyn = presFlux` the
  bedrock starts on the steady geothermal gradient, so the deep column needs no spin-up.
- Fixed: the mass split was solving the lake domain before the snow that drains into it. The
  order is now glacier, snow, lake, soil, aquifer. Only an open lake was affected, since a
  frozen one takes no snow drainage.
- Optional coupling to the OpenWQ water-quality framework (`build/source/openwq/`).
- Runs as a NextGen submodule; NextGen test cases are in `utils/test/test_ngen/`.
- Large refactor: object-oriented flux routines, much shorter `computFlux.f90` and the
  individual flux modules, simplified Jacobian assembly.

## Pre-release
### Major changes
- Fixed: writing a restart file failed for any run with more than one GRU and a glacier grid.
- A soil layer's lateral outflow is capped at the drainable water it holds over the data step.
- The infiltration closure under saturation scales to the depth of the zone it averages over, so
  a thin glacier debris column closes off as a soil column does.
- Exfiltration returns the surplus a nearly full column cannot store whatever face it arrived
  through, not only the lateral inflow. This closes the water balance of a glacier debris column
  fed by melt from below; a free-draining soil column is unchanged, since the relief only opens
  once available storage falls below 2 mm.
- New `groundwatr = modflow` option: groundwater is handled by a coupled MODFLOW 6 model
  instead of a SUMMA aquifer. Requires `bcLowrSoiH = presHead`, a `-DUSE_MODFLOW6=ON` build,
  and the new `summa_modflow6` coupler executable (which drives both models). Each data step
  SUMMA sends soil-column drainage to the MODFLOW 6 recharge package and takes the MODFLOW
  water-table head back as the soil-column lower boundary; MODFLOW then supplies
  `scalarAquiferBaseflow` (routed into streamflow) and `scalarAquiferStorage`. See
  [`groundwatr`](configuration/SUMMA_model_decisions.md#groundwatr).
- New `summa_modflow6_mpi` coupler executable (`-DUSE_MODFLOW6=ON -DUSE_MPI=ON`): splits
  SUMMA's GRUs across MPI ranks as the plain `summa_mpi` build does, while MODFLOW 6 stays a
  serial singleton on rank 0 (one shared aquifer grid under potentially many GRUs, and this
  libmf6 build has no PETSc/MPI support of its own). See
  `utils/test/test_mflow/README.md#mpi-summa_modflow6_mpiexe`.
- General cleanup and shortening of computFlux.f90, vegNrgFlux.f90, snowSoilNrgFlux.f90, vegLiqFlux.f90, snowLiqFlux.f90, soilLiqFlux.f90, groundwatr.f90, and bigAquifer.f90 
- Added object-oriented methods to simplify flux routine calls in computFlux and improve modularity
    - classes for each flux routine were added to data_types.f90
    - large associate statemements are no longer needed in computFlux (associate blocks are now much shorter)
    - the length of computFlux has been decreased substantially
- Added a new decision to set maximum infiltration rate method
- Bug fix: fixed a problem with snow sublimation due to a bug in transitioning from exponential to log wind profile below canopy.

### Minor changes
- Updated SWE balance check in coupled_em for cases where all snow melts in one of the substeps
- Fixed: a run ending at hour 24 (e.g. `simEndTime '2017-10-05 24:00'`) with end-of-run restarts
  (`-r e`) never wrote its ending state. The end restart is now written on the last time step.
- Settings files can live outside `settingsPath`: a file manager name that starts with `/` is used
  as written. When `statePath` is set, the initial conditions file is read from there if present,
  otherwise from `settingsPath`, so a cold-start file can stay with the settings while restarts
  are written to `statePath`.

## Version 3.2.0
### Major changes
- Addition to compute wall clock time for each HRU and time step
- Fixes a bug that incorrectly writes scalarTotalET and scalarNetRadiation to output in cases where canopy calculations are skipped
- Added case_study folder and Reynolds Mountain East albedo decay experiment
- Fixes a bug where restart files are not read correctly in cases with the parallelization argument `-g` for setups that have >1 HRU per GRU

### Minor changes
- Fixes a bug where solar angle incorrectly gets set to 0 during polar days
- Canopy ice content check in check_icond.f90 now generates a warning if ice > 0 for T > 0 instead of a graceful exit. Graceful exit still exists if ice > 1E-3.
- Add deflate (compression level) option to outputControl file -- default level is 4 if not specified
- Fixes an unnecessary rounding error on SAI and LAI values in PHENOLOGY routine
- Fixes a bug where the SUMMA version is incorrectly reported by "summa.exe -v"
- Fixes a bug that incorrectly writes scalarRainPlusMelt to output in cases where snow layers do not exist
- Changed part "(a,1x,i0)" to "(a,1x,i0,a,f5.3,a,f5.3)" in check_icond.f90 line 277 to print out error correctly.
- Adds scalarSnowDrainage variable when melting of the snow without a layer
- Changes the logic for creating the first snow layer: instead of creating the layer when snow-without-a-layer exceeds the maximum depth of the 1st layer, the first layer is now created if snow-without-a-layer exceeds the average of specified 1st layer minimum and maximum depth (zminLayer1 and zmaxLayer1_lower in localParamInfo.txt)
- Added documentation of lookup table provenance

## Version 3.1.0
- Initial addition of the "What's new" page
- Added pull request template
- Adds HRU/GRU info to error messages
- Fixes a segfault of mysterious origin when using JRDN snow layering
- Fixes a water balance error w.r.t transpiration
- Fixes the output message to report the correct solution type
- Adds tolerance to balance check in updatState.f90
- Changes all float data types to `rk`, for "real kind", which is intended to make it easier to switch from double to single precision

# Graph Report - pybada  (2026-12-21)

## Corpus Check
- 54 files · ~49,030 words
- Verdict: corpus is large enough that graph structure adds value.
- Unclassified: 79 file(s) not represented in the graph (top: .OPT 17, .PTD 16, .PTF 16)
- WARNING: 79 of 133 files seen (59%) have no supported extractor and are missing from this graph entirely. It may look complete while representing only part of the codebase.

## Summary
- 1005 nodes · 2801 edges · 58 communities (16 shown, 42 thin omitted)
- Extraction: 95% EXTRACTED · 5% INFERRED · 0% AMBIGUOUS · INFERRED: 127 edges (avg confidence: 0.94)
- Token cost: 0 input · 0 output

## Graph Freshness
- Built from commit: `70ad85a9`
- Run `git rev-parse HEAD` and compare to check if the graph is stale.
- Run `graphify update .` after code changes (no API cost).

## Community Hubs (Navigation)
- rocd.py
- atmosphere.py
- proper_round
- ARPM
- myTypes.py
- FlightTrajectory
- atmosphereProperties
- conversions.py
- BADAH
- FlightEnvelope
- TCL/__init__.py
- Parser
- configuration.py
- BADA4
- utils.py
- crossOver
- Grid
- .CT
- FlightEnvelope
- ensure_meteo
- Parser
- Bada
- TCL/level.py
- Vincenty
- Bada4Aircraft
- Optimization
- RhumbLine
- Parser
- Haversine
- .create
- GeodesicCommon
- check_configuration_continuity
- trajectoryPrediction.py
- getInitialMass
- pyBADA
- Airplane
- .loxodromic_power_interpolation
- _align_1d_to_nd
- to_numpy
- pyBADA

## God Nodes (most connected - your core abstractions)
1. `atmosphereProperties()` - 61 edges
2. `FlightTrajectory` - 45 edges
3. `BADA4` - 39 edges
4. `FlightEnvelope` - 34 edges
5. `ARPM` - 33 edges
6. `FlightEnvelope` - 32 edges
7. `BADA3` - 30 edges
8. `BADAH` - 30 edges
9. `SpeedBrakes` - 28 edges
10. `crossOver()` - 27 edges

## Surprising Connections (you probably didn't know these)
- `append_and_extract()` --uses--> `FlightTrajectory`  [INFERRED]
  src/pyBADA/TCL/_common.py → src/pyBADA/flightTrajectory.py
- `append_and_extract()` --uses--> `CalculationType`  [INFERRED]
  src/pyBADA/TCL/_common.py → src/pyBADA/myTypes.py
- `climbDescentAccelerationDeceleration()` --uses--> `FlightPhase`  [INFERRED]
  src/pyBADA/TCL/_common.py → src/pyBADA/myTypes.py
- `apcClimbCasMach()` --uses--> `CalculationType`  [INFERRED]
  src/pyBADA/TCL/climb.py → src/pyBADA/myTypes.py
- `hpcClimbARPM()` --uses--> `SpeedType`  [INFERRED]
  src/pyBADA/TCL/climb.py → src/pyBADA/myTypes.py

## Import Cycles
- None detected.

## Communities (58 total, 42 thin omitted)

### Community 0 - "rocd.py"
Cohesion: 0.07
Nodes (41): Turn, SpeedBrakes, accDec(), accDec_time(), _build_acc_dec_comment(), _eval_acc_dec_step(), _normalize_control_target(), _record_acc_dec_step() (+33 more)

### Community 1 - "atmosphere.py"
Cohesion: 0.08
Nodes (33): aSound(), _aSound_core(), cas2Mach(), _cas2Mach_core(), _cas2Tas_core(), _cas2Tas_scalar(), convertSpeed(), delta() (+25 more)

### Community 4 - "myTypes.py"
Cohesion: 0.12
Nodes (25): AccelerationLevelKind, AccelerationOption, ArrivalProfile, ArrivalProfileType, CASMACHSpeedSchedule, ClimbCASMACHProfileConfiguration, ClimbType, DepartureProfile (+17 more)

### Community 5 - "FlightTrajectory"
Cohesion: 0.08
Nodes (3): _create_export_dir(), FlightTrajectory, _get_custom_header()

### Community 7 - "conversions.py"
Cohesion: 0.12
Nodes (4): Helicopter, date2posix(), _unit_converter(), unix2date()

### Community 8 - "BADAH"
Cohesion: 0.09
Nodes (7): BadaFamily, BadaHAircraft, FlightEnvelope, BADAH, Optimization, PTD, PTF

### Community 9 - "FlightEnvelope"
Cohesion: 0.16
Nodes (6): Bada3Aircraft, ARPM, FlightEnvelope, BADA3, PTD, PTF

### Community 10 - "TCL/__init__.py"
Cohesion: 0.19
Nodes (19): CalculationType, ControlTarget, DescentCASMACHProfileConfiguration, Meteo, PressureAltitude, Speed, apcClimbCalculation(), hpcClimbARPM() (+11 more)

### Community 12 - "configuration.py"
Cohesion: 0.11
Nodes (8): getAircraftList(), getAircraftListAndCategory(), getAircraftPath(), getBadaFamilyPath(), getBadaVersionPath(), getVersionsList(), list_subfolders(), safe_get()

### Community 13 - "BADA4"
Cohesion: 0.19
Nodes (5): ARPM, BADA4, _build_altitude_list(), PTD, PTF

### Community 14 - "utils.py"
Cohesion: 0.12
Nodes (6): ensure_output_path(), format_isa_suffix(), nan_to_zero(), _f(), _round_scalar(), write_ptd_section()

### Community 16 - "Grid"
Cohesion: 0.11
Nodes (3): f(), getDataPath(), Grid

### Community 21 - "ensure_meteo"
Cohesion: 0.19
Nodes (7): ensure_meteo(), apcFlightEnvelope(), _build_altitude_grid(), flightEnvelope(), hpcFlightEnvelope(), _make_envelope_row(), _speed_triple()

### Community 24 - "TCL/level.py"
Cohesion: 0.26
Nodes (8): CruiseSpeedType, CruiseType, IntegrationType, apcLevelCalculation(), apcLevelConstantSpeed(), hpcLevelCalculation(), hpcLevelConstantSpeed(), _run_level_constant_speed()

### Community 40 - "getInitialMass"
Cohesion: 0.33
Nodes (3): _cruise_fuel_flow_from_atm(), cruiseFuelConsumption(), getInitialMass()

### Community 41 - "pyBADA"
Cohesion: 0.40
Nodes (4): Development, License, pyBADA, Running on unsupported environments

## Knowledge Gaps
- **1 isolated node(s):** `pyBADA`
  These have ≤1 connection - possible missing edges or undocumented components. (Counts symbols only; 477 node(s) total have ≤1 connection when file, concept and rationale nodes are included.)
- **42 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `atmosphereProperties()` connect `atmosphereProperties` to `rocd.py`, `atmosphere.py`, `proper_round`, `ARPM`, `myTypes.py`, `.speedEnvelope_powerLimited`, `getInitialMass`, `.VStall`, `FlightEnvelope`, `.CP`, `ensure_meteo`, `TCL/level.py`?**
  _High betweenness centrality (0.126) - this node is a cross-community bridge._
- **Are the 5 inferred relationships involving `FlightTrajectory` (e.g. with `append_and_extract()` and `apcLevelConstantSpeed()`) actually correct?**
  _`FlightTrajectory` has 5 INFERRED edges - model-reasoned connections that need verification._
- **What connects `pyBADA` to the rest of the system?**
  _1 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `rocd.py` be split into smaller, more focused modules?**
  _Cohesion score 0.07400535971964543 - nodes in this community are weakly interconnected._
- **Why does `Bada` connect `Bada` to `.destinationPoint_finalBearing`, `rocd.py`, `conversions.py`, `BADAH`, `FlightEnvelope`, `BADA4`?**
  _High betweenness centrality (0.098) - this node is a cross-community bridge._
- **Are the 5 inferred relationships involving `FlightEnvelope` (e.g. with `Bada4Aircraft` and `ARPM`) actually correct?**
  _`FlightEnvelope` has 5 INFERRED edges - model-reasoned connections that need verification._
- **Should `atmosphere.py` be split into smaller, more focused modules?**
  _Cohesion score 0.07578084997439836 - nodes in this community are weakly interconnected._
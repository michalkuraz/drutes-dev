# DRUtES-ncflux (ADEnc): complete configuration manual

Self-contained manual for a person or an AI client that has to configure, run and check the DRUtES model
`ADEnc`: transport of a solute (or suspended particles) in a river network, driven by discharge from mHM/mRM
NetCDF files. It describes the code of branch `testing`, commit `8a72493a` (28 December 2026). If another document
or an example configuration disagrees with this manual, trust the source code first, then this manual.

Contents: 1 Rules · 2 What the model does · 3 What to ask the user · 4 Files · 5 `global.conf` · 6 `solver.conf` ·
7 Mesh · 8 NetCDF inputs · 9 `netcdf.conf` · 10 Channel paths · 11 Inlet concentrations · 12 Tributaries and other
water sources · 13 Point sources · 14 Stabilization · 15 Build and run · 16 Check the run · 17 Outputs · 18 Errors ·
19 Old configurations · 20 Limits · 21 Checklist

---

## 1. Rules for the client

1. **Never run DRUtES in a directory with results.** At start-up it deletes the contents of `out/` in the working
   directory. Use a fresh directory for every run.
2. **Values are positional.** The readers take the non-comment records in a fixed order. A missing or extra value
   shifts everything after it. Never reorder records.
3. Blank lines and lines starting with `#` are ignored. Put comments on their own lines; do not append them to values
   in `global.conf`.
4. Flags are a single lowercase `y` or `n`.
5. All coordinates in text files are **mesh coordinates in metres**. Times are in **seconds** from the start date.
6. **Do not invent data**: discharges, inlet concentrations, dispersivities or deposition rates. Ask the user, or say
   clearly that a value is only a starting assumption.
7. **Do not raise the flux-correction limit** to get a failing case through. It reports a real inconsistency
   (section 18).
8. A configuration error may end with **exit code 0**. Always search the terminal output for `ERROR`.

---

## 2. What the model does

It solves a depth-integrated 2D equation on triangles inside the river network:

```text
d(H C)/dt + div(q C - K grad C) = S - k_dep H C
```

| Symbol | Meaning |
|---|---|
| `C` | concentration, in any unit used consistently |
| `Q` | routed discharge `Qrouted` from mRM [m3/s] |
| `W` | width of the hydrological grid cell across the flow [m]; **not** the real river width |
| `q` | water flux `Q/W` in the flow direction [m2/s], corrected so that water balances in every triangle |
| `H` | equivalent storage depth `Q/(W v)` [m]; **not** the real river depth |
| `v` | prescribed velocity `v = 1.7 (Q/1672)^0.4` [m/s] |
| `K` | dispersion tensor from `alpha_L` (along the flow) and `alpha_T` (across the flow), scaled by `abs(q)` |
| `S` | solute from lateral inflows and point sources |
| `k_dep` | first-order removal rate [1/s] |

How a run is prepared:

1. Mesh nodes whose grid cell has `Q >= Qmin` **at the start date** define the active river. Elements whose centroid
   cell is below `Qmin` are removed. The active river stays fixed for the whole run.
2. Flow directions come from the mRM routing network. The channel paths are used where the network gives none,
   mainly at its outlet.
3. The hydraulic reconstruction corrects the raw edge fluxes. Water then balances in every triangle, nothing crosses
   the banks, and the outlet flow is never negative.
4. Discharge, storage and tributaries **always change linearly between the daily NetCDF values**.
5. Transport uses the corrected flux. The formulation conserves mass.

`Qmin` decides only where transport is computed. The water of omitted small streams can still dilute the river, see
section 12.

---

## 3. What to ask the user

| Question | Goes to |
|---|---|
| Start date, duration | `netcdf.conf`, `global.conf` |
| Where does the substance enter: river inlet, tributary, treatment plants? | mesh tags, `*.bc`, `point_sources.conf` |
| Release: constant, pulse, or a time series? In what unit? | `101.bc`, `102.bc`, ... |
| Which rivers must be resolved? Smallest discharge of interest? | `Qmin`, channel paths, mesh inlets |
| Should omitted tributaries dilute the river? | lateral source policy (normally `2`) |
| Dispersivities, deposition: known or to be assumed? | `netcdf.conf` |
| Where is the downstream end? | outlet profile |
| Points and times of output | `global.conf` |

---

## 4. Files

```text
run1/
  out/                              empty directory
  drutes.conf/
    global.conf                     model, mesh type, times, outputs
    solver.conf                     linear solver
    mesh/mesh.msh                   Gmsh 2.2 mesh with tagged inlets
    netcdf/
      netcdf.conf                   main ADEnc configuration
      mRM_Fluxes_States.nc          discharge Qrouted, required
      mRM_restart_001.nc            mRM routing network, required
      dem.nc                        elevation model, required
      channel.dat                   first channel path, required
      channel2.dat ... channelN.dat other channel paths, if N > 1
      101.bc, 102.bc, ...           inlet concentration series, if the record says y
      stabilization.conf            optional; without it no stabilization is used
      lateral.conf                  only for lateral source policy 1
      point_sources.conf            optional; ACTIVE WHENEVER THE FILE EXISTS
```

File names are fixed. NetCDF files may be symbolic links. They are not stored in Git, get them from the user.

---

## 5. `global.conf`

Complete working template: 14 days, output once per day, three observation points.

<!-- file: global.conf -->
```text
# model
ADEnc
# dimension
2
# mesh: 3 = gmsh
3
# maximum number of Picard iterations
21
# time unit
sec
# initial time step [s]
300.0
# end time [s]
1209600.0
# minimum time step [s]
1e-15
# maximum time step [s]
1800
# observation time method: 1 = adjust the time step, 2 = interpolate
1
# format of the output fields
gmsh
# sequence of frames for an animation [y/n]
n
# number of observation times, then the times [s]
14
86400.0
172800.0
259200.0
345600.0
432000.0
518400.0
604800.0
691200.0
777600.0
864000.0
950400.0
1036800.0
1123200.0
1209600.0
# number of observation points, then x y of each point [m]
3
405591.710404 5352097.992453
461843.491141 5510644.713862
361575.927733 5627442.674994
# number of points with measured data
0
# compute boundary fluxes [y/n]
n
# print level: 0 = terminal, 1 = out/screen.log
0
# iteration method: 0 = standard Picard
0
# time integration: 1 = lumped, 2 = consistent capacity matrix
1
# inverse modeling [y/n]
n
# integral mass balance of the general code [y/n]; ADEnc has its own audit
n
# run from backup [y/n]
n
# Gauss quadrature
30
```

Notes:

- **No tolerance here.** Files written before December 2026 have a number (`0.01`) between the iteration limit and
  the time unit. Remove it, otherwise DRUtES stops.
- Use seconds. Section 9.8 and point sources assume them.
- If the animation flag is `y`, the next record is the number of frames. If it is `n`, that record must not exist.
- The number of times and points must match the lists exactly. Each point needs exactly two coordinates.
- Put observation points inside the active river. The river here is as wide as a grid cell, so a point near a bank
  can miss the plume. For a bulk value use the mean over a cross-section of the output field.
- Iteration method `1` and `2`, steady state (`0` time integration) and restart from backup are **not supported**.
- `compute boundary fluxes = y` also switches on the mass audit.
- Time steps are shortened automatically at midnight and at every record of the `.bc` and `lateral.conf` series.

---

## 6. `solver.conf`

<!-- file: solver.conf -->
```text
# linear solver
auto
# record solver time [y/n]
y
# relative residual tolerance
1e-10
# maximum number of iterations
2000
```

Keep `auto`. The hydraulic reconstruction has its own fixed solver settings.

---

## 7. Mesh: `mesh/mesh.msh`

- Gmsh ASCII **format 2.x** (`gmsh -2 -format msh2 domain.geo`), linear triangles.
- Coordinates must be **WGS 84 / UTM zone 32N (EPSG:32632)** in metres. The zone is fixed in the source
  (`geograzone = 32` in `src/models/fluxLS/ncglobvars.f90`). For another zone change it and recompile.
- Physical surfaces are material IDs, numbered from 1.
- Physical curves mark inlets, numbered from **101**: 101 the first inlet, 102 the second, and so on. At least 101 must
  exist. Give every river its own ID, so that it can have its own concentration.
- Tag only real inlet openings, on the outer edge of the mesh. The tagged edges must reach the active river
  (`Q >= Qmin`). Both nodes of an inlet edge must have the same ID.
- Do **not** tag the outlet or the banks. The outlet is given in `netcdf.conf`, banks are closed automatically.
- The inlet and the outlet must not share a node.
- The ID **max(mesh ID) + 1** is reserved by the model for the inactive area. It needs its own boundary record
  (section 9.8), but it must not be used in the mesh.
- The mesh must cover the whole river network to be modelled. Use several triangles per hydrological grid cell.

Example tags in a `.geo` file:

```text
Physical Curve("Rhine inlet", 101) = {1, 2};
Physical Curve("Moselle inlet", 102) = {7};
Physical Surface("Domain", 1) = {1};
```

---

## 8. NetCDF inputs

### 8.1 `mRM_Fluxes_States.nc` (discharge)

| Item | Requirement |
|---|---|
| Variables | `Qrouted(time, lat, lon)` [m3/s], `lat`, `lon`, `time`, `lat_bnds`, `lon_bnds` |
| Coordinates | geographic, degrees |
| Time | integer hours, `units = "hours since YYYY-MM-DD hh:mm:ss"` |
| Step | 24 hours; a record must exist **exactly** at 00:00 of the start date and of every following day |
| Length | from the start date to the end of the run, **including the first midnight at or after the end** |

A run of 14 days starting on 1 June needs the records of 1 June to 15 June. A discharge that becomes zero or
missing inside the active river stops the run; rivers that dry out are not supported.

### 8.2 `mRM_restart_001.nc` (routing network)

The mRM restart file of the **same model domain and grid** as the discharge. Needed variables: `L11_Id`,
`L11_domain_mask`, `L11_domain_lat`, `L11_domain_lon`, `L11_fDir`, `L11_fromN`, `L11_toN`. A file reduced to these
variables is enough. Do not rename a file from another domain, the grids are compared.

### 8.3 `dem.nc` (elevation)

One 2D elevation variable on a latitude/longitude grid (e.g. `Band1` from GDAL). The file must exist and cover the
domain, but elevation does not decide the flow direction or the outlet.

Check the files before configuring:

```bash
ncdump -h drutes.conf/netcdf/mRM_Fluxes_States.nc
```

---

## 9. `netcdf.conf`

Complete working template: Rhine and Moselle, start 1 June 2015, clean Rhine, pulse from the Moselle, tributaries
below 40 m3/s omitted but diluting.

<!-- file: netcdf.conf -->
```text
# start date: year month day
2015 6 1

# transport parameters, the same in the whole mesh
uniform
# alpha_L alpha_T [m]
200.0 0.2
# k_dep [1/s]
0.0

# Qmin [m3/s]
40
# initial concentration
0.0
# number of channel paths
2

transport
# closed banks [y], mandatory
y
# write out/adenc_mass_balance.csv [y/n]
y
outlet profile
293200 5740000
293200 5751500
hydraulic settings
# lateral sources: 0 = none, 1 = lateral.conf, 2 = clean omitted mRM tributaries
2
# time forcing: 1 = linear, the only value
1
# maximum relative correction of the edge fluxes
1.0
# remove disconnected parts without inlet and outlet [y/n]
y
end transport

# Picard tolerance
0.01

# boundary ID   type   use ID.bc [y/n]   value
101             1      n                 0.0
102             1      y                 0.0
103             1      n                 0.0
```

### 9.1 Start date

`year month day`. The run starts at 00:00.

### 9.2 Dispersivities and deposition

`uniform` is followed by two records: `alpha_L alpha_T` [m], then `k_dep` [1/s]. For different zones use a block with
**one pair for every material ID from 1 to the largest one in the mesh**, including unused IDs:

```text
materials
200 0.2
0
500 2.0
1e-5
end materials
```

- All values must be finite and not negative.
- `200 0.2` are exploratory defaults, not calibrated values. Larger `alpha_T` mixes the river across faster.
- `k_dep = 0` switches deposition off. Alone it removes mass as `exp(-k_dep t)`; `1e-5` means a half-life of 19.3 h.
- Do not compute `k_dep` as settling velocity divided by `H`. `H` is not a real depth. Resuspension is not modelled.

### 9.3 `Qmin`

Discharge threshold [m3/s] for the active river, tested at the start date only.

- Lower: more tributaries are resolved, but the network may break into parts or become inconsistent.
- Higher: only the main river remains. Combine it with lateral policy `2`, so that the omitted water still dilutes.
- Every modelled inlet river must be above `Qmin` all the way from its inlet to the main river.

### 9.4 Initial concentration

One value for the whole river, not negative.

### 9.5 Number of channel paths

`N` >= 1. The model reads `channel.dat`, `channel2.dat`, ..., `channelN.dat`. It is independent of the number of inlets.

### 9.6 `transport` block

| Record | Meaning |
|---|---|
| `transport` | keyword |
| `y` | closed banks; `n` is rejected |
| `y` / `n` | write the mass balance; recommended `y` |
| `outlet profile` | keyword, mandatory |
| `x y` twice | end points of a line along the outlet |
| `hydraulic settings` | keyword; the section may be omitted, then `0, 1, 1.0, n` is used |
| `0` / `1` / `2` | lateral source policy, section 12 |
| `1` | linear time forcing; `0` (daily steps) was removed and stops the run |
| `1.0` | largest allowed relative change of the edge fluxes, positive |
| `y` / `n` | remove separate parts of the river that have neither an inlet nor an outlet; recommended `y` |
| `end transport` | keyword |

**If the section is omitted, tributaries do not dilute.** Write it out.

How to place the outlet profile:

- Draw a line along the downstream end of the active river, slightly longer than the opening. The order of the two
  points does not matter.
- The model takes the outer edges of the active river whose midpoints lie within 2.5 % of the line length from it and
  where water flows out.
- The line does not cut the mesh. It must follow existing edges, usually the edge of the mesh or of a grid cell.
- A changed mesh, start date or `Qmin` can move the opening. Check the log again (section 16).

### 9.7 Picard tolerance

One positive number between `end transport` and the boundary records. The problem is linear, so the value has no
effect, but it must be there.

### 9.8 Boundary records

One record for **every ID from 101 to max(mesh ID) + 1, in this order**:

```text
ID   type   y/n   value
```

- `type` must be `1` (given concentration).
- `n`: the constant `value` is used. `y`: the series from `netcdf/ID.bc` is used and `value` is ignored.
- The last record belongs to the inactive area. Always write `1 n 0.0`.
- With one inlet the IDs are 101 and 102, with two inlets 101, 102 and 103.

---

## 10. Channel paths: `channel.dat`, `channel2.dat`, ...

Two columns, `x y` [m], points **ordered downstream**:

```text
# x_utm   y_utm
398367.927   5267000.072
388835.974   5280512.354
392042.978   5298712.302
```

- At least two points, exactly two numbers per line, no commas, no repeated consecutive points.
- One file per river. End a tributary at the confluence.
- The first path should follow the main river up to the outlet: at the outlet of the routing network the flow direction
  is taken from the nearest path.

---

## 11. Inlet concentrations: `101.bc`, `102.bc`, ...

Two columns, time [s] and concentration. A two-day unit pulse:

<!-- file: 102.bc -->
```text
0.0 1.0
172800.0 0.0
17280000.0 0.0
```

- The value holds **from its time until the next record**; it is a step function, not interpolated. This is the same in
  all of DRUtES. For a smooth change use more records.
- Times must increase. Start at 0.
- **The last time must be equal to or greater than the end time** of the run.
- The inlet discharge is not entered anywhere. It is `Qrouted` of the adjacent grid cell, divided among the edges with
  the same ID.

---

## 12. Tributaries and other water sources

| Situation | Use |
|---|---|
| River with its own concentration, or whose plume matters | resolve it: mesh inlet with its own ID, `Qmin` below its discharge, a channel path |
| Small tributaries below `Qmin`, clean | policy `2` |
| Known inflows with their own discharge and concentration | policy `1` and `lateral.conf` |
| Solute whose water is already in the discharge (treatment plants) | `point_sources.conf`, section 13 |
| No dilution wanted, test only | policy `0` |

Only one policy can be active. Never enter the same water twice.

### 12.1 Policy 2: omitted mRM tributaries (recommended)

No file is needed. The model finds every mRM link from an omitted cell into the active river and adds the discharge of
the omitted cell to the receiving cell.

- The water is clean and is spread over the area of the receiving cell.
- Grid cells with an inlet are excluded, their discharge already contains the water.
- Diffusion of solute into the omitted streams is neglected.
- Not included: runoff generated directly in the active cells, and withdrawals.
- Every active cell must belong to the routing network. If the river leaves the active part and returns through an
  omitted gap, the run stops: lower `Qmin`.

### 12.2 Policy 1: `lateral.conf`

```text
# number of groups
1
# number of elements, number of time records
2 3
# element indices, one per line
1204
1205
# time [s]   total Q [m3/s]   concentration
0        12.0   0.5
86400    15.0   0.5
1209600  10.0   0.0
```

- Repeat the part after the first number for every group.
- `Q` is the total of the group, spread by element area.
- The first time must be 0, at least two records, the last one at or after the end time. No negative values.
- `Q` and the load `Q C` are interpolated linearly.
- An **element index is the order of the triangle among the triangles in `mesh.msh`**, counted from 1. It is not the
  Gmsh element number. The elements must be in the active river.

This script prints the index of the triangle that contains a point:

<!-- file: find_element.py -->
```python
import sys

mesh, x, y = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
lines = open(mesh).read().split("\n")
start = lines.index("$Nodes") + 2
stop = lines.index("$EndNodes")
order = [line.split() for line in lines[start:stop]]
node = {n[0]: (float(n[1]), float(n[2])) for n in order}
index = 0
for line in lines[lines.index("$Elements") + 2:lines.index("$EndElements")]:
    v = line.split()
    if v[1] != "2":
        continue
    index += 1
    a, b, c = (node[n] for n in v[-3:])
    side = [(q[0] - p[0]) * (y - p[1]) - (q[1] - p[1]) * (x - p[0]) for p, q in ((a, b), (b, c), (c, a))]
    if min(side) >= 0 or max(side) <= 0:
        print(index)
```

```bash
python3 find_element.py drutes.conf/mesh/mesh.msh 405591.7 5352098.0
```

---

## 13. Point sources: `point_sources.conf`

Used **whenever the file exists**; there is no switch. The file in the source tree contains 26 treatment plants on the
Rhine: do not copy it into other cases. To switch it off, rename it.

```text
# largest distance for moving a source to the nearest active element [m]
3000.0
# number of sources
2
# "name"   x [m]   y [m]   Q [m3/s]   C
"Plant A"   449051.744   5431651.289   0.0212   15.4
"Plant B"   451066.983   5536334.326   0.0893   14.9
```

- Each source adds the constant load `Q C` per second. Its water is **not** added.
- `C` must have the same unit as the inlet concentrations.
- A source outside the active river is moved to the nearest active element. If that is too far, the run stops and lists
  the sources. First check the coordinate system.

---

## 14. Stabilization: `stabilization.conf`

Exactly four records:

<!-- file: stabilization.conf -->
```text
# SUPG [y/n]
y
# SUPG multiplier
2.0
# residual viscosity (shock capturing) [y/n]
y
# residual viscosity multiplier
1.0
```

| Variant | Records | Behaviour |
|---|---|---|
| Galerkin | `n 2.0 n 1.0` | strong oscillations, negative values; for comparison only |
| SUPG | `y 2.0 n 1.0` | sharper fronts, some over- and undershoots |
| SUPG + residual viscosity | `y 2.0 y 1.0` | smallest oscillations, more spreading; recommended start |

No variant guarantees non-negative concentrations. Do not clip the results, report the minimum.

---

## 15. Build and run

Needs `gfortran`, `make` and NetCDF-Fortran (`nf-config` and `nc-config` in `PATH`). Without NetCDF the program builds,
but ADEnc cannot be used.

```bash
make
```

The program is `bin/drutes`. Prepare a fresh directory and start it there:

```bash
mkdir -p run1/out && cp -R mycase/drutes.conf run1/
```

```bash
cd run1 && /path/to/drutes-dev/bin/drutes > terminal.log 2>&1
```

Changes in the configuration do not need a new build. **First run one day** (`end time 86400`, one observation time),
check it as in section 16, then run the full period.

---

## 16. Check the run

```bash
grep -i "error" terminal.log
```

```bash
grep -E "ADEnc|Clean mRM|point source" out/DRUtES.log | head -40
```

| Look for | Good sign |
|---|---|
| `ADEnc material 1: alpha_L ...` | your parameters |
| `ADEnc SUPG enabled= T` | the intended stabilization |
| `ADEnc outlet profile: inlet edges=..., outlet edges=...` | both numbers positive and plausible |
| `Clean mRM tributaries, initial total Q [m3/s]: n total` | with policy 2: number and discharge of omitted tributaries |
| `Lateral donor, receiver, initial Q` | the individual tributaries |
| `ADEnc hydroflow: ... flux correction=` | below the limit `1.0`; about 0.65-0.70 is usual for the Rhine cases |
| `point sources from file ...` | only if you want point sources |
| last line of `out/dt` or of the mass balance | equals the end time |

Then check the results:

1. **Mass**: `relative_error` in `out/adenc_mass_balance.csv` should be tiny: about 1e-9 or smaller. It is set by the tolerance of the linear
   solver (1e-10), not by rounding.
2. **Dilution**: for a constant release, clean tributaries and enough time, the flow-weighted outlet concentration should
   approach `Q_in C_in / (Q_in + Q_tributaries)`.
3. **Water**: with policy 2 the flow through river sections should be close to `Qrouted`. In the Rhine tests the mean
   difference was 2-4 %, compared with 16-19 % without tributaries.
4. **Range**: report the minimum and maximum concentration. Negative values are numerical oscillations.

---

## 17. Outputs in `out/`

| File | Content |
|---|---|
| `ADE_in_watershed_solute_concentration-0.msh` | concentration at the observation times (Gmsh) |
| `ADE_in_watershed_solute_concentration-el_avg-0.msh` | element averages |
| `ADE_in_watershed_solute_inventory_density-0.msh` | `H C`, mass per area |
| `ADE_in_watershed_conc_flux-0.msh`, `...-vector-field-0.pos` | depth-integrated **water** flux, not solute flux |
| `obspt_ADE_in_watershed-N.out` | observation point N: time, `C`, `H C`, water flux (2 components), cumulative flux |
| `adenc_mass_balance.csv` | mass balance of every accepted step |
| `DRUtES.log` | log |
| `dt` | time steps |

Columns of the mass balance: `time_s, dt_s, inventory, initial_inventory, cumulative_in, cumulative_out,
cumulative_source, error, relative_error, step_error, free_residual, negative_nodal_inventory`, with deposition also
`step_deposited, cumulative_deposited`, and at the end `free_residual_sum`. Read columns by name.

The fields can be large: 1.6 GB for one 100-day Rhine run.

---

## 18. Errors

| Message | Cause and fix |
|---|---|
| `this global.conf still defines the tolerance` | old `global.conf`: remove the number before the time unit |
| `expected the tolerance of the Picard method` | tolerance missing before the boundary records (9.7) |
| `ADEnc requires a netcdf.conf transport block` | block missing, or an extra/missing value before it |
| `Remove obsolete transport.conf`, `separate legacy files are no longer supported` | delete old files from `netcdf/` (section 19) |
| `Invalid or missing ADEnc material record` | wrong pair of dispersivities and deposition (9.2) |
| `Expected end materials` | number of pairs differs from the largest material ID |
| `forcing mode must be 1` | write `1`; daily steps do not exist any more |
| `ADEnc mesh boundary IDs must start at 101` | wrong or missing physical curves |
| `Boundary records must be ordered from 101` | an ID is missing or the order is wrong (9.8) |
| `HINT: check number of boundary records in file` (also `likely it is a compiler error in ftell function`) | the file ended too early, usually the last boundary record (max ID + 1) is missing |
| `end time in unsteady boundary data must be equal or higher` | extend the `.bc` file beyond the end time |
| `cur_hrs is within NetCDF time range but exact time was not found` | NetCDF records are not at 00:00 or not daily |
| `Invalid lateral Qrouted` | NetCDF does not cover the run and the next midnight, or a tributary cell has no value |
| `requires drutes.conf/netcdf/mRM_restart_001.nc`, `Invalid ADEnc routing network` | file missing, or from another domain |
| `no active inlet edges with a physical boundary tag` | the inlet does not touch the active river: lower `Qmin`, check tags and coordinates |
| `no outward-flowing active edges` | move the outlet profile to the real outlet; check the end of the channel path |
| `Every hydroflow component needs an explicit inlet and outlet` | the river is broken into parts: last hydraulic setting `y`, lower `Qmin`, or add an inlet |
| `fixed domain became dry/missing` | discharge zero or missing during the run: raise `Qmin`, check the NetCDF period |
| `correction exceeds configured limit` | water does not balance: check `Qmin`, inlets, outlet, missing tributaries. Do not raise the limit |
| `outflow-constrained solve failed` | less water enters than storage needs: usually a missing inlet or policy `0` instead of `2` |
| `Active mRM branch re-enters transport domain` | gap in the active river: lower `Qmin` |
| `Lateral source element is inactive`, `outside FE mesh` | wrong element index in `lateral.conf` |
| `Cannot filter a component with explicit lateral sources` | a lateral source lies in a disconnected part |
| `these point sources lie farther than the tolerance` | wrong coordinates, or raise the distance after checking a map |

---

## 19. Old configurations

The configurations in `examples/adenc/` (15 cases) and `drutes.conf1` to `drutes.conf3b` were converted to the current
format on 28 December 2026, and each one passed a one-day test run. Git holds the files that ADEnc reads, without the three NetCDF files: copy or link those
into `netcdf/` of the chosen case (section 8). The cases keep their original physical settings, including **lateral policy `0`, so omitted tributaries do not dilute**.

To convert another configuration written before December 2026:

1. `global.conf`: delete the tolerance after the iteration limit.
2. `netcdf.conf`: insert the Picard tolerance after `end transport`.
3. `netcdf.conf`: check the `hydraulic settings`; set the lateral policy to `2` if omitted tributaries should dilute.
4. `solver.conf`: use `auto`.
5. Delete `transport.conf`, `riverbank.conf`, `conservative.conf`, `hydroflow.conf`, `supg.conf`, `shock.conf`.
6. Check that the links to the NetCDF files are not broken: `ls -lL drutes.conf/netcdf`.

An old record `alpha_L alpha_T k_dep` on one line without the word `uniform` is still accepted.

`drutes.conf/` in the source tree is a collection of templates for all models. It is not a ready ADEnc case: its
`global.conf` selects another model, and in Git the NetCDF files are missing.

---

## 20. Limits to tell the user

- `v`, `W` and `H` are effective quantities of a coarse grid. Travel time follows from the prescribed velocity law and
  is not an independent prediction.
- The velocity constants (`vref = 1.7`, `Qref = 1672`) and the UTM zone are fixed in `ncglobvars.f90`. Another
  catchment needs its own values and a new build.
- The river stays one or more grid cells wide. Transverse mixing depends strongly on `alpha_T`.
- No rivers that dry out, no backwater or tides, no resuspension, no reactions except first-order removal.
- Agreement with mRM discharge and a closed mass balance check the calculation. They do not replace a comparison with
  measured concentrations.

---

## 21. Checklist

- [ ] fresh directory with an empty `out/`
- [ ] `global.conf`: `ADEnc`, `2`, `3`, no tolerance, seconds, end time
- [ ] mesh: format 2.2, UTM 32N, inlets tagged from 101, outlet not tagged
- [ ] three NetCDF files open; daily records cover the run and the following midnight
- [ ] `netcdf.conf`: number of channel files agrees; transport block complete; tolerance; records 101 to max + 1
- [ ] lateral policy chosen on purpose (`2` for clean omitted tributaries)
- [ ] `.bc` series reach the end time
- [ ] `point_sources.conf` present only if wanted
- [ ] stabilization chosen on purpose
- [ ] one-day test run without `ERROR`; log and mass balance checked
- [ ] assumptions reported to the user

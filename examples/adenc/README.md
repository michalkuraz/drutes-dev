# ADEnc examples: Rhine and Moselle

Fifteen cases: five releases, each with three stabilization variants (galerkin, supg2, supg2-shock1).
Manual: docs/ADENC_MANUAL.md.

The NetCDF inputs are not in Git. Put these files, or links to them, into drutes.conf/netcdf of the case:
mRM_Fluxes_States.nc, mRM_restart_001.nc, dem.nc.

Run from a fresh working directory with a copy of drutes.conf and an empty out directory:
DRUtES deletes the contents of out/ at start-up.

Converted on 28 December 2026 to the format of the current code (Picard tolerance in netcdf.conf, linear solver auto).
Physical settings are unchanged. Lateral source policy is 0: omitted tributaries do not dilute, use 2 to include them.

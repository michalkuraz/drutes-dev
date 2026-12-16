#!/usr/bin/env python3
"""Convert a CSV list of point sources (e.g. WWTP outlets) into drutes.conf/netcdf/point_sources.conf.

usage: python3 tools/csv2point_sources.py sources.csv [tolerance_m] [out_file]

CSV columns used (header names):
  WWTP                                   source name
  X, Y                                   coordinates in the mesh system (UTM 32N); if absent,
                                         Outlet_X_UTM32N, Outlet_Y_UTM32N are used
  Effluent_water_discharge_m3_s          Q [m3/s]
  Estimated_C_WWTP_particles_m3          C [particles/m3]
"""
import csv, sys

src = sys.argv[1]
tol = float(sys.argv[2]) if len(sys.argv) > 2 else 3000.0
out = sys.argv[3] if len(sys.argv) > 3 else 'drutes.conf/netcdf/point_sources.conf'

rows = list(csv.DictReader(open(src, encoding='utf-8-sig')))
xk, yk = ('X', 'Y') if 'X' in rows[0] else ('Outlet_X_UTM32N', 'Outlet_Y_UTM32N')

lines = [
"#                             _____________________  _______________________",
"#                             ___  __ \\__  __ \\_  / / /_  /___  ____/_  ___/",
"#                             __  / / /_  /_/ /  / / /_  __/_  __/  _____ \\ ",
"#                             _  /_/ /_  _, _// /_/ / / /_ _  /___  ____/ / ",
"#                             /_____/ /_/ |_| \\____/  \\__/ /_____/  /____/  ",
"#",
"#------------- d r u t e s . c o n f / n e t c d f / p o i n t _ s o u r c e s . c o n f -------------",
"#",
"# Point sources of solute, e.g. outlets of waste water treatment plants (generated from %s)." % src.split('/')[-1],
"# Each source adds the constant load L = Q*C [units/s], spread uniformly over the river element",
"# that contains the outlet. Q is used only to compute the load: the effluent water is not added",
"# to the river discharge (it is already contained in the mRM fluxes).",
"# If the outlet is not inside an active river element, it is moved to the nearest active element,",
"# provided that element is not farther than the tolerance; otherwise DRUtES stops and lists",
"# all such sources. Without this file there are no point sources.",
"# Coordinates are mesh coordinates [m] (UTM 32N for the Rhine mesh).",
"#",
"# tolerance [m] for moving an outlet to the nearest active river element",
"%.1f" % tol,
"#",
"# number of point sources",
"%d" % len(rows),
"#",
"# name (in quotes)                       x [m]          y [m]          Q [m3/s]        C [particles/m3]",
]
for r in rows:
    name = r['WWTP'].strip().replace('"', "'")
    lines.append('%-38s %14s %14s %15s %16s' % ('"%s"' % name, r[xk].strip(), r[yk].strip(),
                 r['Effluent_water_discharge_m3_s'].strip(), r['Estimated_C_WWTP_particles_m3'].strip()))
open(out, 'w').write('\n'.join(lines) + '\n')
print('written', out, ':', len(rows), 'sources, tolerance', tol, 'm')

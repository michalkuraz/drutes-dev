#!/bin/sh
# Module dependencies of the Fortran objects, generated from the use statements of the sources.
# Usage: tools/f90deps.sh OBJDIR object.o ...  (called by the Makefile, output goes to build/f90deps.mk)
# Only the objects given on the command line are listed (e.g. the netCDF objects only when they are built).
# A line "obj: dep" without a recipe only adds a prerequisite, the compile rules stay in the Makefile.
objdir=$1
shift
objs=" $* "
awk -v objdir="$objdir" -v objs="$objs" '
  function base(f) { sub(/.*\//, "", f); sub(/\.f90$/, "", f); return objdir "/" f ".o" }
  FNR == 1 { obj = base(FILENAME) }
  {
    line = tolower($0)
    gsub(/\r/, "", line)
    sub(/!.*/, "", line)
    if (line ~ /^[ \t]*module[ \t]+[a-z0-9_]+[ \t]*$/) {
      split(line, w, /[ \t]+/); name = (w[1] == "" ? w[3] : w[2])
      if (name != "procedure") owner[name] = obj
    } else if (line ~ /^[ \t]*use[ \t,]/) {
      sub(/^[ \t]*use[ \t]*/, "", line)
      sub(/^,[ \t]*(intrinsic|non_intrinsic)[ \t]*::[ \t]*/, "", line)
      sub(/^::[ \t]*/, "", line)
      split(line, w, /[ \t,]+/)
      uses[obj, w[1]] = 1
    }
  }
  END {
    for (key in uses) {
      split(key, p, SUBSEP)
      o = p[1]; d = owner[p[2]]
      if (d == "" || d == o) continue
      if (index(objs, " " o " ") == 0 || index(objs, " " d " ") == 0) continue
      print o ": " d
    }
  }
' $(find src -name '*.f90' | sort) | sort -u

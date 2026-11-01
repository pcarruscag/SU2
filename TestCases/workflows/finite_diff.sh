#!/usr/bin/env bash
# Finite differences (SU2_DEF and SU2_CFD for each design variable, step FIN_DIFF_STEP) of the functions in the
# history. Writes of_grad_findiff.<ext>, the columns are the functions of FUNCTIONS found in the history.
# Usage: [NP=n] finite_diff.sh CONFIG
source "$(dirname "$0")/common.sh"

# Function names of the table and their history headers ([zone] for multizone problems).
FUNCTIONS="AVG_DENSITY:Avg_Density AVG_ENTHALPY:Avg_Enthalpy AVG_NORMALVEL:Avg_NormalVel DRAG:CD EFFICIENCY:CEff
  FORCE_X:CFx FORCE_Y:CFy FORCE_Z:CFz LIFT:CL MOMENT_X:CMx MOMENT_Y:CMy MOMENT_Z:CMz SIDEFORCE:CSF SURFACE_MACH:Avg_Mach
  SURFACE_MASSFLOW:Avg_Massflow SURFACE_MOM_DISTORTION:Momentum_Distortion SURFACE_PRESSURE_DROP:Pressure_Drop
  SURFACE_SECONDARY:Secondary_Strength SURFACE_SECOND_OVER_UNIFORM:Secondary_Over_Uniformity
  SURFACE_STATIC_PRESSURE:Avg_Press SURFACE_STATIC_TEMPERATURE:Avg_Temp SURFACE_TOTAL_PRESSURE:Avg_TotalPress
  SURFACE_TOTAL_TEMPERATURE:Avg_TotalTemp SURFACE_UNIFORMITY:Uniformity AVG_TEMPERATURE:AvgTemp TOTAL_HEATFLUX:HF"

config=$1
step=$(opt "$config" FIN_DIFF_STEP)
ext=$(tab_ext "$config")
n_dv=$(dv_options "$config" 1 | awk -F, '/^DV_KIND=/ { print NF }')
# Multizone problems write the history to <config name>.<ext>.
if [ -n "$(opt "$config" CONFIG_LIST)" ]; then history=config_CFD; else history=$(opt "$config" CONV_FILENAME); fi
history=${history:-history}.$ext

# primal FILE [OPTIONS]: run the primal and append the header and last line of its history to FILE.
primal() {
  local file=$1
  shift
  cfg "$config" config_CFD.cfg MATH_PROBLEM=DIRECT "$@"
  run SU2_CFD config_CFD.cfg
  { head -n 1 "$history"; tail -n 1 "$history"; } >> "$file"
}

primal functions
for ((i = 0; i < n_dv; i++)); do
  mapfile -t dvs < <(dv_options "$config" "$step" $i)
  cfg "$config" config_DEF.cfg "${dvs[@]}" MESH_OUT_FILENAME=mesh_findiff.su2
  run SU2_DEF config_DEF.cfg
  primal functions MESH_FILENAME=mesh_findiff.su2
done

# Row 0 has the values of the original design, the gradients are (f - f0) / step.
awk -F, -v format="$(opt "$config" TABULAR_FORMAT)" -v step="$step" -v functions="$FUNCTIONS" "$TABLE_AWK"'
  NR % 2 == 1 { gsub(/[" ]/, ""); split($0, cols, ","); next }
  {
    i = NR / 2 - 1
    for (j in cols) { x = $j; gsub(/ /, "", x); f[i, cols[j]] = x }
  }
  END {
    n_dv = NR / 2 - 1
    name[n = 1] = "VARIABLE"
    split(functions, pairs, " ")
    for (zone = -1; zone <= 9; zone++) {
      suffix = zone < 0 ? "" : "[" zone "]"
      for (k = 1; k in pairs; k++) {
        split(pairs[k], p, ":")
        if ((0, p[2] suffix) in f) { name[++n] = p[1] suffix; column[n] = p[2] suffix }
      }
    }
    name[++n] = "FINDIFF_STEP"
    header(name, n)
    for (i = 1; i <= n_dv; i++) {
      v[1] = i - 1
      for (k = 2; k < n; k++) v[k] = pyrepr((f[i, column[k]] - f[0, column[k]]) / step)
      v[n] = pyfloat(step)
      row(v, n)
    }
  }' functions > "of_grad_findiff.$ext"
rm functions

#!/usr/bin/env bash
# Gradients by direct differentiation (SU2_CFD_DIRECTDIFF, one run per design variable). Writes of_grad_directdiff.<ext>.
# Usage: [NP=n] direct_diff.sh CONFIG
source "$(dirname "$0")/common.sh"

config=$1
history=$(opt "$config" CONV_FILENAME)
history=${history:-history}.$(tab_ext "$config")
table=of_grad_directdiff.$(tab_ext "$config")
n_dv=$(dv_options "$config" 1 | awk -F, '/^DV_KIND=/ { print NF }')

for ((i = 0; i < n_dv; i++)); do
  mapfile -t dvs < <(dv_options "$config" 1.0 $i)
  cfg "$config" config_CFD_DIRECTDIFF.cfg MATH_PROBLEM=DIRECT DIRECT_DIFF=DESIGN_VARIABLES "${dvs[@]}"
  run SU2_CFD_DIRECTDIFF config_CFD_DIRECTDIFF.cfg
  # Derivatives of the last iteration, in the columns d[<history name>].
  tail -n 1 "$history" | paste -d '\n' <(head -n 2 "$history" | tr -d '"\\ ' | grep -v '^VARIABLES=$' | head -n 1) - >> derivatives
done

# One row per design variable, one column per function (with its legacy name).
awk -v format="$(opt "$config" TABULAR_FORMAT)" -v n_dv="$n_dv" "$TABLE_AWK"'
  BEGIN {
    split("DRAG:CD EFFICIENCY:CEff FORCE_X:CFx FORCE_Y:CFy FORCE_Z:CFz LIFT:CL MOMENT_X:CMx MOMENT_Y:CMy MOMENT_Z:CMz SIDEFORCE:CSF", map, " ")
  }
  NR % 2 == 1 { split($0, names, ","); next }
  {
    split($0, values, ",")
    for (j in names) d[int(NR / 2) - 1, names[j]] = values[j]
  }
  END {
    name[1] = "VARIABLE"; n = 1
    for (k = 1; k in map; k++) {
      split(map[k], pair, ":")
      if ((0, "d[" pair[2] "]") in d) { name[++n] = pair[1]; column[n] = "d[" pair[2] "]" }
    }
    header(name, n)
    for (i = 0; i < n_dv; i++) {
      v[1] = i
      for (k = 2; k <= n; k++) { x = d[i, column[k]]; gsub(/ /, "", x); v[k] = pyfloat(x) }
      row(v, n)
    }
  }' derivatives > "$table"
rm derivatives

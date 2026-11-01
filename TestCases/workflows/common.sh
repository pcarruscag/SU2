# Helpers for the workflow scripts (sourced). Configs are modified on the fly, the originals are never edited.
set -euo pipefail

NP=${NP:-1}

# run BINARY CFG: run an SU2 binary, with mpirun when NP > 1.
run() {
  if [ "$NP" -gt 1 ]; then mpirun -n "$NP" "$@"; else "$@"; fi
}

# opt CFG KEY: value of an option (empty if not set), lines ending with \ continue on the next line.
opt() {
  awk -v key="$2" '
    { sub(/%.*/, "") }
    continued { line = line $0 } !continued { line = $0 }
    { continued = sub(/\\[ \t]*$/, "", line) }
    !continued && line ~ "^[ \t]*" key "[ \t]*=" { sub(/^[^=]*=[ \t]*/, "", line); sub(/[ \t]+$/, "", line); v = line }
    END { print v }' "$1"
}

# cfg IN OUT [KEY=VALUE ...]: copy of IN with the given options replaced (or appended).
cfg() {
  local in=$1 out=$2
  shift 2
  printf '%s\n' "$@" | awk '
    NR == FNR { k = substr($0, 1, index($0, "=") - 1); set[k] = substr($0, index($0, "=") + 1); next }
    { line = $0; sub(/%.*/, "", line) }
    match(line, /^[ \t]*[A-Za-z0-9_]+[ \t]*=/) {
      k = line; sub(/^[ \t]*/, "", k); sub(/[ \t]*=.*/, "", k)
      if (k in set) { print k "= " set[k]; done[k] = 1; next }
    }
    { print }
    END { for (k in set) if (!(k in done)) print k "= " set[k] }' - "$in" > "$out"
}

# restart_ext CFG: extension of the restart files.
restart_ext() {
  case $(opt "$1" OUTPUT_FILES) in *RESTART_ASCII*) echo csv ;; *) echo dat ;; esac
}

# tab_ext CFG: extension of the tabular files.
tab_ext() {
  case $(opt "$1" TABULAR_FORMAT) in TECPLOT) echo dat ;; *) echo csv ;; esac
}

# adj_suffix CFG: suffix of the adjoint files for the objective(s) of CFG.
adj_suffix() {
  case $(opt "$1" OBJECTIVE_FUNCTION | tr -d ' ') in
    *,*) echo combo ;;
    DRAG) echo cd ;;
    LIFT) echo cl ;;
    MOMENT_Z) echo cmz ;;
    *) echo "adj_suffix: unknown objective in $1" >&2; return 1 ;;
  esac
}

# restart_to_solution CFG FLOW|ADJ [SUFFIX]: rename the restart files of the last run to the solution files read by
# the next run (including files with zone or time step suffixes).
restart_to_solution() {
  local kind restart solution ext f
  kind=$([ "$2" = ADJ ] && echo ADJ_ || true)
  restart=$(opt "$1" "RESTART_${kind}FILENAME")
  solution=$(opt "$1" "SOLUTION_${kind}FILENAME")
  restart=${restart%.*}${3:+_$3}
  solution=${solution%.*}${3:+_$3}
  ext=$(restart_ext "$1")
  [ "$restart" = "$solution" ] && return
  for f in "$restart.$ext" "$restart"_*."$ext"; do
    [ -e "$f" ] && mv "$f" "$solution${f#"$restart"}"
  done
  return 0
}

# dv_options CFG STEP [INDEX]: DV_KIND, DV_MARKER, DV_PARAM and DV_VALUE from DEFINITION_DV. The values are STEP, or
# STEP for the variable INDEX (from 0) and 0 for the others.
dv_options() {
  opt "$1" DEFINITION_DV | awk -v step="$2" -v index_="${3:--1}" '
    BEGIN { RS = ";"; kinds[11] = "FFD_CONTROL_POINT"; kinds[19] = "FFD_CONTROL_POINT_2D"; kinds[30] = "HICKS_HENNE" }
    NF {
      gsub(/[()]/, ""); split($0, f, "|"); split(f[1], head, ",")
      kind = head[1] + 0; gsub(/[ \t\n]/, "", f[2]); gsub(/^[ \t\n]+|[ \t\n]+$/, "", f[3])
      if (!(kind in kinds) || head[2] + 0 != 1) { print "dv_options: unsupported DV " $0 > "/dev/stderr"; error = 1; exit 1 }
      n++; kind_list = kind_list (n > 1 ? ", " : "") kinds[kind]
      param_list = param_list (n > 1 ? "; " : "") "(" f[3] ")"
      value_list = value_list (n > 1 ? ", " : "") (index_ < 0 || index_ == n - 1 ? step : 0)
      if (!(f[2] in seen)) { seen[f[2]] = 1; markers = markers (markers ? ", " : "") f[2] }
    }
    END {
      if (error) exit 1
      print "DV_KIND=" kind_list; print "DV_MARKER=( " markers " )"; print "DV_PARAM=" param_list; print "DV_VALUE=" value_list
    }'
}

# Functions for awk programs that write tables (prepend to the program).
TABLE_AWK=$(cat "$(dirname "${BASH_SOURCE[0]}")/table.awk")

# grad_table OUT FORMAT STEP: write the gradients of SU2_DOT (file of_grad) as the table VARIABLE, GRADIENT, FINDIFF_STEP.
grad_table() {
  awk -v format="$2" -v step="$3" "$TABLE_AWK"'
    NR == 1 { split("VARIABLE GRADIENT FINDIFF_STEP", name, " "); header(name, 3); next }
    { v[1] = NR - 2; v[2] = pyfloat($1); v[3] = pyfloat(step); row(v, 3) }' of_grad > "$1"
  rm of_grad
}

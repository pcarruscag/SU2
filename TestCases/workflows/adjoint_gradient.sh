#!/usr/bin/env bash
# Adjoint gradient: primal, adjoint and projection (SU2_DOT). Writes of_grad_<objective>.<ext>.
# Usage: [NP=n] adjoint_gradient.sh discrete|continuous [--primal-only|--adjoint-only] CONFIG
source "$(dirname "$0")/common.sh"

case $1 in
  discrete) adjoint_options=(MATH_PROBLEM=DISCRETE_ADJOINT) cfd=SU2_CFD_AD dot=SU2_DOT_AD step=0.001 ;;
  continuous) adjoint_options=(MATH_PROBLEM=CONTINUOUS_ADJOINT) cfd=SU2_CFD dot=SU2_DOT step=0.0001 ;;
  *) echo "usage: $0 discrete|continuous [--primal-only|--adjoint-only] CONFIG" >&2; exit 1 ;;
esac
run_primal=yes
run_adjoint=yes
case $2 in
  --primal-only) run_adjoint=no; shift ;;
  --adjoint-only) run_primal=no; shift ;;
esac
config=$2

if [ $run_primal = yes ]; then
  cfg "$config" config_CFD.cfg MATH_PROBLEM=DIRECT
  run SU2_CFD config_CFD.cfg
  restart_to_solution "$config" FLOW
fi
[ $run_adjoint = yes ] || exit 0

suffix=$(adj_suffix "$config")

# SU2_DOT reads the surface sensitivities of the continuous adjoint from the surface file.
files=$(opt "$config" OUTPUT_FILES | tr -d '()')
if [ "$1" = continuous ] && [[ $files != *SURFACE_CSV* ]]; then
  adjoint_options+=("OUTPUT_FILES=(${files:+$files, }SURFACE_CSV)")
fi

projection_options=()
solution=$(opt "$config" SOLUTION_ADJ_FILENAME)
if [ ! -e "${solution%.*}_$suffix.$(restart_ext "$config")" ]; then
  # Nothing to restart the adjoint from.
  adjoint_options+=(RESTART_SOL=NO)
fi
if [ "$(opt "$config" TIME_DOMAIN)" = YES ]; then
  # The adjoint runs over the time steps after the restart of the primal.
  n=$(($(opt "$config" TIME_ITER) - $(opt "$config" RESTART_ITER)))
  adjoint_options+=(TIME_ITER=$n RESTART_SOL=NO)
  projection_options+=(UNST_ADJOINT_ITER=$n)
fi

cfg "$config" config_CFD_adjoint.cfg "${adjoint_options[@]}"
run $cfd config_CFD_adjoint.cfg
restart_to_solution "$config" ADJ "$suffix"

mapfile -t dvs < <(dv_options "$config" $step)
cfg "$config" config_DOT.cfg "${adjoint_options[@]}" "${projection_options[@]}" "${dvs[@]}"
run $dot config_DOT.cfg
grad_table "of_grad_$suffix.$(tab_ext "$config")" "$(opt "$config" TABULAR_FORMAT)" $step

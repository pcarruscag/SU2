#!/usr/bin/env bash
# Polar sweep, each angle of attack restarts from the previous one. Writes the last history line of each angle to polar.<ext>.
# Usage: [NP=n] polar.sh "AOA1 AOA2 ..." CONFIG
source "$(dirname "$0")/common.sh"

config=$2
history=$(opt "$config" CONV_FILENAME)
history=${history:-history}.$(tab_ext "$config")
polar=polar.$(tab_ext "$config")
restart=NO
rm -f "$polar"

for aoa in $1; do
  cfg "$config" config_CFD.cfg AOA="$aoa" RESTART_SOL=$restart
  run SU2_CFD config_CFD.cfg
  restart_to_solution "$config" FLOW
  restart=YES
  [ -e "$polar" ] || head -n 2 "$history" | grep -v '^VARIABLES' | sed 's/^/"AOA", /' > "$polar"
  echo "$aoa, $(tail -n 1 "$history")" >> "$polar"
done

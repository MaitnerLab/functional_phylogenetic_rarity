#!/bin/bash
# 2026-12-04. Bird re-runs that follow from (a) one row per species in trait_data/unique_traits/birds.rds
# (03_prep_traits.R; user decision 2026-12-04) and (b) the rebuilt bird unique-trait trees.
# Starts only after chain_bird_unique.sh has finished. One job at a time; resumable.
cd "C:/Users/bmaitner/Desktop/current_projects/functional_phylogenetic_rarity" || exit 1
R=archive_unstandardized/_rebuild; L=$R/chain_bird_traits.log; D=$R/chain_bird_traits.done; touch "$D"
C=$R/chain_bird_unique.log
say() { echo "=== $(date '+%F %T') $*" >> "$L"; }
waitmem() {
  for i in $(seq 1 60); do
    mb=$(powershell -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)" 2>/dev/null | tr -d '\r')
    nr=$(tasklist 2>/dev/null | grep -c -i "^Rscript.exe")
    if [ "${mb:-0}" -ge 1000 ] && [ "$nr" -eq 0 ]; then return 0; fi
    [ $((i % 30)) -eq 1 ] && say "waiting: available ${mb} MB, other Rscript processes ${nr}"
    sleep 60
  done; say "waited 1 h, going ahead anyway (available ${mb} MB)"; }
step() {
  name=$1; shift
  if grep -q -x "$name" "$D"; then say "SKIP $name (done earlier)"; return 0; fi
  waitmem; say "START $name: $*"; "$@" >> "$L" 2>&1; rc=$?; say "END rc=$rc $name"
  if [ $rc -ne 0 ]; then say "CHAIN STOPPED at $name"; exit $rc; fi
  echo "$name" >> "$D"; }

until [ -f "$C" ] && grep -q "CHAIN DONE\|CHAIN STOPPED\|not starting\|expected 100" "$C"; do sleep 120; done
grep -q "CHAIN DONE" "$C" || { say "bird unique chain did not finish; not starting"; exit 1; }

# move the bird leave-k-out and blend caches aside, and clear the bird rows of the gradient caches (once)
if ! grep -q -x archived "$D"; then
  mkdir -p archive_unstandardized/surrogacy_leave_k_out
  for f in surrogacy_leave_k_out/birds_*.rds; do [ -e "$f" ] && mv -n "$f" archive_unstandardized/surrogacy_leave_k_out/; done
  say "archived bird leave-k-out caches"; echo archived >> "$D"
fi
step drop_bird_rows Rscript $R/drop_bird_rows.R

step leave_k_out        Rscript 21_leave_k_out_surrogacy.R
step distance_blend     Rscript 22_distance_blend_comparison.R birds 2 3000
step blend_cv_coverage  Rscript 30_blend_cv_by_coverage.R birds 3 3000
step real_rate_cv       Rscript R/compute_real_rate_cv.R
step single_trait_grad  Rscript 15_single_trait_gradient.R
step baseline_gradient  Rscript R/compute_baseline_gradient_byrep.R
step posterior_draws    Rscript 32_posterior_draw_sensitivity.R birds 20 1
say "CHAIN DONE"

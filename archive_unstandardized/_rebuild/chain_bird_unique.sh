#!/bin/bash
# 2026-12-04. Rebuild of the bird UNIQUE-trait trees on standardized traits, lumped species as
# species means (user decision 2026-12-04), and the downstream re-run. Starts only after
# chain_shared_downstream.sh has finished. One job at a time; resumable (chain_bird_unique.done).
cd "C:/Users/bmaitner/Desktop/current_projects/functional_phylogenetic_rarity" || exit 1
R=archive_unstandardized/_rebuild; L=$R/chain_bird_unique.log; D=$R/chain_bird_unique.done; touch "$D"
B=$R/chain_shared_downstream.log
say() { echo "=== $(date '+%F %T') $*" >> "$L"; }
arch() { for p in "$@"; do if [ -e "$p" ] && [ ! -e "archive_unstandardized/$p" ]; then mkdir -p "archive_unstandardized/$(dirname "$p")" && mv "$p" "archive_unstandardized/$p" && say "archived $p"; fi; done; }
waitmem() {   # wait (at most 1 h) for at least 1 GB of available memory and no Rscript of another job
  for i in $(seq 1 60); do
    mb=$(powershell -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)" 2>/dev/null | tr -d '\r')
    nr=$(tasklist 2>/dev/null | grep -c -i "^Rscript.exe")
    if [ "${mb:-0}" -ge 1000 ] && [ "$nr" -eq 0 ]; then return 0; fi
    [ $((i % 30)) -eq 1 ] && say "waiting: available ${mb} MB, other Rscript processes ${nr}"
    sleep 60
  done; say "waited 1 h, going ahead anyway (available ${mb} MB)"; }
step() {      # step <name> <command...>
  name=$1; shift
  if grep -q -x "$name" "$D"; then say "SKIP $name (done earlier)"; return 0; fi
  waitmem; say "START $name: $*"; "$@" >> "$L" 2>&1; rc=$?; say "END rc=$rc $name"
  if [ $rc -ne 0 ]; then say "CHAIN STOPPED at $name"; exit $rc; fi
  echo "$name" >> "$D"; }

# 0. wait for the shared-set chain
until [ -f "$B" ] && grep -q "CHAIN DONE\|CHAIN STOPPED\|not starting\|expected 100" "$B"; do sleep 120; done
grep -q "CHAIN DONE" "$B" || { say "shared-set chain did not finish; not starting"; exit 1; }

# 1. move the old bird unique-trait trees and tip tables aside (once), then refit and prune
if ! grep -q -x trees_archived "$D"; then
  for base in phylogenies/output/unique_traits trait_data/output/unique_traits; do for d in birds birds_full_tree; do
    if [ -d "$base/$d" ] && [ ! -e "$base/${d}_unstandardized" ]; then mv "$base/$d" "$base/${d}_unstandardized" && say "moved $base/$d -> ${d}_unstandardized"; fi
  done; done
  echo trees_archived >> "$D"
fi
step trees Rscript 04d_rebuild_standardized_trees.R birds_unique 1 100 mean
n=$(ls phylogenies/output/unique_traits/birds_full_tree/*.tre | wc -l); [ "$n" -eq 100 ] || { say "expected 100 rebuilt trees, found $n"; exit 1; }
step prune_birds Rscript 04c_prune_birds_to_mapped.R

# 2. move the old bird unique-trait results aside (once)
if ! grep -q -x archived "$D"; then
  arch spatial_data/output/pd_and_fd_tidy/unique_traits/birds spatial_data/output/pd_and_fd_tidy/unique_traits/birds_no_pca \
       trait_data/output/unique_traits/pca_stats/birds_unique.csv \
       surrogacy/birds/unique \
       surrogacy/tuning/bird_unique surrogacy/tuning/bird_unique_n_penalty_tuning.rds surrogacy/tuning/bird_unique_n_penalty_tuning.csv surrogacy/tuning/bird_unique_n_penalty_tuning.jpg \
       surrogacy_area/birds/unique surrogacy_area_endemism/birds/unique surrogacy_area_dendrofd/birds/unique
  echo archived >> "$D"
fi

# 3. downstream
step edfu_birds_unique Rscript R/compute_full_edfu.R birds unique
step area_surrogacy    Rscript 11_area_level_surrogacy.R
step area_endemism     Rscript 12_area_endemism_surrogacy.R
step area_dendro       Rscript 13_area_dendro_fd_surrogacy.R
step rasters           Rscript 05_make_diversity_metric_rasters.R
{ head -n 94 10_species_level_surrogacy.R; sed -n '189,239p' 10_species_level_surrogacy.R; } > $R/10_bird_tuning.R
step species_tuning_birds    Rscript $R/10_bird_tuning.R
step species_surrogacy_birds Rscript 10b_species_level_surrogacy_birds.R 2
rm -f Rplots.pdf
say "CHAIN DONE"

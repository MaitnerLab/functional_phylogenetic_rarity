#!/bin/bash
# 2026-12-05. Mammal UNIQUE-trait downstream re-run. Found while the shared-set chain ran: the mammal
# unique-trait trees were rebuilt on 2026-09-30 (longevity correction, standardized traits), but these
# caches still dated from August, i.e. from the earlier (uncorrected, unstandardized) trees:
#   species-level surrogacy (script 10) and its n_penalty tuning, area-level surrogacy (11),
#   endemism surrogacy (12), dendrogram surrogacy (13), rasters (05), and the mammal rows of the
#   single-trait and baseline gradient caches (15, R/compute_baseline_gradient_byrep.R).
# Starts only after chain_bird_traits.sh has finished. One job at a time; resumable.
cd "C:/Users/bmaitner/Desktop/current_projects/functional_phylogenetic_rarity" || exit 1
R=archive_unstandardized/_rebuild; L=$R/chain_mammal_unique.log; D=$R/chain_mammal_unique.done; touch "$D"
P=$R/chain_bird_traits.log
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

# 0. wait for the last bird chain
until [ -f "$P" ] && grep -q "CHAIN DONE\|CHAIN STOPPED\|not starting" "$P"; do sleep 120; done
grep -q "CHAIN DONE" "$P" || { say "bird trait-table chain did not finish; not starting"; exit 1; }

# 1. move the August mammal unique-trait results aside (once). The whole tuning folder goes, including
#    the np200 and np400 sweeps added on 2026-12-05, because the saved tuning table mixed sweeps from
#    the old trees (np10 to np100) with sweeps from the current ones.
if ! grep -q -x archived "$D"; then
  arch spatial_data/output/pd_and_fd_tidy/unique_traits/mammals spatial_data/output/pd_and_fd_tidy/unique_traits/mammals_no_pca \
       trait_data/output/unique_traits/pca_stats/mammals_unique.csv \
       surrogacy/mammals/unique \
       surrogacy/tuning/mammal_unique surrogacy/tuning/mammal_unique_n_penalty_tuning.rds surrogacy/tuning/mammal_unique_n_penalty_tuning.csv surrogacy/tuning/mammal_unique_n_penalty_tuning.jpg \
       surrogacy_area/mammals/unique surrogacy_area_endemism/mammals/unique surrogacy_area_dendrofd/mammals/unique
  echo archived >> "$D"
fi

# 2. downstream (each script skips the taxon x trait sets whose caches are in place)
step area_surrogacy    Rscript 11_area_level_surrogacy.R
step area_endemism     Rscript 12_area_endemism_surrogacy.R
step area_dendro       Rscript 13_area_dendro_fd_surrogacy.R
step rasters           Rscript 05_make_diversity_metric_rasters.R
head -n 186 10_species_level_surrogacy.R > $R/10_mammal_half.R
step species_surrogacy_mammals Rscript $R/10_mammal_half.R
step species_summary_birds     Rscript 10b_species_level_surrogacy_birds.R 2
step drop_mammal_rows  Rscript $R/drop_mammal_rows.R
step single_trait_grad Rscript 15_single_trait_gradient.R
step baseline_gradient Rscript R/compute_baseline_gradient_byrep.R
rm -f Rplots.pdf
say "CHAIN DONE"

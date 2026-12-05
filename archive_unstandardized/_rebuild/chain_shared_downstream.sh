#!/bin/bash
# 2026-12-04. Downstream re-run for the two SHARED-trait sets after their trait-scaled trees were
# rebuilt on standardized traits (04d_rebuild_standardized_trees.R). One job at a time. Resumable:
# every step either skips work found on disk or is cheap; finished steps are recorded in chain.done.
# Old results are moved, unchanged, to archive_unstandardized/<same relative path>.
# Bird UNIQUE-trait results are untouched here (their trees are rebuilt separately).
cd "C:/Users/bmaitner/Desktop/current_projects/functional_phylogenetic_rarity" || exit 1
R=archive_unstandardized/_rebuild; L=$R/chain_shared_downstream.log; D=$R/chain_shared_downstream.done; touch "$D"
A="C:/Users/bmaitner/AppData/Local/Temp/claude/s/481805840598/scratchpad/rebuild_shared_chain.log"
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

# 0. wait for the tree rebuild chain
until grep -q "CHAIN DONE\|CHAIN STOPPED" "$A"; do sleep 60; done
grep -q "CHAIN DONE" "$A" || { say "tree chain did not finish; not starting"; exit 1; }
n1=$(ls phylogenies/output/shared_traits/mammals/*.tre | wc -l); n2=$(ls phylogenies/output/shared_traits/birds_full_tree/*.tre | wc -l)
[ "$n1" -eq 100 ] && [ "$n2" -eq 100 ] || { say "expected 100 + 100 rebuilt trees, found $n1 + $n2"; exit 1; }

# 1. prune the rebuilt bird shared-trait trees to the mapped species
step prune_birds Rscript 04c_prune_birds_to_mapped.R

# 2. move the old shared-trait results aside (once)
if ! grep -q -x archived "$D"; then
  mkdir -p archive_unstandardized/tables && cp -n tables/*.csv archive_unstandardized/tables/
  arch spatial_data/output/pd_and_fd_tidy/shared_traits/mammals spatial_data/output/pd_and_fd_tidy/shared_traits/birds \
       surrogacy/mammals/shared surrogacy/birds/shared \
       surrogacy/tuning/mammal_shared surrogacy/tuning/mammal_shared_n_penalty_tuning.rds surrogacy/tuning/mammal_shared_n_penalty_tuning.csv surrogacy/tuning/mammal_shared_n_penalty_tuning.jpg \
       surrogacy/tuning/bird_shared surrogacy/tuning/bird_shared_n_penalty_tuning.rds surrogacy/tuning/bird_shared_n_penalty_tuning.csv surrogacy/tuning/bird_shared_n_penalty_tuning.jpg \
       surrogacy_area/mammals/shared surrogacy_area/birds/shared \
       surrogacy_area_endemism/mammals/shared surrogacy_area_endemism/birds/shared \
       surrogacy_area_dendrofd/mammals/shared surrogacy_area_dendrofd/birds/shared \
       surrogacy_area_sensitivity \
       novelty_data/output/molecular_v_time_v_traits/mammal_novelty_comparisons.RDS
  echo archived >> "$D"
fi

# 3. species-level distinctiveness and uniqueness; molecular benchmark
step edfu_mammals_shared Rscript R/compute_full_edfu.R mammals shared
step edfu_birds_shared   Rscript R/compute_full_edfu.R birds shared
step molecular_benchmark Rscript 17_molecular_benchmark_summary.R

# 4. area-level surrogacy (scripts run all four sets; the unique sets are read from their caches)
step area_surrogacy  Rscript 11_area_level_surrogacy.R
step area_endemism   Rscript 12_area_endemism_surrogacy.R
step area_dendro     Rscript 13_area_dendro_fd_surrogacy.R
step si_sensitivity  Rscript 16_si_sensitivity_analyses.R

# 5. diversity rasters (script skips the unique-set files already on disk)
step rasters Rscript 05_make_diversity_metric_rasters.R

# 6. species-level surrogacy. Script 10 is run in pieces, unedited: its mammal half (lines 1-186:
#    set-up, mammal n_penalty tuning, mammal curves) and its bird tuning block (lines 189-239);
#    the bird curves are 10b. The FD-metric section at the end of script 10 is not run.
head -n 186 10_species_level_surrogacy.R > $R/10_mammal_half.R
{ head -n 94 10_species_level_surrogacy.R; sed -n '189,239p' 10_species_level_surrogacy.R; } > $R/10_bird_tuning.R
step species_surrogacy_mammals Rscript $R/10_mammal_half.R
step species_tuning_birds      Rscript $R/10_bird_tuning.R
step species_surrogacy_birds   Rscript 10b_species_level_surrogacy_birds.R 2
rm -f Rplots.pdf
say "CHAIN DONE"

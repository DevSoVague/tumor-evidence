#!/usr/bin/env bash
# Rebuild every result from public data and compare it with what is committed.
#
#   bash scripts/reproduce.sh            # from the repo root, on a machine with ~10 GB free
#   TE_DATA_DIR=/somewhere bash scripts/reproduce.sh
#
# Steps: environment -> HER2 (fetch, table, audit, benchmark) -> tissue of origin (fetch,
# audit, features, TCGA training, FROZEN MET500 test) -> exploratory analyses (I-SPY 2,
# detector, diagnosis, fixes, conformal) -> compare regenerated reports with git HEAD.
#
# Never re-run here: `te origin liver-genes`, `fit-final`, `write-frozen`. They rewrite the
# frozen files in configs/ and models/. The MET500 test uses the committed frozen models,
# and the freeze guard refuses to run if anything frozen changed.
#
# Exit code 0 = every regenerated report matches HEAD (timestamps and runtimes ignored).
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$HOME/.local/bin:$PATH"
command -v uv >/dev/null || { echo "uv not found: curl -LsSf https://astral.sh/uv/install.sh | sh"; exit 1; }

log() { printf '\n[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }
run() { log "$*"; "$@"; }
start=$(date +%s)
fail=0
normalise() {  # drop run-specific timestamps, runtimes and memory figures
  sed -E -e 's/Generated [0-9]{4}-[0-9]{2}-[0-9]{2}[ T][0-9:]+( UTC)?/Generated <time>/g' \
         -e 's/"written_at": "[^"]*"/"written_at": "<time>"/g' \
         -e 's/[0-9]+ min [0-9]+ s([^A-Za-z0-9_]|$)/<runtime>\1/g' \
         -e 's/[0-9]+(\.[0-9]+)? ?s([^A-Za-z0-9_]|$)/<runtime>\2/g' \
         -e 's/peak RSS [0-9]+ MB/peak RSS <mem>/g'
}

run uv sync --locked
# HER2
run uv run te fetch
run uv run te her2 all
run uv run te her2 benchmark
# Tissue of origin
run uv run te fetch origin
run uv run te origin audit
run uv run te origin features
run uv run te origin train
# `train` rewrites reports/origin_tcga_selection.json, a FROZEN input (its sha256 is in
# configs/frozen.yaml). Check it matches the frozen copy apart from its timestamp, then restore
# the committed file so the freeze guard sees exactly what was frozen.
if diff -q <(git show HEAD:reports/origin_tcga_selection.json | normalise) \
           <(normalise < reports/origin_tcga_selection.json) >/dev/null; then
  echo "  MATCH  reports/origin_tcga_selection.json (apart from its timestamp)"
else
  echo "  DIFF   reports/origin_tcga_selection.json: TCGA selection no longer matches the freeze"; fail=1
fi
git checkout -- reports/origin_tcga_selection.json
run uv run te origin external          # frozen test: refuses unless the freeze guard passes
# Exploratory (post hoc, outside the frozen paths)
run uv run python -m tumor_evidence.exploratory.ispy2 fetch
run uv run python -m tumor_evidence.exploratory.ispy2
run uv run python -m tumor_evidence.exploratory.ood
run uv run python -m tumor_evidence.exploratory.ood_diagnosis
run uv run python -m tumor_evidence.exploratory.ood_fix
run uv run python -m tumor_evidence.exploratory.conformal
run uv run pytest -q

log "Comparing regenerated reports with git HEAD"
for f in $(git ls-files 'reports/*.md' 'reports/*.csv' 'reports/*.json'); do
  if diff -q <(git show "HEAD:$f" | normalise) <(normalise < "$f") >/dev/null; then
    echo "  MATCH  $f"
  else
    echo "  DIFF   $f"; fail=1
  fi
done
uv run python - <<'EOF' || fail=1
import pandas as pd
from tumor_evidence import paths
new = pd.read_parquet(paths.processed_dir() / "origin_met500_predictions.parquet")
old = pd.read_parquet("reports/origin_met500_predictions.parquet")
num = [c for c in old.columns if old[c].dtype.kind in "fi"]
same = (new.shape == old.shape and (new[num] - old[num]).abs().max().max() < 1e-9
        and new.drop(columns=num).equals(old.drop(columns=num)))
print(f"  {'MATCH' if same else 'DIFF '}  frozen MET500 predictions (parquet, 500 patients)")
raise SystemExit(0 if same else 1)
EOF
log "Done in $(( ($(date +%s) - start) / 60 )) min. $([ $fail = 0 ] && echo 'Everything reproduces.' || echo 'Some outputs DIFFER: see above.')"
exit $fail

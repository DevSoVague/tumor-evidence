#!/usr/bin/env bash
# One-time setup on a Brev instance. Safe to re-run.
#
#   brev exec <instance> "cd ~/workspace/tumor-evidence && bash scripts/brev_setup.sh"
#
# Installs uv, builds the locked environment (with RAPIDS when a GPU is present), downloads
# the pinned data, builds the HER2 table + audit, and prints `te doctor`.
set -euo pipefail
cd "$(dirname "$0")/.."

case "$PWD" in
  /home/*/workspace/*) ;;
  *) echo "warning: $PWD is outside ~/workspace; Brev keeps only ~/workspace when an instance stops." >&2 ;;
esac

if ! command -v uv >/dev/null 2>&1; then
  curl -LsSf https://astral.sh/uv/install.sh | sh
fi
export PATH="$HOME/.local/bin:$PATH"

if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
  echo "GPU found: $(nvidia-smi --query-gpu=name --format=csv,noheader | head -1)"
  uv sync --locked --extra gpu
else
  echo "No GPU found: CPU environment only."
  uv sync --locked
fi

uv run te fetch
uv run te her2 all > /dev/null
uv run te her2 benchmark > /dev/null
uv run te doctor
echo
echo "Done. Audit written to reports/her2_audit.md"
echo "App: run 'uv run streamlit run app/Home.py' here, then on your laptop:"
echo "     brev port-forward <instance> -p 8501:8501   ->   http://localhost:8501"

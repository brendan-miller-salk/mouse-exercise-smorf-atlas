#!/usr/bin/env bash
# Run the atlas locally: http://localhost:${PORT:-8501}
#   PORT=8505 scripts/launch_local.sh
#   ATLAS_CONDA_ENV=myenv scripts/launch_local.sh   (activate a conda env first)
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if [[ -n "${ATLAS_CONDA_ENV:-}" ]]; then
    CONDA_SH="${CONDA_PROFILE:-$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh}"
    # shellcheck disable=SC1090
    source "$CONDA_SH"
    conda activate "$ATLAS_CONDA_ENV"
fi

cd "$ROOT"   # Streamlit reads .streamlit/config.toml from the launch directory
python -c "import watchdog" 2>/dev/null || echo \
  "Tip: pip install watchdog. Without it, runOnSave can silently never fire (common on cloud-synced folders) and the server keeps serving old code." >&2
exec streamlit run app.py --server.port "${PORT:-8501}" --server.runOnSave true

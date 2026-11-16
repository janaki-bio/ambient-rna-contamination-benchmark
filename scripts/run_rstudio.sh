#!/usr/bin/env bash
# Start RStudio Server from the ambient-r image at http://localhost:8787.
# Usage: RSTUDIO_PASSWORD='choose-one' scripts/run_rstudio.sh
#   (or put RSTUDIO_PASSWORD=... in .env in the project root; git-ignored)
# Log in as user "rstudio". Stop with: docker stop ambient-rstudio
set -euo pipefail

IMAGE="${IMAGE:-ambient-r:0.4}"
NAME="ambient-rstudio"
PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# If RSTUDIO_PASSWORD isn't set, read it from .env in the project root.
# Only that one line is parsed (the file is not sourced), and the value is
# never printed. Accepts RSTUDIO_PASSWORD=..., optionally with "export" and
# single or double quotes.
ENV_FILE="$PROJECT_DIR/.env"
if [[ -z "${RSTUDIO_PASSWORD:-}" && -f "$ENV_FILE" ]]; then
  line="$(grep -E '^[[:space:]]*(export[[:space:]]+)?RSTUDIO_PASSWORD=' "$ENV_FILE" | tail -n 1 || true)"
  if [[ -n "$line" ]]; then
    value="${line#*=}"
    value="${value%$'\r'}"
    if [[ "$value" =~ ^\"(.*)\"$ || "$value" =~ ^\'(.*)\'$ ]]; then
      value="${BASH_REMATCH[1]}"
    fi
    RSTUDIO_PASSWORD="$value"
  fi
  unset line value
fi

if [[ -z "${RSTUDIO_PASSWORD:-}" ]]; then
  echo "Error: set RSTUDIO_PASSWORD, e.g. export RSTUDIO_PASSWORD='...'," >&2
  echo "or add RSTUDIO_PASSWORD=... to $ENV_FILE" >&2
  exit 1
fi

# USERID/GROUPID make files written in the container owned by you, not root.
# Port is bound to 127.0.0.1 so RStudio is not exposed on your network.
docker run -d --rm \
  --name "$NAME" \
  -p 127.0.0.1:8787:8787 \
  -e PASSWORD="$RSTUDIO_PASSWORD" \
  -e USERID="$(id -u)" \
  -e GROUPID="$(id -g)" \
  -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
  -v "$PROJECT_DIR":/home/rstudio/project \
  "$IMAGE"

echo "RStudio Server starting at http://localhost:8787 (user: rstudio)"
echo "Project is mounted at /home/rstudio/project"

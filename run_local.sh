#!/usr/bin/env bash
# One-command local launcher: sets up .venv, installs Python dependencies,
# builds the frontend bundle if missing, starts http://localhost:8000, and opens a browser.
set -euo pipefail
cd "$(dirname "$0")"

if ! command -v python3 >/dev/null 2>&1; then
  echo "Error: python3 is required (Python 3.10 or newer)." >&2
  exit 1
fi

if [ ! -d .venv ]; then
  echo "Creating Python virtual environment (.venv)..."
  python3 -m venv .venv
fi
# shellcheck disable=SC1091
source .venv/bin/activate

if [ ! -f .venv/.deps_ok ] || [ requirements.txt -nt .venv/.deps_ok ]; then
  echo "Installing Python dependencies from requirements.txt..."
  python -m pip install -r requirements.txt
  touch .venv/.deps_ok
fi

if [ ! -f frontend/dist/index.html ]; then
  if command -v npm >/dev/null 2>&1; then
    echo "Building frontend bundle (frontend/dist)..."
    (cd frontend && npm ci && npm run build)
  else
    echo "Warning: frontend/dist/index.html is missing and npm was not found." >&2
    echo "Install Node.js 20+ and run: cd frontend && npm ci && npm run build" >&2
  fi
fi

if ! command -v blastn >/dev/null 2>&1; then
  echo "Warning: blastn was not found on PATH. Alignment steps will fail until BLAST+ is installed (see README.md)." >&2
fi

if [ ! -f data/nanopore_pipeline.db ]; then
  echo "Note: data/nanopore_pipeline.db does not exist yet. Seed VFDB and CARD first with:" >&2
  echo "  python -m nanopore_pipeline.db.seed_references --reset" >&2
fi

URL="http://localhost:8000"
if command -v open >/dev/null 2>&1; then
  ( sleep 3; open -a "Google Chrome" "$URL" 2>/dev/null || open "$URL" ) &
elif command -v xdg-open >/dev/null 2>&1; then
  ( sleep 3; xdg-open "$URL" >/dev/null 2>&1 || true ) &
fi

echo "Starting Nanopore Sequence Analysis at $URL (Ctrl+C to stop)"
python main.py

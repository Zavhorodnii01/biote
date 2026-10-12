#!/usr/bin/env bash
# One-command local start: creates .venv on first run, installs dependencies,
# starts the API + built frontend on http://localhost:8000 and opens Chrome.
set -euo pipefail
cd "$(dirname "$0")"

if [ ! -d .venv ]; then
  echo "Creating virtualenv (.venv)..."
  python3 -m venv .venv
fi
source .venv/bin/activate

# Reinstall only when requirements.txt changed since the last successful install.
if [ ! -f .venv/.deps_ok ] || [ requirements.txt -nt .venv/.deps_ok ]; then
  echo "Installing dependencies..."
  pip install -r requirements.txt
  touch .venv/.deps_ok
fi

URL="http://localhost:8000"
( sleep 4; open -a "Google Chrome" "$URL" 2>/dev/null || open "$URL" ) &

echo "Starting server at $URL  (Ctrl+C to stop)"
python main.py

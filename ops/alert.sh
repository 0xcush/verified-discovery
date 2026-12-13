#!/bin/bash
# Append {ts, unit, result} to runs/alerts.jsonl. No network: the only box that can
# do something about a failed bio unit is the box it failed on.
# BIO_ALERTS_PATH redirects the file in tests so this never touches the live run state.
set -euo pipefail
unit="${1:-unknown}"
root="$(cd "$(dirname "$0")/.." && pwd)"
out="${BIO_ALERTS_PATH:-$root/runs/alerts.jsonl}"
mkdir -p "$(dirname "$out")"
ALERT_UNIT="$unit" ALERT_OUT="$out" python3 - <<'PY'
import json, os
from datetime import datetime, timezone
rec = {
    "ts": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "unit": os.environ["ALERT_UNIT"],
    "result": "failed",
}
with open(os.environ["ALERT_OUT"], "a") as f:
    f.write(json.dumps(rec) + "\n")
PY

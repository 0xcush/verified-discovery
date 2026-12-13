#!/usr/bin/env bash
# Deploy dashboard/site to Vercel (production). Requires a linked project in dashboard/site/.vercel.
set -euo pipefail
export PATH="$PATH:$HOME/.bun/bin:$HOME/.local/bin"
cd "$(dirname "$0")/../dashboard/site"
vercel deploy --prod --yes --scope 0disea 2>&1 | grep -E "Aliased|Error|error" | tail -3

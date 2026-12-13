"""Biotech data clients for autonomous research workers.

Every client caches responses on disk keyed by the full request, so re-running an analysis replays
identical inputs and replication is exact. See docs/BIOTECH_STRATEGY.md for what each source is good
for and the traps specific to it.
"""
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "data" / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

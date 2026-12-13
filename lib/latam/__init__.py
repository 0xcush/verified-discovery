"""Shared helpers for LATAM autonomous discovery workers."""
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "data" / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

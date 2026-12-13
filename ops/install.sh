#!/usr/bin/env bash
# Install the user-level systemd timers (no sudo). Run once: bash ops/install.sh
#
# Independent loops, deliberately separate so a slow one never blocks a cheap one:
#   bio-cycle   (20 min) scheduler tick: route -> bounded rescue -> plan -> detach research
#   bio-sweep   ( 5 min) verify -> replicate -> review -> revise; its own lock
#   bio-rescue  (15 min) re-run analyses killed at the wall clock; no model quota
#   bio-warm    (30 min) fill caches the pending backlog is about to need
#   bio-improve (60 min) evaluate -> learn -> capability -> selftest -> publish
# bio-cycle used to run that tail in the same oneshot. From 2026-10-16 22:21 UTC the
# oneshot was killed at TimeoutStartSec=4h on every start, so the tail never ran.
# bio-alert@.service is not a timer: every unit's OnFailure= instantiates it.
set -euo pipefail
mkdir -p ~/.config/systemd/user
cd "$(dirname "$0")"
cp bio-cycle.{service,timer} bio-sweep.{service,timer} bio-rescue.{service,timer} \
   bio-warm.{service,timer} bio-improve.{service,timer} 'bio-alert@.service' \
   ~/.config/systemd/user/
systemctl --user daemon-reload
for u in bio-cycle bio-sweep bio-rescue bio-warm bio-improve; do systemctl --user enable --now "$u.timer"; done
loginctl enable-linger "$(whoami)" 2>/dev/null || true
systemctl --user list-timers 'bio-*' --no-pager

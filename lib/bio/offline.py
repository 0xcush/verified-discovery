"""Strict offline replay: `BIO_OFFLINE=1` turns every cache miss into an error instead of a live call.

The cache already makes a re-run replay identical inputs, but only for requests that were made before.
A re-run that reaches a request nobody made yet goes to the network without saying so, and a replication
then measures something its original run never saw. With `BIO_OFFLINE=1` set, that request fails loudly
at the point where it would have gone out, so "this replayed from cache" becomes a property that a run
either has or visibly lacks.

It is also what lets the test suite run on a machine without access to the data APIs: a test that needs
the network stops at its first live request instead of retrying for minutes (see tests/run.py).

`OfflineCacheMiss` deliberately does not subclass RuntimeError. Several callers catch RuntimeError around
a single lookup and carry on without it, which is right for an outage and wrong here: a skipped lookup
in a replay would change the result quietly, which is the failure this mode exists to expose.
"""
import os

ENV = "BIO_OFFLINE"


class OfflineCacheMiss(Exception):
    """A live request was about to be made while BIO_OFFLINE is set."""


def offline() -> bool:
    return os.environ.get(ENV, "").strip().lower() in ("1", "true", "yes", "on")


def refuse_live(url: str) -> None:
    """Call immediately before the first live attempt of a request. Raises if offline mode is on."""
    if offline():
        raise OfflineCacheMiss(f"{ENV} is set and this request is not in the cache: {url}")

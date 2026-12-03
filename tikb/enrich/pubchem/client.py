"""Calls to PubChem with a pause and one retry (shared by all PubChem steps)."""

import logging
import socket
import time

PAUSE = 0.25  # seconds between requests, PubChem allows 5 requests per second

# pubchempy sets no timeout, so a silent connection would hang forever.
# After 30 s the request fails and call_with_retry tries once more.
socket.setdefaulttimeout(30)

log = logging.getLogger(__name__)


def call_with_retry(func, *args):
    """Call func(*args). PubChem sometimes answers with 502, so try once more after 1 s."""
    time.sleep(PAUSE)
    try:
        return func(*args)
    except Exception as error:
        log.warning("Error for %s: %s. Retrying after 1 second...", args, error)
        time.sleep(1)
        try:
            return func(*args)
        except Exception as error:
            log.error("Retry failed for %s: %s", args, error)
            return None

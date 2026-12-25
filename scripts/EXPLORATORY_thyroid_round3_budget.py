"""Cost arithmetic and supervisor for a single, newly allocated Round 3 worker.

No network client or rental entry point. The controller must supply verified provider
readings and time-bounded operations on its own new pod. An offline drill cannot
certify real provider behaviour, successful deletion or account balance.
"""
import math
import re
import time
from decimal import Decimal, ROUND_FLOOR, ROUND_UP

CAP = Decimal("2.25")
MAX_SECONDS = 3600
STARTUP_ESTIMATE = 47 * 60  # conservative complete deployment estimate, including setup
BATCH_SECONDS = 90          # historical maximum 85.79 s
COPY_SECONDS = 120
DELETE_SECONDS = 120
CENT = Decimal("0.01")


def require(test, message):
    if not test:
        raise ValueError(message)


def amount(value):
    """Only finite, nonnegative decimal strings. No exponents, currency marks or floats."""
    require(type(value) is str and re.fullmatch(r"[0-9]{1,9}(?:\.[0-9]{1,12})?", value),
            "Need an explicit nonnegative USD amount")
    return Decimal(value)


def window(all_in_hourly, prior_usd, prior_seconds, fixed_usd):
    """Price includes running storage and taxes. Count failed rentals and one-time fees too."""
    rate, previous, fixed = map(amount, (all_in_hourly, prior_usd, fixed_usd))
    require(0 < rate <= CAP, "Hourly price outside the reviewed range")
    require(type(prior_seconds) is int and 0 <= prior_seconds < MAX_SECONDS, "Prior time outside limit")
    left = CAP - previous - fixed
    require(left > 0, "No budget left")
    seconds = min(MAX_SECONDS - prior_seconds,
                  int((left*3600/rate).to_integral_value(rounding=ROUND_FLOOR)))
    require(seconds > COPY_SECONDS + DELETE_SECONDS, "Insufficient time to recover results and delete pod")
    return seconds


def quote(all_in_hourly, prior_usd, prior_seconds, fixed_usd, available_balance):
    """Calculate before allocation from a fresh, verified stock and account read."""
    seconds = window(all_in_hourly, prior_usd, prior_seconds, fixed_usd)
    rate, prior, fixed, credit = map(amount, (all_in_hourly, prior_usd, fixed_usd, available_balance))
    require(credit >= rate + fixed, "Insufficient deployment credit")
    require(seconds >= STARTUP_ESTIMATE + DELETE_SECONDS, "Insufficient time for the full planned run")
    def total(sec):
        return str((prior + fixed + rate*sec/3600).quantize(CENT, rounding=ROUND_UP))
    return dict(max_seconds=seconds, estimate_42min_usd=total(42*60),
                estimate_47min_usd=total(47*60), worst_usd=total(seconds),
                delete_by_second=seconds-DELETE_SECONDS,
                last_batch_by_second=seconds-DELETE_SECONDS-COPY_SECONDS-BATCH_SECONDS)


class Deadline:
    """Use absolute billing time plus a monotonic clock. A wall-clock rollback buys no extra time."""
    def __init__(self, start, seconds, wall=time.time, monotonic=time.monotonic):
        require(type(start) is int and start > 0 and type(seconds) is int and
                0 < seconds <= MAX_SECONDS, "Invalid billing window")
        self.wall, self.monotonic = wall, monotonic
        self.t0 = monotonic()
        self.epoch = wall()
        require(math.isfinite(self.epoch) and self.epoch >= start, "Billing start is in the future")
        self.end = start + seconds

    def left(self):
        return self.end - max(self.wall(), self.epoch + self.monotonic() - self.t0)

    def batch(self, remaining):
        require(type(remaining) is int and 1 <= remaining <= 20, "Invalid batch count")
        require(self.left() >= remaining*BATCH_SECONDS + COPY_SECONDS + DELETE_SECONDS,
                "Insufficient remaining time for generation, transfer and teardown")


def supervise(deadline, pod_id, expected_name, inspect, transfer_state, remove, sleep=time.sleep):
    """Run separately from the worker, starting as soon as allocation returns.

    The caller supplies the immutable ID and unique name from the new allocation,
    never a name search. inspect(id, timeout) must return its record or None only
    on confirmed absence. remove(id, timeout) must target just that ID. Use a
    local, nonblocking transfer_state() from the independent result collector.
    Keep checking removal through transient provider errors. Never infer deletion
    from a network failure, a stopped instance or a successful DELETE request.
    """
    require(pod_id and expected_name and expected_name.startswith("thyroid-r3-"),
            "Missing dedicated rental identity")
    def timeout():
        left = deadline.left()
        if left <= 0:
            raise TimeoutError("Deletion unconfirmed by deadline. Immediate account check required.")
        return min(8, left)

    def present():
        record = inspect(pod_id, timeout())
        if record is None:
            return False
        require(record["id"] == pod_id and record["name"] == expected_name, "Pod ownership mismatch")
        return True

    # No action against an unverified resource. The caller must retain the creation receipt.
    while True:
        try:
            require(present(), "Pod missing at initial ownership check")
            break
        except OSError:
            sleep(min(2, timeout()))
    try:
        while deadline.left() > DELETE_SECONDS:
            state = transfer_state()
            require(state in {"running", "retrieved", "failed"}, "Unknown collection state")
            if state != "running":
                return state
            sleep(min(1, max(0, deadline.left() - DELETE_SECONDS)))
        return "deadline"
    finally:
        # Release even if transfer_state failed or the worker stayed unresponsive.
        while True:
            timeout()
            try:
                if not present():
                    break
                remove(pod_id, timeout())
                if not present():
                    break
            except OSError:
                pass
            sleep(min(2, timeout()))

"""Clean-room deterministic statistical auditing toolkit."""

ENGINE_VERSION = "3.0.0-sampl-audit-kit"
RNG_SEED = 42
MAX_RESULT_BYTES = 18500
MAX_BRIEF_BYTES = 4500
MAX_OVERLAY_BYTES = 2500
MAX_STDOUT_BYTES = 2048

TERMINAL_BAD_STATUSES = frozenset(
    {"", "input_error", "intake_ready", "skeleton", "error", "failed", "partial_error", "pending"}
)

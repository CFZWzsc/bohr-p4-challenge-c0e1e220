"""Clean-room deterministic statistical auditing toolkit."""

ENGINE_VERSION = "4.5.0-sampl-audit-kit-d0007"
RNG_SEED = 42
MAX_RESULT_BYTES = 18500
MAX_RESULT_HARD_BYTES = 20500
MIN_RESULT_BYTES = 100
MAX_BRIEF_BYTES = 4500
MAX_CHUNK_BYTES = 5800
MAX_SYNTHESIS_JSON_BYTES = 10500
MAX_SYNTHESIS_MD_BYTES = 10500
MAX_OVERLAY_BYTES = 10500
MAX_STDOUT_BYTES = 2048
WORK_PREFIX = "sampl_kit"

TERMINAL_BAD_STATUSES = frozenset(
    {"", "input_error", "skeleton", "error", "failed", "pending"}
)

# -*- coding: utf-8 -*-
"""Clean-room statistical profiling, SAMPL 5-tuple inference, and prose-table auditing workbench."""
from __future__ import annotations

__all__ = [
    "WORKBENCH_VERSION",
    "DEFAULT_SEED",
    "RESULT_BYTE_LIMIT",
    "STDOUT_BYTE_LIMIT",
]

WORKBENCH_VERSION = "1.0.0-stat-sampl-workbench"
DEFAULT_SEED = 42
RESULT_BYTE_LIMIT = 20500
STDOUT_BYTE_LIMIT = 2048

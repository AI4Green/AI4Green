"""
Writes a reaction's method, workup and purification as experimental procedure text
for publications and reports. The text is generated from the machine-readable
records, so it is never stored or edited directly.
"""

from .method import method_text
from .workup import workup_text

__all__ = ["method_text", "workup_text"]

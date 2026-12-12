"""Deterministic, dependency-free pseudorandom number generation.

The project deliberately avoids :mod:`random` for allocation sequences. Instead
it implements SplitMix64, a small fixed-width integer generator whose output is
fully specified by 64-bit integer arithmetic. That makes sequences identical on
every platform, Python build and libm, which is a hard requirement for an
auditable randomization list.
"""

from __future__ import annotations

from typing import Sequence, TypeVar

MASK64 = (1 << 64) - 1
_GOLDEN_GAMMA = 0x9E3779B97F4A7C15
_MIX1 = 0xBF58476D1CE4E5B9
_MIX2 = 0x94D049BB133111EB
_FNV_OFFSET = 0xCBF29CE484222325
_FNV_PRIME = 0x100000001B3

T = TypeVar("T")


class SplitMix64:
    """SplitMix64 generator (Steele, Lea & Flood, 2014).

    >>> SplitMix64(0).next_u64()
    14748894624835878191
    """

    __slots__ = ("_state",)

    def __init__(self, seed: int) -> None:
        if not isinstance(seed, int):
            raise TypeError("seed must be an integer")
        self._state = seed & MASK64

    def next_u64(self) -> int:
        """Return the next 64-bit unsigned integer."""
        self._state = (self._state + _GOLDEN_GAMMA) & MASK64
        z = self._state
        z = ((z ^ (z >> 30)) * _MIX1) & MASK64
        z = ((z ^ (z >> 27)) * _MIX2) & MASK64
        return (z ^ (z >> 31)) & MASK64

    def randbelow(self, n: int) -> int:
        """Uniform integer in ``[0, n)`` using rejection sampling (no modulo bias)."""
        if n <= 0:
            raise ValueError("n must be a positive integer")
        limit = (1 << 64) - ((1 << 64) % n)
        while True:
            value = self.next_u64()
            if value < limit:
                return value % n

    def random(self) -> float:
        """Uniform float in ``[0, 1)`` built from the top 53 bits."""
        return (self.next_u64() >> 11) * (1.0 / (1 << 53))

    def choice(self, seq: Sequence[T]) -> T:
        """Uniformly pick one element of a non-empty sequence."""
        if not seq:
            raise ValueError("cannot choose from an empty sequence")
        return seq[self.randbelow(len(seq))]

    def shuffle(self, items: list[T]) -> None:
        """Unbiased in-place Fisher-Yates shuffle."""
        for i in range(len(items) - 1, 0, -1):
            j = self.randbelow(i + 1)
            items[i], items[j] = items[j], items[i]


def derive_seed(seed: int, *labels: object) -> int:
    """Derive an independent sub-stream seed from a base seed and labels.

    Labels are joined with ``\\x1f`` and hashed with FNV-1a 64; the result is
    mixed once with SplitMix64. The function is stable across platforms and
    Python versions because it uses only integer arithmetic.
    """
    payload = "\x1f".join(str(label) for label in labels).encode("utf-8")
    h = _FNV_OFFSET
    for byte in payload:
        h ^= byte
        h = (h * _FNV_PRIME) & MASK64
    return SplitMix64((seed & MASK64) ^ h).next_u64()

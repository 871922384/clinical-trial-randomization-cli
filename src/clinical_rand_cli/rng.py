"""A tiny, platform-independent deterministic random bit generator.

``Sha256DRBG`` is a SHA-256 counter-mode generator.  Its output depends only on
the seed string, an optional personalization string, and the sequence of calls,
so the same schedule is produced on every operating system and CPython build.
It is a reproducibility device for allocation schedules, not a cryptographic
service for protecting secrets.
"""

from __future__ import annotations

import hashlib
from typing import Sequence, TypeVar

T = TypeVar("T")

_DOMAIN = b"clinical-rand-drbg-v1\x00"
_SEED_DOMAIN = b"clinical-rand-seed-v1\x00"


def seed_bytes(seed: str | int | bytes) -> bytes:
    """Canonical byte representation of a user-supplied seed."""
    if isinstance(seed, bytes):
        return seed
    if isinstance(seed, int):
        return str(int(seed)).encode("utf-8")
    return str(seed).encode("utf-8")


def seed_commitment(seed: str | int | bytes) -> str:
    """One-way SHA-256 commitment to a seed, safe to publish in a receipt."""
    return hashlib.sha256(_SEED_DOMAIN + seed_bytes(seed)).hexdigest()


class Sha256DRBG:
    """Deterministic generator built from SHA-256 in counter mode."""

    def __init__(self, seed: str | int | bytes, personalization: str = "") -> None:
        material = (
            _DOMAIN
            + seed_bytes(seed)
            + b"\x00"
            + personalization.encode("utf-8")
        )
        self._key = hashlib.sha256(material).digest()
        self._counter = 0
        self._block = b""
        self._offset = 32

    def _refill(self) -> None:
        payload = self._key + self._counter.to_bytes(8, "big")
        self._block = hashlib.sha256(payload).digest()
        self._counter += 1
        self._offset = 0

    def next_u64(self) -> int:
        """Return the next 64 uniformly distributed bits as an integer."""
        if self._offset + 8 > 32:
            self._refill()
        value = int.from_bytes(self._block[self._offset : self._offset + 8], "big")
        self._offset += 8
        return value

    def randbelow(self, n: int) -> int:
        """Return an integer in ``[0, n)`` with rejection sampling (no modulo bias)."""
        if n <= 0:
            raise ValueError("n must be a positive integer")
        if n == 1:
            return 0
        bits = (n - 1).bit_length()
        while True:
            candidate = self.next_u64() >> (64 - bits)
            if candidate < n:
                return candidate

    def shuffle(self, items: list[T]) -> None:
        """In-place Fisher-Yates shuffle."""
        for index in range(len(items) - 1, 0, -1):
            other = self.randbelow(index + 1)
            items[index], items[other] = items[other], items[index]

    def choice(self, items: Sequence[T]) -> T:
        if not items:
            raise ValueError("cannot choose from an empty sequence")
        return items[self.randbelow(len(items))]

    def weighted_choice(self, weights: Sequence[int]) -> int:
        """Return an index proportional to integer weights."""
        if not weights:
            raise ValueError("weights must not be empty")
        if any(weight <= 0 for weight in weights):
            raise ValueError("weights must be positive integers")
        total = sum(weights)
        draw = self.randbelow(total)
        cumulative = 0
        for index, weight in enumerate(weights):
            cumulative += weight
            if draw < cumulative:
                return index
        raise AssertionError("weighted choice fell through")

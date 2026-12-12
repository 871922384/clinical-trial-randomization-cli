#!/usr/bin/env python3
"""Regenerate the synthetic demonstration datasets deterministically.

All identifiers use the ``SYN-`` prefix. No real participant data is used.
"""

from __future__ import annotations

import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from clinical_rand_cli.rng import Sha256DRBG  # noqa: E402


def tenths(drbg: Sha256DRBG, low: float, high: float) -> float:
    steps = int(round((high - low) * 10))
    return low + drbg.randbelow(steps + 1) / 10.0


def write_csv(path: str, columns: list[str], rows: list[dict[str, str]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def baseline() -> None:
    drbg = Sha256DRBG("clinical-rand-synthetic-baseline-v1", "baseline")
    rows: list[dict[str, str]] = []
    arm_effects = {"A": (-2.0, 1.5), "B": (0.0, 0.0), "C": (2.0, -1.5)}
    stage_probabilities = {
        "A": (0.20, 0.38, 0.42),
        "B": (0.33, 0.34, 0.33),
        "C": (0.46, 0.34, 0.20),
    }
    smoker_probabilities = {"A": 0.32, "B": 0.26, "C": 0.20}
    sex_probabilities = {"A": 0.62, "B": 0.50, "C": 0.38}
    for index in range(1, 181):
        if index <= 60:
            arm = "A"
        elif index <= 120:
            arm = "B"
        else:
            arm = "C"
        age = round(52.0 + tenths(drbg, -12.0, 12.0) + arm_effects[arm][0], 1)
        bmi = round(27.0 + tenths(drbg, -4.5, 4.5) + arm_effects[arm][1], 1)
        sbp = round(128.0 + tenths(drbg, -14.0, 14.0), 1)
        sex = "M" if drbg.randbelow(1000) < int(sex_probabilities[arm] * 1000) else "F"
        draw = drbg.randbelow(1000) / 1000.0
        cumulative = 0.0
        stage = "I"
        for level, probability in zip(("I", "II", "III"), stage_probabilities[arm]):
            cumulative += probability
            if draw < cumulative:
                stage = level
                break
        smoker = (
            "Y"
            if drbg.randbelow(1000) < int(smoker_probabilities[arm] * 1000)
            else "N"
        )
        site = ("S1", "S2", "S3")[(index - 1) % 3]
        age_group = "under65" if age < 65 else "65plus"
        rows.append(
            {
                "participant_id": f"SYN-{index:04d}",
                "arm": arm,
                "site": site,
                "sex": sex,
                "age_grp": age_group,
                "stage": stage,
                "smoker": smoker,
                "age": f"{age:.1f}",
                "bmi": f"{bmi:.1f}",
                "sbp": f"{sbp:.1f}",
            }
        )
    write_csv(
        os.path.join(ROOT, "examples", "synthetic_baseline.csv"),
        [
            "participant_id",
            "arm",
            "site",
            "sex",
            "age_grp",
            "stage",
            "smoker",
            "age",
            "bmi",
            "sbp",
        ],
        rows,
    )


def enrollment() -> None:
    drbg = Sha256DRBG("clinical-rand-synthetic-enrollment-v1", "enrollment")
    rows: list[dict[str, str]] = []
    for index in range(1, 121):
        site = ("S1", "S2", "S3")[(index - 1) % 3]
        sex = "M" if drbg.randbelow(2) == 0 else "F"
        age_group = "under65" if drbg.randbelow(2) == 0 else "65plus"
        draw = drbg.randbelow(100) / 100.0
        if draw < 0.34:
            stage = "I"
        elif draw < 0.68:
            stage = "II"
        else:
            stage = "III"
        rows.append(
            {
                "participant_id": f"SYN-E{index:04d}",
                "site": site,
                "sex": sex,
                "age_grp": age_group,
                "stage": stage,
            }
        )
    write_csv(
        os.path.join(ROOT, "examples", "synthetic_enrollment.csv"),
        ["participant_id", "site", "sex", "age_grp", "stage"],
        rows,
    )


if __name__ == "__main__":
    os.makedirs(os.path.join(ROOT, "examples"), exist_ok=True)
    baseline()
    enrollment()
    print("wrote examples/synthetic_baseline.csv and examples/synthetic_enrollment.csv")

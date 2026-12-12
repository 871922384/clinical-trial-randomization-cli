"""CONSORT-style randomization methods scaffold built from an audit receipt."""

from __future__ import annotations

from .errors import ClinicalRandError

ENGINE_LABELS = {
    "permuted-block": "stratified permuted-block randomization",
    "simple": "complete (simple) randomization",
    "minimization": "Pocock-Simon covariate-adaptive minimization",
}


def _arms_sentence(parameters: dict) -> tuple[str, str]:
    arms = parameters.get("arms", [])
    names = [item["name"] for item in arms]
    if len(names) == 2:
        arm_text = f"{names[0]} or {names[1]}"
    else:
        arm_text = ", ".join(names[:-1]) + f", or {names[-1]}"
    weights = [int(item["weight"]) for item in arms]
    if len(set(weights)) == 1:
        ratio = "1:1" if len(weights) == 2 else ":".join(["1"] * len(weights))
    else:
        ratio = ":".join(str(weight) for weight in weights)
    return arm_text, ratio


def _sequence_sentence(receipt: dict) -> str:
    engine = receipt["engine"]
    parameters = receipt["parameters"]
    if engine == "permuted-block":
        sizes = [int(size) for size in parameters["block_sizes"]]
        if len(sizes) == 1:
            block_text = f"permuted blocks of size {sizes[0]}"
        else:
            block_text = (
                "permuted blocks with randomly varying sizes of "
                + ", ".join(str(size) for size in sizes[:-1])
                + f" and {sizes[-1]}"
            )
        sentence = f"The sequence used {block_text}"
        strata = parameters.get("strata", [])
        if strata:
            described = "; ".join(
                f"{item['name']} ({', '.join(item['levels'])})" for item in strata
            )
            sentence += f", stratified by {described}"
            sentence += f", with {parameters['n_per_stratum']} allocations per stratum"
        sentence += "."
        return sentence
    if engine == "simple":
        return (
            f"The sequence comprised {parameters['n']} independent allocations drawn "
            "with the fixed arm probabilities above."
        )
    if engine == "minimization":
        factors = parameters.get("factors", [])
        metric = parameters.get("metric", "range")
        p_bias = float(parameters.get("p_bias", 0.75))
        factor_text = ", ".join(factors[:-1]) + f" and {factors[-1]}" if len(factors) > 1 else factors[0]
        return (
            f"Each participant was allocated sequentially to minimize the {metric} "
            f"of imbalance across the prognostic factors {factor_text}, using a "
            f"biased-coin probability of {p_bias:g}."
        )
    raise ClinicalRandError(f"unsupported engine in receipt: {engine!r}")


def consort_summary(receipt: dict, *, title: str = "Randomization and allocation concealment") -> dict:
    """Build a methods paragraph scaffold and its structured fields."""
    if not isinstance(receipt, dict) or "schema" not in receipt:
        raise ClinicalRandError("consort-summary requires an audit receipt")
    engine = receipt.get("engine")
    if engine not in ENGINE_LABELS:
        raise ClinicalRandError(f"unsupported receipt engine: {engine!r}")
    parameters = receipt["parameters"]
    arm_text, ratio = _arms_sentence(parameters)
    total = receipt.get("allocations", {}).get("total", parameters.get("n"))
    sequence_sentence = _sequence_sentence(receipt)
    commitment = receipt.get("seed_commitment_sha256", "")
    schedule_digest = receipt.get("artifact", {}).get("sha256", "")

    paragraph = (
        f"Using {ENGINE_LABELS[engine]}, eligible participants were randomly "
        f"assigned to {arm_text} in a {ratio} "
        f"allocation ratio (n = {total}). {sequence_sentence} The allocation "
        "sequence was generated with clinical-rand 1.0.0 using a SHA-256 "
        f"counter-mode deterministic random bit generator (seed commitment "
        f"SHA-256 {commitment}). Allocation concealment used [sequentially "
        "numbered, opaque, sealed envelopes / a central web-based randomization "
        "service]; [state who generated the sequence, who had access to it, and "
        "how assignments were released]. Randomization was performed by [role] "
        "after eligibility was confirmed and informed consent was obtained. The "
        "sequence and its cryptographic audit receipt were archived at [location] "
        "before enrolment began."
    )
    fields = {
        "design": ENGINE_LABELS[engine],
        "arms": [item["name"] for item in parameters.get("arms", [])],
        "allocation_ratio": ratio,
        "total_allocations": total,
        "sequence_generation": sequence_sentence,
        "seed_commitment_sha256": commitment,
        "schedule_sha256": schedule_digest,
        "engine": engine,
        "tool_version": receipt.get("tool", {}).get("version"),
    }
    return {
        "schema": "clinical-rand-consort/1",
        "title": title,
        "engine": engine,
        "paragraph": paragraph,
        "fields": fields,
        "consort_items": [
            "Item 8a: method used to generate the random allocation sequence",
            "Item 8b: type of randomization and details of any restriction",
            "Item 9: mechanism used to implement the allocation sequence and conceal assignment",
            "Item 10: who generated the sequence, who enrolled participants, and who assigned them",
        ],
        "notes": [
            "synthetic_demo_only",
            "replace every bracketed placeholder before use in a protocol",
            "this scaffold documents a statistical method; it is not clinical advice",
            "the seed commitment proves integrity only when the original seed is escrowed separately",
        ],
    }


def render_markdown(summary: dict) -> str:
    lines = [f"# {summary['title']}", "", summary["paragraph"], ""]
    lines.extend(["## Audit anchor", ""])
    lines.append(f"- Engine: `{summary['fields']['engine']}`")
    lines.append(f"- Allocation ratio: `{summary['fields']['allocation_ratio']}`")
    lines.append(f"- Total allocations: {summary['fields']['total_allocations']}")
    lines.append(
        f"- Seed commitment (SHA-256): `{summary['fields']['seed_commitment_sha256']}`"
    )
    lines.append(f"- Schedule (SHA-256): `{summary['fields']['schedule_sha256']}`")
    lines.extend(["", "## CONSORT 2010 mapping", ""])
    for item in summary["consort_items"]:
        lines.append(f"- {item}")
    lines.extend(["", "## Notes", ""])
    for note in summary["notes"]:
        lines.append(f"- {note}")
    return "\n".join(lines) + "\n"

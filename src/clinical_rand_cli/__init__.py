"""Zero-dependency clinical trial randomization, audit and balance toolkit."""

from __future__ import annotations

from .audit import (
    build_receipt,
    csv_text,
    load_receipt,
    sha256_file,
    sha256_text,
    verify_receipt,
    write_receipt,
)
from .balance import balance_check
from .consort import consort_summary, render_markdown
from .engines import (
    GenerationResult,
    default_block_sizes,
    generate_permuted_block,
    generate_simple,
)
from .errors import ClinicalRandError
from .minimization import (
    candidate_score,
    imbalance_score,
    run_minimization,
)
from .rng import Sha256DRBG, seed_commitment
from .stats import (
    binomial_exact_two_sided,
    chi2_gof,
    chi2_independence,
    chi2_sf,
    smd_binary,
    smd_continuous,
)
from .svg import love_plot, write_love_plot

__version__ = "1.0.0"

ENGINES = {
    "permuted-block": {
        "description": "Stratified permuted-block randomization with fixed or randomly varying block sizes",
        "parameters": [
            "--arms / --ratio",
            "--n",
            "--block-sizes",
            "--strata",
            "--seed",
        ],
        "reference": "CONSORT 2010 item 8a; Schulz & Grimes 2002",
    },
    "simple": {
        "description": "Complete randomization with arbitrary k-arm allocation probabilities",
        "parameters": ["--arms / --ratio", "--n", "--seed"],
        "reference": "Complete randomization; Pearson chi-square goodness of fit",
    },
    "minimization": {
        "description": "Pocock-Simon covariate-adaptive minimization with a biased coin",
        "parameters": [
            "--input",
            "--factors",
            "--arms",
            "--metric range|variance",
            "--p-bias",
            "--seed",
        ],
        "reference": "Pocock & Simon 1975, Biometrics 31:103-115",
    },
    "balance-check": {
        "description": "Austin (2009) standardized mean differences plus a Love plot",
        "parameters": [
            "--input",
            "--arm-col",
            "--continuous",
            "--categorical",
            "--threshold",
            "--svg",
        ],
        "reference": "Austin 2009, Stat Med 28:3083-3107",
    },
    "verify-receipt": {
        "description": "Tamper-evident verification of a schedule CSV against its SHA-256 receipt",
        "parameters": ["--schedule", "--receipt", "--seed", "--input"],
        "reference": "SHA-256 artifact commitment",
    },
    "consort-summary": {
        "description": "CONSORT 2010 randomization and allocation concealment methods scaffold",
        "parameters": ["--receipt", "--format md|json"],
        "reference": "CONSORT 2010 items 8a, 8b, 9 and 10",
    },
}

__all__ = [
    "ClinicalRandError",
    "ENGINES",
    "GenerationResult",
    "Sha256DRBG",
    "__version__",
    "balance_check",
    "binomial_exact_two_sided",
    "build_receipt",
    "candidate_score",
    "chi2_gof",
    "chi2_independence",
    "chi2_sf",
    "consort_summary",
    "csv_text",
    "default_block_sizes",
    "generate_permuted_block",
    "generate_simple",
    "imbalance_score",
    "load_receipt",
    "love_plot",
    "render_markdown",
    "run_minimization",
    "seed_commitment",
    "sha256_file",
    "sha256_text",
    "smd_binary",
    "smd_continuous",
    "verify_receipt",
    "write_love_plot",
    "write_receipt",
]

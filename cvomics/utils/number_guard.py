"""
cvomics.utils.number_guard — every quoted number traces to a results file.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

A manuscript's numerics section claims its numbers were read from that suite's
``results/*.json``. The claim is only worth making if it is enforced: quoted
values drift silently when a suite is rerun after a fix, and a stale number is
indistinguishable from a fresh one by eye.

This module parses every numeric literal out of the guarded section of a
manuscript and requires each to round-trip to a value in the results JSON **at
the precision written**. Rounding is part of the claim: where the source says
``0.48046875``, the literal ``0.480`` is correct and ``0.481`` is a defect.

Failures print the nearest candidates, so the fix is a substitution rather than
a search.

Usage from a suite's ``check_numbers.py``::

    from cvomics.utils.number_guard import GuardConfig, run_guard

    raise SystemExit(run_guard(GuardConfig(
        results_dir=..., tex=..., start=r"\\section{Numerical results",
        end=r"\\section{Discussion}", whitelist={17.0, 5.0, ...},
    )))
"""

from __future__ import annotations

import glob
import json
import math
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

__all__ = ["GuardConfig", "GuardResult", "check_numbers", "run_guard"]

#: LaTeX scientific notation, folded to a plain float before anything else so
#: that ``$4.8\times10^{-8}$`` reads as one literal rather than as 4.8 and -8.
_SCI = re.compile(r"(-?\d+\.?\d*)\s*\\times\s*10\^\{?(-?\d+)\}?")

#: A bare power of ten, ``10^{-12}``, with no mantissa. Without this the
#: exponent leaks out as its own literal and the guard reports a spurious -12.
_POW10 = re.compile(r"(?<![.\d])10\^\{?(-?\d+)\}?")

#: LaTeX thousands separators: ``12{,}600`` and ``12\,600`` are ONE number.
#: Left unhandled they split into 12 and 600, and the guard then hunts for a
#: value of 600 that was never claimed.
_THOUSANDS = re.compile(r"(?<=\d)(?:\{,\}|\\[,;:!]|~)(?=\d{3}(?!\d))")

#: LaTeX constructs whose digits are not measurements.
_STRIP = [
    (re.compile(r"\\(label|ref|eqref|cite|includegraphics|Tlab)\s*\[[^\]]*\]\{[^}]*\}"), " "),
    (re.compile(r"\\(label|ref|eqref|cite|includegraphics|Tlab)\{[^}]*\}"), " "),
    (re.compile(r"\\begin\{[^}]*\}|\\end\{[^}]*\}"), " "),
    (re.compile(r"%.*"), " "),
    (re.compile(r"\\[A-Za-z]+"), " "),
    (re.compile(r"width=[0-9.]+"), " "),
]

#: A leading minus is a sign only when it is not a hyphen inside a word:
#: "arm-3" is not the number minus three.
_LITERAL = re.compile(
    r"(?<![A-Za-z0-9])(-?\d+\.\d+(?:e[-+]?\d+)?|-?\d+e[-+]?\d+|-?\d+)")


@dataclass
class GuardConfig:
    """What to guard, and where the numbers should be found.

    results_dir : directory of ``*.json`` result files
    tex         : the manuscript source
    start, end  : literal markers bounding the guarded section
    whitelist   : values that are not measurements — structural counts, class
                  labels, model dimensions. Keep it short and explicit; an
                  over-broad whitelist silently disables the guard.
    """

    results_dir: Path | str
    tex: Path | str
    start: str
    end: str
    whitelist: set[float] = field(default_factory=set)


@dataclass
class GuardResult:
    n_checked: int
    n_values: int
    n_files: int
    unmatched: list[tuple[str, list[tuple[str, float]]]]

    @property
    def ok(self) -> bool:
        return not self.unmatched


def _flatten(o: Any, p: str = "") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(o, dict):
        for k, v in o.items():
            out.update(_flatten(v, f"{p}.{k}" if p else k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            out.update(_flatten(v, f"{p}[{i}]"))
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        out[p] = float(o)
    return out


def _load_values(results_dir: Path | str) -> dict[str, float]:
    vals: dict[str, float] = {}
    for f in sorted(glob.glob(os.path.join(str(results_dir), "*.json"))):
        stem = os.path.basename(f)[:-5]
        with open(f) as fh:
            for k, v in _flatten(json.load(fh)).items():
                vals[f"{stem}.{k}"] = v
    return vals


def _sig_of(lit_str: str) -> int:
    """Significant figures the literal was written to."""
    m = re.search(r"(-?\d+\.?\d*)", lit_str.replace("\\times10^", "e"))
    if not m:
        return 3
    digits = m.group(1).replace("-", "").replace(".", "")
    stripped = digits.lstrip("0")
    return len(stripped) if stripped else 1


def _rnd(x: float, sig: int) -> float:
    if x == 0:
        return 0.0
    d = sig - int(math.floor(math.log10(abs(x)))) - 1
    return round(x, d)


def _matches(lit: float, val: float, sig: int) -> bool:
    if val == 0:
        return abs(lit) < 1e-30
    return _rnd(val, sig) == _rnd(lit, sig)


def _section(text: str, start: str, end: str) -> str:
    i = text.find(start)
    if i < 0:
        raise ValueError(f"guard: section marker {start!r} not found")
    j = text.find(end, i)
    return text[i:j if j > 0 else len(text)]


def check_numbers(cfg: GuardConfig) -> GuardResult:
    """Run the guard and return the result without printing or exiting."""
    vals = _load_values(cfg.results_dir)
    if not vals:
        raise FileNotFoundError(
            f"guard: no results JSON in {cfg.results_dir} — run the experiments first"
        )
    with open(cfg.tex) as fh:
        sec = _section(fh.read(), cfg.start, cfg.end)

    # Order matters: join thousands groups before any digit-bearing construct is
    # stripped, fold mantissa-and-exponent before bare powers of ten, and only
    # then remove the LaTeX whose digits are not measurements.
    clean = _THOUSANDS.sub("", sec)
    clean = _SCI.sub(lambda m: f"{m.group(1)}e{m.group(2)}", clean)
    clean = _POW10.sub(lambda m: f"1e{m.group(1)}", clean)
    for pat, rep in _STRIP:
        clean = pat.sub(rep, clean)

    unmatched: list[tuple[str, list[tuple[str, float]]]] = []
    n_checked = 0
    for m in _LITERAL.finditer(clean):
        lit_str = m.group(0)
        try:
            lit = float(lit_str)
        except ValueError:
            continue
        if lit in cfg.whitelist:
            continue
        n_checked += 1
        sig = _sig_of(lit_str)
        if not any(_matches(lit, v, sig) for v in vals.values()):
            near = sorted(vals.items(), key=lambda kv: abs(kv[1] - lit))[:3]
            unmatched.append((lit_str, near))

    n_files = len(glob.glob(os.path.join(str(cfg.results_dir), "*.json")))
    return GuardResult(n_checked, len(vals), n_files, unmatched)


def run_guard(cfg: GuardConfig) -> int:
    """Run the guard, report, and return a process exit code."""
    try:
        res = check_numbers(cfg)
    except (FileNotFoundError, ValueError) as e:
        print(str(e))
        return 1

    print(f"guard: {res.n_checked} literals checked against {res.n_values} "
          f"JSON values from {res.n_files} files")
    if res.ok:
        print("guard: every numeric literal in the numerics section traces to a "
              "results file at the precision written")
        return 0
    for lit_str, near in res.unmatched:
        print(f"  UNMATCHED {lit_str}")
        for k, v in near:
            print(f"      nearest: {k} = {v!r}")
    print(f"guard: {len(res.unmatched)} unmatched literal(s)")
    return 1

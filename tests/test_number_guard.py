"""
test_number_guard.py — the guard that keeps manuscript numbers honest.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

Two of these tests encode defects the guard actually had. A LaTeX thousands
separator split 12{,}600 into 12 and 600, and a bare 10^{-12} leaked its
exponent as a spurious literal; both produced confident failures against
numbers no one had ever claimed.
"""
import json

import pytest

from cvomics.utils.number_guard import GuardConfig, check_numbers


def _write(tmp_path, tex_body: str, values: dict):
    res = tmp_path / "results"
    res.mkdir(parents=True)
    (res / "summary.json").write_text(json.dumps(values))
    tex = tmp_path / "m.tex"
    tex.write_text("\\section{Numerics}\n" + tex_body + "\n\\section{Discussion}\n")
    return GuardConfig(results_dir=res, tex=tex,
                       start=r"\section{Numerics}", end=r"\section{Discussion}")


def test_matching_literal_passes(tmp_path):
    cfg = _write(tmp_path, "The coefficient is $0.5063$.", {"coef": 0.50627})
    assert check_numbers(cfg).ok


def test_rounding_is_part_of_the_claim(tmp_path):
    """0.480 is correct where the source says 0.48046875; 0.481 is a defect."""
    ok = _write(tmp_path / "ok", "value $0.480$", {"v": 0.48046875})
    assert check_numbers(ok).ok

    bad = _write(tmp_path / "bad", "value $0.481$", {"v": 0.48046875})
    assert not check_numbers(bad).ok


def test_drifted_number_is_caught(tmp_path):
    cfg = _write(tmp_path, "The coefficient is $0.9999$.", {"coef": 0.50627})
    res = check_numbers(cfg)
    assert not res.ok
    assert res.unmatched[0][0] == "0.9999"
    # the failure must name candidates, so the fix is a substitution
    assert res.unmatched[0][1]


def test_thousands_separator_is_one_number(tmp_path):
    """12{,}600 is one literal. Split, it invents a claim of 600."""
    cfg = _write(tmp_path, "there are $12{,}600$ rows", {"rows": 12600})
    assert check_numbers(cfg).ok


def test_backslash_thousands_separator(tmp_path):
    cfg = _write(tmp_path, "there are $12\\,600$ rows", {"rows": 12600})
    assert check_numbers(cfg).ok


def test_bare_power_of_ten_does_not_leak_its_exponent(tmp_path):
    """10^{-12} is a threshold, not a claim that -12 appears in the results."""
    cfg = _write(tmp_path, "a defect below $10^{-12}$", {"tol": 1e-12})
    assert check_numbers(cfg).ok


def test_scientific_notation_is_one_literal(tmp_path):
    cfg = _write(tmp_path, "cross-talk $5.2\\times10^{-4}$", {"x": 5.194e-4})
    assert check_numbers(cfg).ok


def test_whitelist_exempts_structural_counts(tmp_path):
    cfg = _write(tmp_path, "the $17$ modules", {"unrelated": 1.0})
    cfg.whitelist = {17.0}
    assert check_numbers(cfg).ok


def test_missing_results_is_an_error_not_a_pass(tmp_path):
    """An empty results directory must fail; silence would look like success."""
    tex = tmp_path / "m.tex"
    tex.write_text("\\section{Numerics}\n$1.234$\n\\section{Discussion}\n")
    empty = tmp_path / "empty"
    empty.mkdir()
    cfg = GuardConfig(results_dir=empty, tex=tex,
                      start=r"\section{Numerics}", end=r"\section{Discussion}")
    with pytest.raises(FileNotFoundError):
        check_numbers(cfg)


def test_missing_section_marker_is_an_error(tmp_path):
    cfg = _write(tmp_path, "$1.0$", {"v": 1.0})
    cfg.start = r"\section{Nonexistent}"
    with pytest.raises(ValueError, match="not found"):
        check_numbers(cfg)


def test_only_the_guarded_section_is_checked(tmp_path):
    """A number in the discussion is not the guard's business."""
    res = tmp_path / "results"
    res.mkdir()
    (res / "s.json").write_text(json.dumps({"v": 1.5}))
    tex = tmp_path / "m.tex"
    tex.write_text("\\section{Numerics}\n$1.5$\n\\section{Discussion}\n$99.9$\n")
    cfg = GuardConfig(results_dir=res, tex=tex,
                      start=r"\section{Numerics}", end=r"\section{Discussion}")
    assert check_numbers(cfg).ok

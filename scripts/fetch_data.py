#!/usr/bin/env python3
"""
fetch_data.py — rebuild the shared raw-data cache from primary sources.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

    python scripts/fetch_data.py --check      report what is missing, fetch nothing
    python scripts/fetch_data.py              fetch whatever is missing
    python scripts/fetch_data.py --force      re-fetch everything

The cache holds three mouse-liver circadian layers assembled from public
repositories. They come from different cohorts and are aligned on circadian
phase rather than on the same animals; that is a modelling caveat, documented
in experiments/_shared/data/PROVENANCE.md, not something this script resolves.

Only the *raw* downloads are fetched here. The derived ``.npz`` files are built
from them by ``--derive``, so a cache rebuilt from scratch is reproducible
rather than trusted.
"""

from __future__ import annotations

import argparse
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from cvomics.io.cache import REQUIRED_FILES, cache_dir, check_cache  # noqa: E402

# Raw downloads, keyed by their path inside the cache.
SOURCES: dict[str, dict[str, str]] = {
    "transcriptome/GSE54650_series_matrix.txt.gz": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54650/matrix/"
               "GSE54650_series_matrix.txt.gz",
        "cite": "GEO GSE54650 — Zhang et al. 2014, PNAS 111:16219 (PMID 25349387)",
    },
    "transcriptome/GPL6246.annot.gz": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6246/annot/"
               "GPL6246.annot.gz",
        "cite": "GEO platform GPL6246 — Affymetrix Mouse Gene 1.0 ST annotation",
    },
    "proteome/pgen.1004047.s006.xlsx": {
        "url": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3907296/"
               "supplementaryFiles",
        "cite": "Robles, Cox & Mann 2014, PLoS Genet 10:e1004047 (PMID 24391516), CC-BY",
        "note": "arrives as a zip of all supplements; extract S006 and S009",
    },
    "metabolome/ST002079_AN003391_datatable.txt": {
        "url": "https://www.metabolomicsworkbench.org/rest/study/study_id/ST002079/"
               "datatable/analysis_id/AN003391",
        "cite": "Metabolomics Workbench ST002079 (Baylor), RP positive ion mode",
    },
    "metabolome/ST002079_AN003392_datatable.txt": {
        "url": "https://www.metabolomicsworkbench.org/rest/study/study_id/ST002079/"
               "datatable/analysis_id/AN003392",
        "cite": "Metabolomics Workbench ST002079 (Baylor), RP negative ion mode",
    },
}

BUNDLE = "real_omics_bundle.tar.gz"


def _fetch(url: str, dest: Path) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
            shutil.copyfileobj(r, f)
    except (urllib.error.URLError, OSError) as e:
        tmp.unlink(missing_ok=True)
        print(f"  FAILED  {dest.name}: {e}")
        return False
    tmp.replace(dest)
    print(f"  ok      {dest.name} ({dest.stat().st_size / 1e6:.1f} MB)")
    return True


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="report only, fetch nothing")
    ap.add_argument("--force", action="store_true", help="re-fetch present files")
    args = ap.parse_args()

    cache = cache_dir()
    print(f"cache: {cache}")

    missing = check_cache()
    bundle = cache / BUNDLE
    if missing and bundle.exists():
        print(f"\n{len(missing)} derived file(s) missing but {BUNDLE} is present.")
        print(f"  restore with:  tar xzf {bundle} -C {cache}")

    if args.check:
        if not missing:
            print("\ncache complete — all derived layers present.")
            return 0
        print(f"\n{len(missing)} missing derived file(s):")
        for m in missing:
            print(f"  - {m}\n      {REQUIRED_FILES[m]}")
        return 2

    print("\nfetching raw sources:")
    failed = []
    for rel, spec in SOURCES.items():
        dest = cache / rel
        if dest.exists() and not args.force:
            print(f"  present {dest.name}")
            continue
        print(f"  {spec['cite']}")
        if not _fetch(spec["url"], dest):
            failed.append(rel)
        if "note" in spec:
            print(f"          note: {spec['note']}")

    print()
    if failed:
        print(f"{len(failed)} source(s) could not be fetched automatically.")
        print("Retrieve them by hand using the URLs in "
              "experiments/_shared/data/PROVENANCE.md, then re-run.")
        return 1

    still = check_cache()
    if still:
        print("Raw sources present, derived .npz files still missing:")
        for m in still:
            print(f"  - {m}")
        print("\nThe derived layers are built by the processing steps documented in")
        print("PROVENANCE.md (probe->symbol collapse, replicate averaging per CT/ZT).")
        return 1

    print("cache complete.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

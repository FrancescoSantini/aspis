#!/usr/bin/env python3
"""Validate consistency of the ASPIS release metadata."""

from __future__ import annotations

import json
import re
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
EXPECTED_VERSION = "1.0.0"
EXPECTED_ORCID = "0000-0003-3345-7106"
EXPECTED_LICENSE = "GPL-3.0-or-later"
EXPECTED_TITLE = "ASPIS: Assay-aware Sequencing Pipeline for Integrative Studies"
EXPECTED_VERSION_DOI = "10.5281/zenodo.24715851"
EXPECTED_CONCEPT_DOI = "10.5281/zenodo.24715850"
EXPECTED_BENCHMARK_DOI = "10.5281/zenodo.24716352"
EXPECTED_BENCHMARK_CONCEPT_DOI = "10.5281/zenodo.24716351"
EXPECTED_AFFILIATION = (
    "Berlin Institute for Medical Systems Biology (BIMSB), "
    "Max Delbrück Center for Molecular Medicine in the Helmholtz Association "
    "(MDC), Berlin, Germany"
)


def main() -> int:
    version = (ROOT / "VERSION").read_text(encoding="utf-8").strip()
    assert version == EXPECTED_VERSION

    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert citation["cff-version"] == "1.2.0"
    assert str(citation["version"]) == EXPECTED_VERSION
    assert citation["title"] == EXPECTED_TITLE
    assert citation["license"] == EXPECTED_LICENSE
    assert citation["repository-code"] == "https://github.com/FrancescoSantini/aspis"
    assert citation["doi"] == EXPECTED_VERSION_DOI
    assert len(citation["authors"]) == 1
    author = citation["authors"][0]
    assert author["given-names"] == "Francesco"
    assert author["family-names"] == "Santini"
    assert author["orcid"] == f"https://orcid.org/{EXPECTED_ORCID}"
    assert author["affiliation"] == EXPECTED_AFFILIATION
    assert "Sapienza" not in author["affiliation"]

    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert zenodo["version"] == EXPECTED_VERSION
    assert zenodo["title"] == EXPECTED_TITLE
    assert zenodo["license"] == EXPECTED_LICENSE
    assert zenodo["upload_type"] == "software"
    assert zenodo["access_right"] == "open"
    assert len(zenodo["creators"]) == 1
    creator = zenodo["creators"][0]
    assert creator["name"] == "Santini, Francesco"
    assert creator["orcid"] == EXPECTED_ORCID
    assert creator["affiliation"] == author["affiliation"]
    assert zenodo["related_identifiers"] == [
        {
            "identifier": EXPECTED_BENCHMARK_DOI,
            "relation": "isSupplementedBy",
            "resource_type": "dataset",
        }
    ]

    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"## [{EXPECTED_VERSION}] - 2026-12-01" in changelog
    assert "forthcoming" not in changelog
    release_notes = ROOT / "docs" / "releases" / f"v{EXPECTED_VERSION}.md"
    assert release_notes.is_file()

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "## Citation" in readme
    assert "CITATION.cff" in readme
    assert EXPECTED_VERSION in readme
    assert EXPECTED_VERSION_DOI in readme
    assert EXPECTED_CONCEPT_DOI in readme
    assert EXPECTED_BENCHMARK_DOI in readme
    assert EXPECTED_BENCHMARK_CONCEPT_DOI in readme

    assert re.fullmatch(r"\d{4}-\d{4}-\d{4}-\d{4}", EXPECTED_ORCID)
    print("release metadata contract ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

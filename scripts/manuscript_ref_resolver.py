#!/usr/bin/env python3
"""Resolve S1 Table citations dynamically against the current manuscript References list.

Parses the numbered ``References`` section of ``docs/COMAVI_manuscript_current.txt``
directly (no stale hardcoded reference-number maps) and resolves each evidence-ledger
citation string by exact DOI matching plus database citations (ClinVar -> Landrum 2018;
gnomAD -> Karczewski 2020) and author-year matching for whole-variant negative rows.

Raises AssertionError if any citation fails to resolve or if any resolved reference
number does not match the cited author/year/DOI in the manuscript's References list.
"""
from __future__ import annotations

import pathlib
import re
import unicodedata

REPO = pathlib.Path(__file__).resolve().parents[1]
MANUSCRIPT_TXT = REPO / "docs" / "COMAVI_manuscript_current.txt"

DOI_RE = re.compile(r"doi:\s*([^\s;,)]+)", re.IGNORECASE)
CLINVAR_DOI = "10.1093/nar/gkx1153"
GNOMAD_DOI = "10.1038/s41586-020-2308-7"


def _norm(text: str) -> str:
    s = unicodedata.normalize("NFKD", text)
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    return s.lower()


def _clean_doi(doi: str) -> str:
    return doi.strip().rstrip(".,;:)").lower()


def parse_manuscript_references(path: pathlib.Path = MANUSCRIPT_TXT) -> dict[int, str]:
    """Return {ref_number: full_reference_text} from docs/COMAVI_manuscript_current.txt."""
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        start = lines.index("References") + 1
    except ValueError as exc:
        raise AssertionError(f"'References' heading not found in {path}") from exc
    refs: dict[int, str] = {}
    for line in lines[start:]:
        s = line.strip()
        if s == "Supporting information":
            break
        m = re.match(r"^(\d+)\.\s+(.+)$", s)
        if m:
            num = int(m.group(1))
            assert num not in refs, f"Duplicate reference number {num} in {path}"
            refs[num] = m.group(2).strip()
    assert refs, f"No numbered references parsed from {path}"
    expected = list(range(1, len(refs) + 1))
    assert sorted(refs) == expected, f"Non-sequential references in {path}: {sorted(refs)[:10]}"
    return refs


class ManuscriptRefResolver:
    """Resolve evidence-ledger and whole-variant-negative citations to manuscript reference numbers."""

    def __init__(self, path: pathlib.Path = MANUSCRIPT_TXT):
        self.refs = parse_manuscript_references(path)
        self.by_doi: dict[str, int] = {}
        for num, text in self.refs.items():
            for d in DOI_RE.findall(text):
                cd = _clean_doi(d)
                assert cd not in self.by_doi, f"Duplicate DOI {cd} in manuscript References"
                self.by_doi[cd] = num
        assert CLINVAR_DOI in self.by_doi, f"ClinVar ref ({CLINVAR_DOI}) missing from manuscript References"
        assert GNOMAD_DOI in self.by_doi, f"gnomAD ref ({GNOMAD_DOI}) missing from manuscript References"

    def resolve_ledger_citation(self, citation: str) -> list[int]:
        """Resolve an evidence_ledger citation string to sorted manuscript reference numbers."""
        nums: list[int] = []
        dois = [_clean_doi(d) for d in DOI_RE.findall(citation)]
        for cd in dois:
            assert cd in self.by_doi, f"Ledger DOI {cd!r} not found in manuscript References ({citation!r})"
            num = self.by_doi[cd]
            # Verify the resolved reference text actually carries that DOI
            assert cd in self.refs[num].lower(), f"DOI mismatch for ref [{num}]: {cd!r}"
            nums.append(num)
        if re.search(r"\bClinVar\b", citation, re.IGNORECASE):
            nums.append(self.by_doi[CLINVAR_DOI])
        if re.search(r"\bgnomAD\b", citation, re.IGNORECASE):
            nums.append(self.by_doi[GNOMAD_DOI])
        nums = sorted(set(nums))
        assert nums, f"Citation resolved to zero manuscript references: {citation!r}"

        # Cross-check every author + year mentioned in the citation against resolved reference entries
        resolved_norm = " ".join(_norm(self.refs[n]) for n in nums)
        for seg in citation.split(";"):
            seg_s = seg.strip()
            if not seg_s or re.match(r"^(ClinVar|gnomAD|PMID|PMC|MaveDB|CD/DSC)\b", seg_s, re.IGNORECASE):
                continue
            m = re.match(r"^([A-Z][A-Za-z'\-]+(?:\s+[A-Z][A-Za-z'\-]+)?)\b.*?\b((?:19|20)\d{2})\b", seg_s)
            if m:
                surname, year = _norm(m.group(1)), m.group(2)
                assert surname in resolved_norm and year in resolved_norm, (
                    f"Resolved refs {nums} do not contain author/year ({surname!r}, {year}) for {citation!r}"
                )
        return nums

    def resolve_author_year(self, citation: str) -> list[int]:
        """Resolve a short 'Author et al. YYYY' citation (whole_variant_negatives) to manuscript ref number(s)."""
        m = re.match(r"^([A-Z][A-Za-z'\-\s]+?)\s+et al\.\s+((?:19|20)\d{2})$", citation.strip())
        assert m, f"Unrecognized short citation format: {citation!r}"
        surname, year = _norm(m.group(1)), m.group(2)
        hits = [
            num for num, text in self.refs.items()
            if _norm(text).startswith(surname) and re.search(rf"\b{year}\b", text)
        ]
        assert len(hits) == 1, f"Expected unique manuscript ref for {citation!r}, got {hits}"
        return hits

    @staticmethod
    def format_nums(nums: list[int]) -> str:
        assert nums and all(isinstance(n, int) and n > 0 for n in nums), f"Invalid ref numbers: {nums!r}"
        return "[%s]" % ", ".join(str(n) for n in sorted(nums))


if __name__ == "__main__":
    res = ManuscriptRefResolver()
    print(f"Parsed {len(res.refs)} sequential references ({len(res.by_doi)} DOIs) from {MANUSCRIPT_TXT.relative_to(REPO)}")

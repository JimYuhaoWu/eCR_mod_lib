#!/usr/bin/env python3
"""Audit `uniprot_id` against UniProt's own gene names.

Several sources supply an accession in a column the pipeline copies through
verbatim (`col_uniprot`), so a wrong accession in a supplementary table becomes
a wrong accession in the library and any join on `uniprot_id` silently lands on
the wrong protein. Tycko 2025 Supplementary Table 3 did exactly that: it gave
P10070 (GLI2) for six domains across five unrelated genes. `_UNIPROT_CORRECTIONS`
in `02_seed_ed.py` now overrides those six; this script is what finds the next
ones.

It is deliberately NOT part of `05_validate.py`. The test that discriminates a
real error from a naming variant is membership in UniProt's full synonym list
(SOX21 is a listed synonym of mouse Sox10; MAF1 of Mafb; HMX3 of PELP1), and
that needs the network, whereas `05_validate.py` is offline and per-row. An
offline proxy -- one accession under more than one gene symbol -- flags 46 groups
in the current library of which 45 are legitimate, so it is not worth gating on.

Run periodically, like the literature scripts:

    python scripts/qc_uniprot_accessions.py

Writes `library/qc_uniprot_accessions.tsv`. Exit status is 1 if any record
mismatches, so it can be used as a check; a network failure also exits 1 with
the reason, rather than reporting a clean run it could not verify.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
LIBRARY_TSV = ROOT / "library" / "module_library.tsv"
REPORT_TSV = ROOT / "library" / "qc_uniprot_accessions.tsv"
BATCH = 100
ENDPOINT = "https://rest.uniprot.org/uniprotkb/accessions"


def _blank(v: str | None) -> bool:
    return not v or str(v).strip() == "" or str(v).strip().lower() == "nan"


def gene_symbol(row: dict) -> str:
    """The symbol to test. `gene_symbol` where the record carries one.

    EDs do not: all 1,363 ED records with an accession leave it empty, so it is
    recovered from `name`, which appears in several shapes -- `SS18L2_1`,
    `MBD1_1-81`, `>sp|P41161|ETV5_HUMAN_31-83`. The last form carries UniProt's
    *entry* name, which is often not the gene symbol (`MRFL` for MYRFL, `TF65`
    for RELA, `ANM3` for PRMT3), so the caller tests against the entry name too
    rather than reporting those as mismatches.
    """
    sym = (row.get("gene_symbol") or "").strip()
    if not _blank(sym):
        return sym
    name = (row.get("name") or "").strip()
    m = re.match(r"^>\w+\|[A-Z0-9]+\|([A-Z0-9]+)_[A-Z]+", name, re.I)
    if m:
        return m.group(1)
    name = re.sub(r"_\d+-\d+$", "", name)   # MBD1_1-81
    name = re.sub(r"_\d+$", "", name)       # SS18L2_1
    return name


def fetch_gene_names(accessions: list[str]) -> dict[str, tuple[str, str, str]]:
    """accession -> (entry name, gene names as UniProt states them, organism)."""
    session = requests.Session()
    session.headers.update({"User-Agent": "module_library/1.0 (research)"})
    out: dict[str, tuple[str, str, str]] = {}
    for i in range(0, len(accessions), BATCH):
        chunk = accessions[i:i + BATCH]
        r = session.get(ENDPOINT, timeout=60, params={
            "accessions": ",".join(chunk),
            "format": "tsv",
            "fields": "accession,id,gene_names,organism_name",
        })
        r.raise_for_status()
        for line in r.text.splitlines()[1:]:
            f = line.split("\t")
            if len(f) >= 4:
                out[f[0]] = (f[1], f[2], f[3])
        print(f"  queried {min(i + BATCH, len(accessions))}/{len(accessions)}",
              file=sys.stderr)
    return out


def main() -> int:
    if not LIBRARY_TSV.exists():
        print(f"ERROR: {LIBRARY_TSV} not found; run the pipeline first",
              file=sys.stderr)
        return 1
    with open(LIBRARY_TSV, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tested = [r for r in rows if not _blank(r.get("uniprot_id"))]
    accessions = sorted({r["uniprot_id"].strip() for r in tested})
    print(f"{len(tested):,} records carry an accession; "
          f"{len(accessions):,} distinct", file=sys.stderr)

    try:
        known = fetch_gene_names(accessions)
    except requests.RequestException as e:
        print(f"ERROR: UniProt query failed, nothing was checked: {e}",
              file=sys.stderr)
        return 1

    findings = []
    for r in tested:
        acc = r["uniprot_id"].strip()
        sym = gene_symbol(r)
        if acc not in known:
            findings.append({
                "module_id": r["module_id"], "verdict": "accession_not_found",
                "uniprot_id": acc, "library_symbol": sym,
                "uniprot_gene_names": "", "organism": "", "source": r["source"],
            })
            continue
        entry_name, names, organism = known[acc]
        # The entry name counts as a match: Staller 2022 names its predictions
        # by it, and it is often not the gene symbol (MRFL for MYRFL).
        accepted = {s.upper() for s in re.split(r"[;\s]+", names) if s}
        accepted.add(entry_name.upper())
        accepted.add(entry_name.split("_", 1)[0].upper())
        if sym.upper() not in accepted:
            # A curated record names a domain, not a gene (KRAB -> ZNF10,
            # EZH2-SET -> EZH2), so it cannot match a symbol and is not an
            # error. Same `Curated:` exemption 05_validate.py check 5 uses.
            curated = str(r.get("source", "")).startswith("Curated:")
            findings.append({
                "module_id": r["module_id"],
                "verdict": "curated_domain_name" if curated else "symbol_mismatch",
                "uniprot_id": acc, "library_symbol": sym,
                "uniprot_gene_names": names, "organism": organism,
                "source": r["source"],
            })

    cols = ["module_id", "verdict", "uniprot_id", "library_symbol",
            "uniprot_gene_names", "organism", "source"]
    with open(REPORT_TSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(findings)

    counts = {v: sum(1 for f in findings if f["verdict"] == v)
              for v in ("symbol_mismatch", "accession_not_found",
                        "curated_domain_name")}
    print("    ".join(f"{k}: {n}" for k, n in counts.items()), file=sys.stderr)
    print(f"wrote {REPORT_TSV}", file=sys.stderr)
    # curated_domain_name rows are reported, not failures: the record names a
    # domain by design. A dead accession is a real finding, like a wrong one.
    return 1 if counts["symbol_mismatch"] or counts["accession_not_found"] else 0


if __name__ == "__main__":
    sys.exit(main())

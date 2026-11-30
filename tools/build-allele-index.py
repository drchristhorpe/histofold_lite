# Build the browser allele index from HISTOFold's IPD-IMGT/HLA dumps.
#
# Input:  <histofold>/inputs/sequences/{hla_a,hla_b,hla_c}.json  (~16 MB, full IPD records)
# Output: data/alleles.json                                      (slug -> [name, mhc274])
#
# Two things happen here that the HISTOFold pipeline does NOT do, both
# deliberate:
#
#   1. GAPS ARE STRIPPED BEFORE TRUNCATION. 1,183 of 9,687 canonical sequences
#      carry a '-', always at index 0 (a first residue IPD does not determine).
#      run_msa_predictions.py reaches the a3m through create_combined_sequence,
#      which slices [0:274] without stripping, so those alleles splice a literal
#      gap into column 0 of the query row. (functions.py's other path,
#      create_tmp_fasta_file, DOES strip - the two disagree.) We strip first.
#
#   2. SHORT ALLELES ARE KEPT, NOT DROPPED. After stripping, 1,134 alleles hold
#      only 273 residues and cannot fill the template's 274 MHC columns. They
#      stay in the index at their real length so the UI can say "this allele is
#      273 residues and cannot be folded against a 274-column template" rather
#      than "allele not found". Length < 274 IS the ineligibility flag; there is
#      no second field to keep in sync.
#
# Run:  python3 tools/build-allele-index.py <path-to-histofold>

import json
import sys
from pathlib import Path

MHC_COLUMNS = 274  # the template header's first field: "#274,99,9  1,1,1"
LOCI = ("hla_a", "hla_b", "hla_c")


def deslugify(slug: str) -> str:
    """hla_a_02_01 -> HLA-A*02:01"""
    parts = slug.split("_")
    if len(parts) != 4:
        raise ValueError(f"not a four-part allele slug: {slug!r}")
    gene, locus, group, protein = parts
    return f"{gene}-{locus}*{group}:{protein}".upper()


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__ or "", file=sys.stderr)
        print("usage: build-allele-index.py <path-to-histofold-checkout>", file=sys.stderr)
        return 2

    source = Path(sys.argv[1]) / "inputs" / "sequences"
    if not source.is_dir():
        print(f"no sequence directory at {source}", file=sys.stderr)
        return 1

    out_dir = Path(__file__).resolve().parent.parent / "data"
    index: dict[str, list] = {}
    stats = {"total": 0, "stripped": 0, "eligible": 0, "short": 0}

    for locus in LOCI:
        path = source / f"{locus}.json"
        with path.open() as handle:
            records = json.load(handle)
        for slug, record in records.items():
            raw = record["canonical_sequence"]
            stats["total"] += 1
            if "-" in raw:
                stats["stripped"] += 1
            sequence = raw.replace("-", "")[:MHC_COLUMNS]
            if len(sequence) >= MHC_COLUMNS:
                stats["eligible"] += 1
            else:
                stats["short"] += 1
            index[slug] = [deslugify(slug), sequence]

    # β2m is one constant shared by every prediction; it travels with the index
    # so the browser fetches one file rather than two.
    b2m_path = source / "human_b2m.json"
    with b2m_path.open() as handle:
        b2m = json.load(handle)["canonical_sequence"]

    payload = {
        "mhcColumns": MHC_COLUMNS,
        "b2m": b2m,
        "alleles": dict(sorted(index.items())),
    }
    out = out_dir / "alleles.json"
    # Compact: this is fetched by a browser, and the whitespace is 20% of it.
    with out.open("w") as handle:
        json.dump(payload, handle, separators=(",", ":"))

    print(f"wrote {out} ({out.stat().st_size:,} bytes)")
    print(f"  alleles        {stats['total']:,}")
    print(f"  had a gap      {stats['stripped']:,}  (stripped before truncation)")
    print(f"  foldable       {stats['eligible']:,}  (>= {MHC_COLUMNS} residues)")
    print(f"  too short      {stats['short']:,}  (kept, flagged by length)")
    print(f"  b2m            {len(b2m)} residues")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# Does histofold_lite reproduce HISTOFold's alignment byte-for-byte?
#
# The method lives in the template, so the only thing that can drift between
# the two implementations is the query row. This drives HISTOFold's own
# functions.py (imported from a checkout, not reimplemented) and the JS splice
# over the same alleles, and diffs the files.
#
# Expected, and asserted:
#   - an allele whose canonical sequence has no gap  -> IDENTICAL
#   - an allele whose canonical sequence has a gap   -> DIFFERS at column 0,
#     because create_combined_sequence truncates without stripping and we strip
#     first. 1,183 of 9,687 alleles are in this class. See
#     tools/build-allele-index.py.
#
# Run:  python3 tools/check-against-histofold.py <path-to-histofold-checkout>

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MHC_COLUMNS = 274


def histofold_query(histofold: Path, slug: str, peptide: str) -> str:
    """The query row exactly as run_msa_predictions.py builds it."""
    sys.path.insert(0, str(histofold))
    from functions import create_combined_sequence  # noqa: E402  (HISTOFold's own code)

    locus = slug[:5]
    with (histofold / "inputs" / "sequences" / f"{locus}.json").open() as handle:
        alleles = json.load(handle)
    with (histofold / "inputs" / "sequences" / "human_b2m.json").open() as handle:
        b2m = json.load(handle)["canonical_sequence"]

    allele_sequences = {slug: alleles[slug]["canonical_sequence"]}
    prediction = {"allele_slug": slug, "peptide_sequence": peptide}
    return create_combined_sequence(allele_sequences, prediction, b2m, MHC_COLUMNS)


def histofold_a3m(histofold: Path, slug: str, peptide: str) -> str:
    """The whole spliced file, as run_msa_predictions.py writes it."""
    template = (ROOT / "data" / f"len{len(peptide)}_v3b.a3m").read_text()
    combined = histofold_query(histofold, slug, peptide)
    return template.replace("###", f">101\t102\t103\n{combined}")


def lite_a3m(slug: str, peptide: str) -> str:
    """The whole spliced file, through src/splice.js."""
    # 🔴 ABSOLUTE SPECIFIERS. `node --input-type=module -e` evaluates a module
    # with no path of its own, so a relative import has nothing to resolve
    # against and dies in ERR_MODULE_NOT_FOUND regardless of cwd.
    script = f"""
import {{ readFileSync }} from "node:fs";
import {{ buildAlignment }} from "{(ROOT / 'src' / 'splice.js').as_uri()}";
import {{ createAlleleIndex }} from "{(ROOT / 'src' / 'alleles.js').as_uri()}";
const root = {json.dumps(str(ROOT))};
const index = createAlleleIndex(JSON.parse(readFileSync(`${{root}}/data/alleles.json`, "utf8")));
// `node -e` has no script filename in argv, so the user's args start at 1.
const [slug, peptide] = process.argv.slice(1);
const {{ sequence }} = index.lookup(slug);
const {{ a3m }} = buildAlignment({{
  template: readFileSync(`${{root}}/data/len${{peptide.length}}_v3b.a3m`, "utf8"),
  mhc: sequence, b2m: index.b2m, peptide,
}});
process.stdout.write(a3m);
"""
    done = subprocess.run(
        ["node", "--input-type=module", "-e", script, "--", slug, peptide],
        cwd=ROOT, capture_output=True, text=True, check=True,
    )
    return done.stdout


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: check-against-histofold.py <path-to-histofold-checkout>", file=sys.stderr)
        return 2
    histofold = Path(sys.argv[1]).resolve()
    if not (histofold / "functions.py").is_file():
        print(f"no functions.py in {histofold}", file=sys.stderr)
        return 1

    peptide = "FLPSDFFPS"
    # Picked by inspection of the IPD dumps: clean alleles, and one of the
    # 1,183 whose canonical sequence opens with a gap.
    clean = ["hla_a_02_01", "hla_b_27_05", "hla_b_35_01", "hla_c_07_01"]
    gapped = ["hla_a_01_103"]

    failures = 0

    for slug in clean:
        mine, theirs = lite_a3m(slug, peptide), histofold_a3m(histofold, slug, peptide)
        if mine == theirs:
            print(f"  IDENTICAL  {slug}  ({len(mine):,} bytes)")
        else:
            failures += 1
            at = next((i for i, (a, b) in enumerate(zip(mine, theirs)) if a != b), min(len(mine), len(theirs)))
            print(f"  DIFFERS    {slug}  at byte {at} - UNEXPECTED, investigate")

    for slug in gapped:
        theirs = histofold_a3m(histofold, slug, peptide)
        try:
            mine = lite_a3m(slug, peptide)
        except subprocess.CalledProcessError as error:
            # 273 determined residues: we refuse it, which is the fix.
            if "cannot be folded" in error.stderr:
                print(f"  REFUSED    {slug}  - 273 residues, cannot fill {MHC_COLUMNS} columns (expected)")
                query = theirs.split("\n")[2]
                if "-" in query:
                    print(f"             HISTOFold would splice a gap at column {query.index('-')} of the query")
                else:
                    failures += 1
                    print("             but HISTOFold's query has no gap - UNEXPECTED")
                continue
            failures += 1
            print(f"  ERROR      {slug}  - {error.stderr.strip().splitlines()[-1]}")
            continue
        failures += 1
        print(f"  ACCEPTED   {slug}  - UNEXPECTED, this allele should have been refused")

    print()
    print("FAIL" if failures else "OK - the two implementations agree wherever HISTOFold is well-defined")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())

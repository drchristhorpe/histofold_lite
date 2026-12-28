# HISTOFold Lite

Peptide:MHC class I structure prediction in the browser. Choose a locus, type
an allele number and a 9mer; the sequence is spliced into a curated pMHC
alignment and folded with AlphaFold 2 on your own GPU.

Nothing is installed, no sequence is uploaded, and no alignment is searched.

> An application made possible by Sergey Ovchinnikov's wonderful work with
> ColabFold and now LocalFold.

## What this is

Two pieces of other people's work, joined:

- **[HISTOFold](https://github.com/drchristhorpe/HISTOFold)** (Chris Thorpe)
  supplies the method: a curated alignment of real pMHC complexes, pre-aligned
  to three fixed column blocks, that a query is spliced into instead of being
  searched for. The tuning lives in the alignment file, not in any code here.
- **[LocalFold](https://localfold.org)** (Sergey Ovchinnikov)
  supplies the folding: AlphaFold 2 running on WebGPU in the browser. This
  project would not exist without it.

The whole of what this repository adds is the splice, the allele lookup, and a
page to drive them — about 400 lines. Everything runs client-side.

## Scope

Deliberately narrow for now:

| | |
|---|---|
| Peptide length | **9mers only** |
| Alignment | **v3b** (`data/len9_v3b.a3m`, 2,267 rows) |
| Alleles | HLA-A, -B, -C — **8,553 of 9,687** foldable |
| Model | AlphaFold 2 multimer |

Other peptide lengths (8, 10–15) and alignment versions exist upstream and drop
in by adding the template file; nothing here is specific to 9mers except which
file ships.

## Running it

```bash
git clone --recurse-submodules <this repo> && cd histofold_lite
npm run serve           # then open http://127.0.0.1:4174/
```

The `--recurse-submodules` is load-bearing: LocalFold is vendored at
`vendor/localfold` and the fold imports it from there. On a checkout that
already exists, `git submodule update --init` does the same.

There is no build step. The page fetches two static files — a 109 KB gzipped
allele index and an 85 KB gzipped alignment — and does the rest in the browser.

**Folding happens in the page.** Press Fold and AlphaFold 2 multimer runs on
your own GPU through LocalFold. Two things to know:

- **The first fold downloads ~73 MB of weights** from huggingface.co. The
  browser caches them, so it is a one-off, but on a weak connection it is the
  slow part. If it fails the page says so in those terms.
- **WebGPU is the fast path**, and the page falls back to LocalFold's WebGL2
  driver where there is none. Chrome or Edge 113+, or Safari 18+.

**Only the final recycle is kept, in 1hhk's frame.** The fold's last recycle is
fitted onto 1hhk by [histo-aligner](https://github.com/drchristhorpe/histo_aligner)'s
method (`src/frame.js`, with the aligner vendored in `vendor/histo-aligner`):
the MHC chain is aligned to 1hhk by sequence, then its alpha-carbons at the
antigen-binding framework residues are fitted. That structure is what is shown,
downloaded and relaxed, so predictions can be laid over one another. The log
gives the fit; if a structure cannot be matched it is delivered in AlphaFold's
own frame and the log says so.

You can still fold elsewhere: **Download .a3m** and **Copy chains** are what
[localfold.org](https://localfold.org) needs, and the page says how.

> Reach the page at **`127.0.0.1`**, not `0.0.0.0`. `npm run serve` binds every
> interface, and a browser treats only `localhost` and `127.0.0.1` as a secure
> origin — anywhere else `navigator.clipboard` does not exist, so **Copy
> chains** has to fall back (it does: the chains appear in a field, selected).

## Choosing an allele

A locus dropdown — HLA-A, -B or -C, which is every locus the index carries —
and a box for the allele number beside it. Changing the locus clears the
number, because a number belongs to its locus: `27:05` under B is HLA-B\*27:05
and means nothing under A.

The number box takes more than it asks for, so a name from a paper or a
clipboard works as typed:

| Typed | Read as |
|---|---|
| `02:01` | HLA-A\*02:01, under the chosen locus |
| `2:01` | the same — IPD's two-digit group is padded for you |
| `B*27:05`, `HLA-B*27:05` | HLA-B\*27:05, and **the dropdown moves to B** |
| `hla_b_27_05` | the same, from an index slug |
| `02:01:01:01` | HLA-A\*02:01 — IPD's trailing fields name a nucleotide allele |

A name that carries its own locus wins over the dropdown and moves it, so the
two halves can never disagree about which allele is being folded. Suggestions
appear as you type; alleles IPD does not fully resolve are listed greyed and
cannot be chosen, rather than being hidden.

## How the splice works

A template declares its block widths in a ColabFold header and marks where the
query goes:

```
#274,99,9	1,1,1
###
>hla_b_27_05	beta2m	armilmthf
GSHSMRYFHTSVSRPGRGEPRFITVGYVDDT...
```

`buildAlignment()` replaces `###` with the query row — the MHC α chain
truncated to 274 residues, then β2m (99), then the peptide (9) — and returns
the alignment plus the block widths it parsed.

> **The header is the only thing saying where the chains divide, and LocalFold
> discards it.** LocalFold's parser skips every `#` line, so a consumer handed
> only the `.a3m` sees one 382-residue protein. Fold that and you get a
> plausible-looking monomer that is biologically meaningless. That is why the
> page makes you copy the colon-separated chains as well, and why
> `buildAlignment` returns `chains` and `chainsJoined`.

## Two fixes relative to HISTOFold

Both found by auditing the IPD-IMGT/HLA dumps, both verified by
`tools/check-against-histofold.py`:

1. **Gaps are stripped before truncation.** 1,183 of 9,687 canonical sequences
   carry a `-`, always at index 0 — a first residue IPD does not determine.
   HISTOFold reaches the alignment through `create_combined_sequence`, which
   slices `[0:274]` without stripping, so those alleles splice a literal gap
   into column 0 of the query row. (Its other path, `create_tmp_fasta_file`,
   *does* strip — the two disagree.) We strip first.

2. **Alleles that cannot fill the block are refused, not folded.** After
   stripping, 1,134 alleles hold only 273 residues. They stay in the index at
   their real length, and a lookup explains why they cannot be folded rather
   than returning nothing. Length `< 274` *is* the flag; there is no second
   field to drift.

Everywhere HISTOFold is well defined, the two implementations agree
**byte-for-byte**:

```
$ npm run check:histofold -- ../HISTOFold
  IDENTICAL  hla_a_02_01  (914,952 bytes)
  IDENTICAL  hla_b_27_05  (914,952 bytes)
  IDENTICAL  hla_b_35_01  (914,952 bytes)
  IDENTICAL  hla_c_07_01  (914,952 bytes)
  REFUSED    hla_a_01_103  - 273 residues, cannot fill 274 columns (expected)
             HISTOFold would splice a gap at column 0 of the query

OK - the two implementations agree wherever HISTOFold is well-defined
```

## Tests

```bash
npm test                 # 34 unit tests
npm run test:page        # 15 browser tests (needs: npx playwright install chromium)
npm run test:all
```

Two of them are worth knowing about:

- **Parity with LocalFold's parser.** With `LOCALFOLD_DIR` set to a LocalFold
  checkout, the suite runs LocalFold's own `shared/input/a3m.js` over a spliced
  alignment and asserts the invariant `web/app.js` enforces before it will fold
  a complex. This is what says the output is *foldable*, not merely well-formed
  by our own lights.
- **Every row stays in register.** All 2,268 rows must be exactly 382 columns
  with no lowercase insertions. The method rests on the columns meaning what the
  header says they mean; a row of the wrong width would move the peptide block
  for that row and nothing downstream would notice.

## Rebuilding the allele index

The index is derived from HISTOFold's IPD-IMGT/HLA dumps and checked in, so
this is only needed when those change:

```bash
npm run build:alleles -- ../HISTOFold
```

## Status

**Done and tested.** The splice, the allele index and lookup, the page,
in-page folding, and parity with both HISTOFold and LocalFold's parser. 49
tests pass.

**Folding is wired but its arithmetic is unverified here.** `src/fold.js` is
split so that this is explicit: `multimerFoldOptions` is pure and covered by
tests, and `foldAlignment` is the thin part that imports LocalFold and calls
the GPU. The browser tests drive the page up to the GPU call — the viewer
loads, the driver is chosen, LocalFold's weight loader is reached — and stop
there, because no test runner here has a GPU. **Run a real fold on a machine
with one before trusting a number.**

> 🔴 The multimer regime is four fields — `outerProductMeanFirst`,
> `positionScale`, `chainAware` and `chainSequences`. LocalFold's driver accepts
> an options object without them and folds the complex through the *monomer's*
> regime, returning a plausible structure. `multimerFoldOptions` sets them and
> the tests assert all four.

**Not done.**

- **Numerical parity with the published predictions.** Untested, and it is the
  thing to test next. Two known differences from the HISTOFold pipeline:
  LocalFold ships `model_1_multimer_v3` quantised to **int5** where ColabFold
  1.5.5 runs float32 over five models, and LocalFold has **no Amber
  relaxation** where the pipeline uses `--amber --use-gpu-relax`. Since the
  reported metric is all-atom RMSD, which is sensitive to sidechain placement,
  the missing relaxation is the larger risk.
- **AlphaFold 3.** The tuning is built around AF2's MSA pairing and the
  AF3-lineage models consume alignments differently, so transfer is a question
  to measure rather than a port to write. Note also that DeepMind's AF3
  parameters carry a Prohibited Use Policy; LocalFold offers **OpenBind-0**
  (Apache 2.0, same graph) as the route past it, which is the better basis for
  a public tool.

## Licence and attribution

MIT, matching HISTOFold. [LocalFold](https://localfold.org) is Beerware.

AlphaFold 2 parameters are **not** covered by either: they remain under
DeepMind's [CC BY 4.0 parameters
licence](https://github.com/google-deepmind/alphafold/blob/main/WEIGHTS_LICENSE)
and are fetched by LocalFold rather than redistributed here.

Allele sequences are from IPD-IMGT/HLA, via HISTOFold.

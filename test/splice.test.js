import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { readFileSync, existsSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";

import { buildAlignment, readTemplateHeader, normaliseSequence, countRows } from "../src/splice.js";
import { createAlleleIndex, slugify, deslugify } from "../src/alleles.js";

const ROOT = join(dirname(fileURLToPath(import.meta.url)), "..");
const TEMPLATE = readFileSync(join(ROOT, "data", "len9_v3b.a3m"), "utf8");
const INDEX = createAlleleIndex(JSON.parse(readFileSync(join(ROOT, "data", "alleles.json"), "utf8")));

// A*02:01 with a known 9mer from the HISTOFold example set.
const PEPTIDE = "FLPSDFFPS";
const A0201 = INDEX.lookup("HLA-A*02:01");

function build(peptide = PEPTIDE, mhc = A0201.sequence) {
  return buildAlignment({ template: TEMPLATE, mhc, b2m: INDEX.b2m, peptide });
}

describe("template header", () => {
  test("declares three blocks summing to the alignment width", () => {
    const { chains, cardinality } = readTemplateHeader(TEMPLATE);
    assert.deepEqual(chains, [274, 99, 9]);
    assert.deepEqual(cardinality, [1, 1, 1]);
  });

  test("rejects a template with no header", () => {
    assert.throws(() => readTemplateHeader(">query\nACDE"), /not a '#' header/);
  });

  test("rejects a cardinality other than 1,1,1", () => {
    assert.throws(() => readTemplateHeader("#274,99,9\t1,2,1\n###"), /cardinality/);
  });
});

describe("sequence normalisation", () => {
  test("uppercases and strips whitespace", () => {
    assert.equal(normaliseSequence(" flp sdf\nfps ", "the peptide"), "FLPSDFFPS");
  });

  test("rejects a gap, naming it", () => {
    assert.throws(() => normaliseSequence("FLP-DFFPS", "the peptide"), /a gap \('-'\)/);
  });

  test("rejects a non-residue", () => {
    assert.throws(() => normaliseSequence("FLPSDFFP1", "the peptide"), /'1'/);
  });

  test("accepts X, which IPD uses for an undetermined residue", () => {
    assert.equal(normaliseSequence("FLPSDFFPX", "the peptide"), "FLPSDFFPX");
  });
});

describe("splicing", () => {
  test("the query is the three chains concatenated", () => {
    const { query, chainsJoined } = build();
    assert.equal(query, A0201.sequence + INDEX.b2m + PEPTIDE);
    assert.equal(query.length, 274 + 99 + 9);
    assert.equal(chainsJoined, `${A0201.sequence}:${INDEX.b2m}:${PEPTIDE}`);
  });

  test("adds exactly one row to the template", () => {
    assert.equal(build().rows, countRows(TEMPLATE) + 1);
  });

  test("the marker is gone and the query row is first", () => {
    const { a3m, query } = build();
    assert.ok(!a3m.includes("###"));
    const lines = a3m.split("\n");
    assert.equal(lines[0], "#274,99,9\t1,1,1");
    assert.equal(lines[1], ">101\t102\t103");
    assert.equal(lines[2], query);
  });

  test("rejects a peptide that is not a 9mer, saying which template to use", () => {
    assert.throws(() => build("FLPSDFFPSV"), /peptide is 10 residues.*block is 9.*len10 template/s);
    assert.throws(() => build("FLPSDFFP"), /peptide is 8 residues/);
  });

  test("rejects an MHC chain of the wrong width", () => {
    assert.throws(() => build(PEPTIDE, A0201.sequence.slice(0, 200)), /200 residues.*block is 274/s);
  });

  test("rejects a template with no marker", () => {
    const stripped = TEMPLATE.replace("###\n", "");
    assert.throws(
      () => buildAlignment({ template: stripped, mhc: A0201.sequence, b2m: INDEX.b2m, peptide: PEPTIDE }),
      /holds 0 '###' markers/,
    );
  });

  test("rejects a template with two markers", () => {
    assert.throws(
      () => buildAlignment({ template: "#274,99,9\t1,1,1\n###\n###\n", mhc: A0201.sequence, b2m: INDEX.b2m, peptide: PEPTIDE }),
      /holds 2 '###' markers/,
    );
  });
});

describe("every row stays in register", () => {
  // The whole method rests on the columns meaning what the header says they
  // mean. A row of the wrong width puts the peptide block somewhere else for
  // that row, and nothing downstream would notice.
  test("all rows are exactly 382 columns, with no insertions", () => {
    const { a3m } = build();
    const lines = a3m.split("\n");
    let checked = 0;
    for (let at = 0; at < lines.length; at += 1) {
      const line = lines[at];
      if (line === "" || line.startsWith("#") || line.startsWith(">")) continue;
      assert.equal(line.length, 382, `row at line ${at + 1} is ${line.length} columns`);
      assert.ok(!/[a-z]/.test(line), `row at line ${at + 1} carries a lowercase insertion`);
      checked += 1;
    }
    assert.equal(checked, countRows(a3m));
  });
});

describe("allele index", () => {
  test("accepts the ways an allele gets written", () => {
    for (const written of ["HLA-A*02:01", "hla_a_02_01", "A*02:01", "HLA-A*02:01:01:01", "a*2:01"]) {
      assert.equal(slugify(written), "hla_a_02_01", written);
    }
  });

  test("round-trips a slug", () => {
    assert.equal(deslugify("hla_b_27_05"), "HLA-B*27:05");
  });

  test("rejects something that is not an allele", () => {
    assert.throws(() => slugify("not an allele"), /cannot read/);
    assert.throws(() => slugify("HLA-DRB1*15:01"), /cannot read/);
  });

  test("an unknown allele says so", () => {
    assert.throws(() => INDEX.lookup("HLA-A*99:99"), /not in IPD-IMGT\/HLA/);
  });

  test("a too-short allele explains why it cannot be folded", () => {
    assert.throws(() => INDEX.lookup("HLA-A*01:103"), /273 determined residues.*cannot be folded/s);
  });

  test("the index holds what the build script reported", () => {
    assert.equal(INDEX.size, 9687);
    assert.equal(INDEX.foldableCount, 8553);
    assert.equal(INDEX.mhcColumns, 274);
    assert.equal(INDEX.b2m.length, 99);
  });

  test("no allele sequence carries a gap", () => {
    // The defect this project fixes: HISTOFold's create_combined_sequence
    // truncates without stripping, so 1,183 alleles splice a '-' into column 0.
    for (const written of ["HLA-A*01:01", "HLA-B*27:05", "HLA-A*02:01", "HLA-C*07:01"]) {
      assert.ok(!INDEX.lookup(written).sequence.includes("-"), written);
    }
  });

  test("search puts foldable alleles first", () => {
    const hits = INDEX.search("HLA-A*02:0", 10);
    assert.ok(hits.length > 0);
    assert.ok(hits[0].foldable);
    assert.ok(hits.every((hit) => hit.name.startsWith("HLA-A*02:0")));
  });
});

// ---------------------------------------------------------------------------
// Parity with LocalFold's own parser. This is the check that says the spliced
// file is foldable, rather than merely well-formed by our own lights: it runs
// LocalFold's shared/input/a3m.js over the output and asserts the invariant
// web/app.js enforces before it will fold a complex.
//
// Set LOCALFOLD_DIR to a localfold checkout to run it.
// ---------------------------------------------------------------------------
// LocalFold is vendored at vendor/localfold, so this normally just runs;
// LOCALFOLD_DIR points it at a different checkout. It skips only where the
// submodule was not initialised (`git submodule update --init`).
const LOCALFOLD = process.env.LOCALFOLD_DIR ?? join(ROOT, "vendor", "localfold");
const haveLocalFold = existsSync(join(LOCALFOLD, "shared", "input", "a3m.js"));

describe("parity with LocalFold's parser", {
  skip: haveLocalFold ? false : "vendor/localfold is not checked out",
}, () => {
  test("LocalFold parses the spliced alignment and agrees on the query", async () => {
    const { parseA3m, foundOnlyTheQuery, distinctSequenceCount } = await import(
      join(LOCALFOLD, "shared", "input", "a3m.js")
    );
    const { a3m, query, chains, rows } = build();
    const parsed = parseA3m(a3m);

    // The invariant from web/app.js:5262.
    assert.equal(parsed.query, query, "LocalFold's query must equal the chains concatenated");
    assert.equal(parsed.query.length, chains.reduce((a, b) => a + b, 0));
    assert.equal(foundOnlyTheQuery(a3m), false, "the alignment must carry more than the query");
    assert.ok(distinctSequenceCount(a3m) > 2000, "the template's depth must survive splicing");
    assert.equal(rows, 2268, "2,267 template records plus the query");
  });
});

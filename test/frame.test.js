import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { alignToStandardFrame } from "../src/frame.js";

const read = (path) => readFile(fileURLToPath(new URL(path, import.meta.url)), "utf8");
const prediction = await read("../testpage_data/hla_b_57_03__lsspvtksw.pdb");
const reference = await read("../vendor/histo-aligner/class_i_1hhk.pdb");

const atoms = (pdb) => pdb.split("\n").filter((l) => l.startsWith("ATOM")).map((l) => ({
  name: l.slice(12, 16).trim(), chain: l[21], resseq: Number(l.slice(22, 26)),
  xyz: [Number(l.slice(30, 38)), Number(l.slice(38, 46)), Number(l.slice(46, 54))],
  rest: l.slice(54),
}));
const distance = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
// 1hhk framework residues, written out here so the test does not lean on the
// aligner's own idea of them.
const FRAMEWORK = [[3, 13], [20, 37], [43, 48], [92, 103], [110, 127], [133, 135]];
const inFramework = (n) => FRAMEWORK.some(([a, b]) => n >= a && n <= b);

describe("alignToStandardFrame", async () => {
  const result = await alignToStandardFrame(prediction, { referencePdb: reference });
  const before = atoms(prediction), after = atoms(result.pdb);

  test("lays the antigen-binding floor on 1hhk's", () => {
    // Measured here, from the output and the reference, not read from the result.
    const ref = new Map(atoms(reference).filter((a) => a.name === "CA" && a.chain === "A")
      .map((a) => [a.resseq, a.xyz]));
    const gaps = after.filter((a) => a.name === "CA" && a.chain === "A" && inFramework(a.resseq))
      .map((a) => distance(a.xyz, ref.get(a.resseq)));
    assert.ok(gaps.length >= 60, `${gaps.length} framework residues compared`);
    const rms = Math.sqrt(gaps.reduce((s, d) => s + d * d, 0) / gaps.length);
    assert.ok(rms < 1.5, `framework C-alpha RMS from 1hhk is ${rms.toFixed(2)} A`);

    const unmoved = before.filter((a) => a.name === "CA" && a.chain === "A" && inFramework(a.resseq))
      .map((a) => distance(a.xyz, ref.get(a.resseq)));
    assert.ok(Math.min(...unmoved) > 5 || Math.max(...unmoved) > 20, "it started in another frame");
  });

  test("reports the fit it made", () => {
    assert.ok(result.pairs >= 60 && result.kept <= result.pairs);
    assert.ok(result.rmsd < 1.5);
  });

  test("moves the structure as a rigid body and changes nothing else", () => {
    assert.equal(after.length, before.length);
    for (const [i, a] of after.entries()) {
      assert.equal(`${a.name}${a.chain}${a.resseq}${a.rest}`,
        `${before[i].name}${before[i].chain}${before[i].resseq}${before[i].rest}`);
    }
    // Peptide to alpha chain: a distance across chains, which only a rigid
    // move of the whole complex leaves alone.
    const pairs = [[10, 2300], [500, 2900], [1200, 3000]];
    for (const [i, j] of pairs) {
      assert.ok(Math.abs(distance(before[i].xyz, before[j].xyz) - distance(after[i].xyz, after[j].xyz)) < 0.01);
    }
  });

  test("refuses a chain it cannot match, rather than returning the old frame", async () => {
    await assert.rejects(alignToStandardFrame(prediction, { referencePdb: reference, chain: "Z" }), /No such chain/);
  });
});

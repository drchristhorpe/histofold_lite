import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { sceneFor, residuesOf, plddtRuns, cssToHex, CHAIN_COLOURS } from "../src/viewer.js";
import { rampColour, plddtColour, PAE_RAMP } from "../src/charts.js";

const pdb = await readFile(fileURLToPath(new URL("../testpage_data/hla_b_57_03__lsspvtksw.pdb", import.meta.url)), "utf8");

const colourNodes = (scene) => {
  const found = [];
  const walk = (node) => { if (node.kind === "color") found.push(node); node.children?.forEach(walk); };
  walk(scene.root);
  return found;
};

describe("colouring the structure", () => {
  const residues = residuesOf(pdb, Array.from({ length: 382 }, (_, i) => (i < 100 ? 95 : i < 200 ? 75 : i < 300 ? 55 : 30)));

  test("reads the residues in file order, three chains", () => {
    assert.equal(residues.length, 382);
    assert.deepEqual([residues[0].chain, residues[0].number], ["A", 1]);
    assert.deepEqual([residues[273].chain, residues[273].number], ["A", 274]);
    assert.deepEqual([residues.at(-1).chain, residues.at(-1).number], ["C", 9]);
  });

  test("groups residues of one band into runs, and never across a chain", () => {
    const runs = plddtRuns(residues);
    assert.ok(runs.length < 20, `${runs.length} runs, not one per residue`);
    assert.deepEqual(runs.slice(0, 4).map((r) => [r.chain, r.begin, r.end, r.colour]), [
      ["A", 1, 100, "#0053d6"], ["A", 101, 200, "#65cbf3"], ["A", 201, 274, "#ffdb13"], ["B", 1, 26, "#ffdb13"],
    ]);
    assert.ok(runs.every((r) => r.begin <= r.end));
    assert.equal(runs.reduce((sum, r) => sum + r.end - r.begin + 1, 0), 382, "every residue is in exactly one run");
  });

  test("by chain, each chain has one colour and no selectors", () => {
    const nodes = colourNodes(sceneFor("blob:x", "#ffffff", { colouring: "chain", residues }));
    assert.deepEqual([...new Set(nodes.map((n) => n.params.color))].sort(), Object.values(CHAIN_COLOURS).sort());
    assert.ok(nodes.every((n) => n.params.selector === undefined));
  });

  test("by pLDDT, the colours are the bands and select residue ranges", () => {
    const nodes = colourNodes(sceneFor("blob:x", "#ffffff", { colouring: "plddt", residues }));
    assert.ok(nodes.every((n) => n.params.selector?.beg_auth_seq_id <= n.params.selector.end_auth_seq_id));
    assert.deepEqual([...new Set(nodes.map((n) => n.params.color))].sort(),
      ["#0053d6", "#65cbf3", "#ffdb13", "#ff7d45"].sort());
  });

  test("by pLDDT with no numbers falls back to the chain colours", () => {
    const nodes = colourNodes(sceneFor("blob:x", "#ffffff", { colouring: "plddt", residues: [] }));
    assert.deepEqual([...new Set(nodes.map((n) => n.params.color))].sort(), Object.values(CHAIN_COLOURS).sort());
  });

  test("the canvas colour is hex, which is all MolViewSpec reads", () => {
    assert.equal(cssToHex("rgb(12, 9, 38)"), "#0c0926");
    assert.equal(cssToHex("rgba(255, 255, 255, 0)"), "#ffffff");
  });
});

describe("chart colours", () => {
  test("AlphaFold's bands", () => {
    assert.deepEqual([95, 90, 80, 70, 60, 50, 10].map(plddtColour),
      ["#0053d6", "#0053d6", "#65cbf3", "#65cbf3", "#ffdb13", "#ffdb13", "#ff7d45"]);
  });

  test("the ramp runs end to end and clamps", () => {
    assert.deepEqual(rampColour(PAE_RAMP, 0), [0, 0x44, 0x1b]);
    assert.deepEqual(rampColour(PAE_RAMP, 1), [0xe5, 0xf5, 0xe0]);
    assert.deepEqual(rampColour(PAE_RAMP, -3), rampColour(PAE_RAMP, 0));
    assert.deepEqual(rampColour(PAE_RAMP, 7), rampColour(PAE_RAMP, 1));
  });
});

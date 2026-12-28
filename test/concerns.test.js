import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { clashConcerns, isClash, rate } from "../src/concerns.js";

const row = (from, to, distance, bonds = ["vdw_clash"], atoms = ["CA", "CB"]) => ({
  type: "atom-atom", from_chain: from[0], from_residue: from[1], from_atom: atoms[0], from_aa: "LEU",
  to_chain: to[0], to_residue: to[1], to_atom: atoms[1], to_aa: "MET", distance, bond_types: bonds,
});

describe("which close contacts are clashes", () => {
  test("a vdW overlap is one", () => assert.ok(isClash(row(["A", 1], ["A", 9], 2.9))));
  test("a contact the engine does not call an overlap is not", () => assert.ok(!isClash(row(["A", 1], ["A", 9], 3.4, ["vdw"]))));
  test("an H-bond or salt bridge is excused", () => {
    assert.ok(!isClash(row(["A", 1], ["A", 9], 2.9, ["hbond", "polar", "vdw_clash"])));
    assert.ok(!isClash(row(["A", 1], ["A", 9], 3.0, ["ionic", "polar", "vdw_clash"])));
  });
  test("unless it is closer than any real bond", () => {
    assert.ok(isClash(row(["A", 75], ["A", 19], 1.87, ["ionic", "polar", "vdw_clash"])));
  });
});

describe("residues with more clashes than the average one", () => {
  const rows = [
    row(["A", 5], ["A", 20], 2.8, ["vdw_clash"], ["CA", "CB"]),
    row(["A", 20], ["A", 5], 2.8, ["vdw_clash"], ["CB", "CA"]),      // the same pair, from the other side
    row(["A", 5], ["C", 3], 2.9, ["vdw_clash"], ["CD1", "CG"]),
    row(["C", 3], ["A", 5], 3.0, ["vdw_clash"], ["CG", "CD2"]),
    row(["A", 7], ["A", 30], 3.1, ["vdw_clash"], ["CA", "CA"]),
    row(["A", 8], ["A", 31], 3.1, ["hbond", "vdw_clash"], ["N", "O"]),  // excused
  ];
  const plddt = { A5: 40, A20: 90, C3: 75, A7: 60, A30: 85 };
  const found = clashConcerns(rows, (chain, number) => plddt[`${chain}${number}`]);

  test("a pair seen from both sides counts once, and excused pairs not at all", () => {
    assert.equal(found.pairs, 4);
  });

  test("each clash belongs to the residue with the poorer pLDDT only", () => {
    // owners: A5 (3: with A20, C3 twice), A7 (1)
    assert.equal(found.clashing, 2);
    assert.equal(found.average, 2);
    assert.deepEqual(found.flagged.map((f) => [f.chain, f.number, f.clashes, f.plddt]), [["A", 5, 3, 40]]);
    const [flag] = found.flagged;
    assert.equal(flag.closest, 2.8);
    assert.deepEqual(flag.partners.map((p) => [p.chain, p.number, p.clashes]), [["C", 3, 2], ["A", 20, 1]]);
    assert.ok(flag.partners.every((p) => p.plddt === undefined), "partners carry no pLDDT");
  });

  test("the counts add up to the clashes", () => {
    const all = clashConcerns(rows, (chain, number) => plddt[`${chain}${number}`]);
    assert.equal(all.average * all.clashing, all.pairs);
  });

  test("nothing clashing, nothing flagged", () => {
    assert.deepEqual(clashConcerns([]), { pairs: 0, clashing: 0, average: 0, closest: Infinity, flagged: [] });
  });

  test("flagged residues are listed most clashes first, then lowest pLDDT, with how many times the average", () => {
    const pair = (a, b, atoms) => row(["A", a], ["B", b], 3, ["vdw_clash"], atoms);
    const list = clashConcerns([
      pair(1, 2, ["C1", "C2"]), pair(1, 3, ["C3", "C4"]), pair(1, 4, ["C3", "C5"]), pair(1, 5, ["C3", "C6"]),
      pair(4, 5, ["C5", "C6"]), pair(4, 6, ["C7", "C8"]), pair(4, 7, ["C7", "C9"]),
      pair(6, 7, ["C5", "C1"]), pair(6, 8, ["C7", "C1"]), pair(6, 9, ["C7", "C2"]),
      pair(9, 10, ["C9", "C0"]),
    ], (chain, number) => (chain === "A" ? { 1: 80, 4: 30, 6: 20, 9: 50 }[number] : 95));
    // owners have 4, 3, 3 and 1 clashes: average 2.75
    assert.deepEqual(list.flagged.map((f) => f.number), [1, 6, 4]);
    assert.equal(list.flagged[0].severity, 4 / 2.75);
  });
});

describe("the traffic light", () => {
  test("few clashes for the size is green, some amber, many red", () => {
    assert.equal(rate({ pairs: 0 }, 380), "green");
    assert.equal(rate({ pairs: 20, closest: 2.9 }, 380), "green");
    assert.equal(rate({ pairs: 60, closest: 2.9 }, 380), "amber");
    assert.equal(rate({ pairs: 194, closest: 2.9 }, 382), "red");
  });
  test("one near-overlap is red whatever else", () => {
    assert.equal(rate({ pairs: 1, closest: 1.5 }, 380), "red");
  });
});

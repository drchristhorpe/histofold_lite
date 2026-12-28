import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { summarise, bondCounts, describeCell, toCsv, stepFor, pairKey, residueKey } from "../src/interactions.js";

const row = (fromResidue, toChain, toResidue, bonds, distance = 3.5, type = "atom-atom") => ({
  type, from_chain: "C", from_residue: fromResidue, from_atom: "N", from_aa: "LEU",
  to_chain: toChain, to_residue: toResidue, to_atom: "CA", to_aa: "MET", distance, bond_types: bonds,
});
const rows = [
  row(1, "A", 5, ["proximal"], 4.8),
  row(1, "A", 5, ["hbond", "polar"], 2.9),
  row(1, "A", 5, ["hydrophobic"], 3.9),
  row(2, "A", 7, ["hydrophobic"], 4.1),
  row(2, "B", 3, ["ionic"], 3.2),
  row(9, "A", 5, ["proximal"], 4.9, "group-group"),
];
const queryResidues = [1, 2, 9].map((resnum) => ({ chain: "C", resnum, resname: "LEU" }));

describe("grouping interactions by residue pair", () => {
  const summary = summarise(rows);

  test("one cell for each peptide residue and partner residue in contact", () => {
    assert.equal(summary.cells.size, 4);
    assert.equal(summary.rows.length, 6);
    assert.equal(summary.max, 3);
  });

  test("counts, closest distance, and bond types per cell", () => {
    const cell = summary.cells.get(`${residueKey("C", 1)}|${residueKey("A", 5)}`);
    assert.equal(cell.n, 3);
    assert.equal(cell.atom, 3);
    assert.equal(cell.min, 2.9);
    assert.deepEqual(cell.types, { proximal: 1, hbond: 1, polar: 1, hydrophobic: 1 });
    const group = summary.cells.get(`${residueKey("C", 9)}|${residueKey("A", 5)}`);
    assert.equal(group.atom, 0, "a group contact is not an atom-atom one");
  });

  test("columns run chain by chain, then by residue number", () => {
    assert.deepEqual(summary.columns.map((c) => `${c.chain}${c.resnum}`), ["A5", "A7", "B3"]);
  });

  test("filtering keeps only rows of that bond type, and drops cells that empty", () => {
    const hydrophobic = summarise(rows, "hydrophobic");
    assert.equal(hydrophobic.rows.length, 2);
    assert.equal(hydrophobic.cells.size, 2);
    assert.deepEqual(hydrophobic.columns.map((c) => c.resnum), [5, 7]);
    assert.equal(summarise(rows, "ionic").columns.length, 1);
    assert.equal(summarise(rows, "xbond").columns.length, 0);
    assert.equal(summarise(rows, "xbond").max, 0);
  });

  test("a row's pair key is the cell it falls in", () => {
    for (const r of rows) assert.ok(summary.cells.has(pairKey(r)));
  });
});

describe("bond types and descriptions", () => {
  test("counts every type once per row, most specific first", () => {
    assert.deepEqual(bondCounts(rows), [
      ["hbond", 1], ["ionic", 1], ["polar", 1], ["hydrophobic", 2], ["proximal", 2],
    ]);
  });

  test("a cell is described by its residues, counts and bond types", () => {
    const summary = summarise(rows);
    const cell = summary.cells.get(`${residueKey("C", 1)}|${residueKey("A", 5)}`);
    const text = describeCell(cell, queryResidues, summary.columns, { A: "\u03b1" });
    assert.equal(text.title, "L1 \u2192 \u03b1 M5");
    assert.equal(text.detail, "3 interactions, 3 atom\u2013atom; closest 2.90 \u00c5");
    assert.match(text.types, /H-bond 1/);
  });

  test("shades run from the palest to the darkest, and a lone count is the darkest", () => {
    assert.equal(stepFor(1, 10), 1);
    assert.equal(stepFor(10, 10), 7);
    assert.equal(stepFor(1, 1), 7);
    assert.ok(stepFor(5, 10) > 1 && stepFor(5, 10) < 7);
  });
});

describe("CSV", () => {
  test("the CLI's columns, bond types joined, awkward values quoted", () => {
    const csv = toCsv([{ ...row(1, "A", 5, ["hbond", "polar"]), from_atom: 'N"x,y' }]);
    const [header, line] = csv.trim().split("\n");
    assert.equal(header, "type,from_chain,from_residue,from_atom,from_aa,to_chain,to_residue,to_atom,to_aa,distance,bond_types");
    assert.equal(line, 'atom-atom,C,1,"N""x,y",LEU,A,5,CA,MET,3.5,hbond;polar');
  });
});

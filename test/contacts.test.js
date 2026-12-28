import { test, describe } from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { contactsFromPdb } from "../src/contacts.js";

const atom = (serial, name, resname, chain, seq, x) =>
  `ATOM  ${String(serial).padStart(5)}  ${name.padEnd(3)} ${resname} ${chain}${String(seq).padStart(4)}    `
  + `${x.toFixed(3).padStart(8)}${(0).toFixed(3).padStart(8)}${(0).toFixed(3).padStart(8)}  1.00 90.00           C`;

describe("a contact map read off a structure", () => {
  // Three residues on a line: 1 and 2 are 5 A apart, 3 is 12 A from 2 and 17 A from 1.
  // Residue 1 is a glycine, with a C-alpha only; the others have both atoms, the
  // C-alpha deliberately far from where the C-beta is, so the wrong atom shows.
  const pdb = [
    atom(1, "CA", "GLY", "A", 1, 0),
    atom(2, "CA", "ALA", "A", 2, 100), atom(3, "CB", "ALA", "A", 2, 5),
    atom(4, "CA", "ALA", "A", 3, 100), atom(5, "CB", "ALA", "A", 3, 17),
    "END",
  ].join("\n");
  const map = contactsFromPdb(pdb);
  const at = (i, j) => map.data[i * map.n + j];

  test("one cell per residue pair, marked as read off the structure", () => {
    assert.equal(map.n, 3);
    assert.equal(map.data.length, 9);
    assert.equal(map.source, "structure");
  });

  test("uses the C-beta, and the C-alpha for glycine", () => {
    assert.equal(at(0, 1), 255, "glycine C-alpha to a C-beta 5 A away");
    assert.equal(at(1, 2), 0, "12 A apart, though the C-alphas are 0 A apart");
    assert.equal(at(0, 2), 0);
  });

  test("is symmetric, and every residue touches itself", () => {
    for (let i = 0; i < 3; i += 1) {
      assert.equal(at(i, i), 255);
      for (let j = 0; j < 3; j += 1) assert.equal(at(i, j), at(j, i));
    }
  });

  test("the cutoff is inclusive and can be moved", () => {
    assert.equal(contactsFromPdb(pdb, 4.9).data[1], 0);
    assert.equal(contactsFromPdb(pdb, 5).data[1], 255);
  });

  test("a PDB with no residues gives no map", () => {
    assert.equal(contactsFromPdb("REMARK nothing\nEND"), undefined);
  });

  test("on a real prediction: one row per residue, neighbours in contact, mostly empty", async () => {
    const real = await readFile(fileURLToPath(new URL("../testpage_data/hla_b_57_03__lsspvtksw.pdb", import.meta.url)), "utf8");
    const { data, n } = contactsFromPdb(real);
    assert.equal(n, 382);
    for (let i = 0; i + 1 < n; i += 1) {
      if (i === 273 || i === 372) continue; // the last residue of a chain and the first of the next
      assert.equal(data[i * n + i + 1], 255, `residue ${i + 1} touches the next`);
    }
    const filled = data.reduce((sum, v) => sum + (v === 255 ? 1 : 0), 0) / (n * n);
    assert.ok(filled > 0.02 && filled < 0.2, `${(100 * filled).toFixed(1)}% of pairs in contact`);
  });
});

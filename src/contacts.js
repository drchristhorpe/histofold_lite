/**
 * A contact map read off a structure.
 *
 * LocalFold can draw the model's own contact map - the distogram head's
 * probability that two residues are close - but only for weights that carry the
 * head, and the multimer bundle it ships has none (its manifest has no
 * `distogramHead`, which the monomer's does). Folding a pMHC is always a
 * multimer, so the page falls back to this: residues are in contact where their
 * C-beta atoms (C-alpha for glycine) are within 8 A in the predicted structure.
 *
 * It is a different thing and the page says so. A distogram probability is the
 * model's belief before it commits to a structure; this is what the committed
 * structure does, so it is 0 or 1 and says nothing the structure does not.
 */

/** The distance, in Angstroms, under which two residues are in contact. */
export const CONTACT_DISTANCE = 8;

/**
 * @param {string} pdb a single-model PDB
 * @returns {{data: Uint8Array, n: number, vmin: number, vmax: number, source: "structure"} | undefined}
 *   bytes, row-major, 255 for a contact and 0 for none; undefined for a PDB with no residues
 */
export function contactsFromPdb(pdb, cutoff = CONTACT_DISTANCE) {
  const keys = [];
  const points = new Map();
  for (const line of pdb.split("\n")) {
    if (!line.startsWith("ATOM")) continue;
    const name = line.slice(12, 16).trim();
    if (name !== "CA" && name !== "CB") continue;
    const key = `${line[21]}${line.slice(22, 27)}`;
    const xyz = [30, 38, 46].map((at) => Number(line.slice(at, at + 8)));
    if (!points.has(key)) keys.push(key);
    // C-beta where there is one, otherwise (glycine) the C-alpha that came first.
    if (name === "CB" || !points.has(key)) points.set(key, xyz);
  }
  const n = keys.length;
  if (n === 0) return undefined;
  const data = new Uint8Array(n * n);
  for (let row = 0; row < n; row += 1) {
    const a = points.get(keys[row]);
    for (let column = row; column < n; column += 1) {
      const b = points.get(keys[column]);
      const near = Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) <= cutoff;
      data[row * n + column] = near ? 255 : 0;
      data[column * n + row] = near ? 255 : 0;
    }
  }
  return { data, n, vmin: 0, vmax: 1, source: "structure" };
}

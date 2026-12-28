/**
 * Where a predicted structure has more van der Waals clashes than is usual for
 * it, and how much to trust the positions involved.
 *
 * The rows come from the vendored contacts engine (contacts-engine.js
 * structureClashes): every atom pair that PDBe Arpeggio calls a `vdw_clash`,
 * which is a non-bonded heavy-atom pair closer than the sum of its van der Waals
 * radii. This turns those rows into a short list.
 */

/** Close contacts that are expected: an H-bond or a salt bridge sits inside the radii sum. */
const EXPECTED = ["hbond", "weak_hbond", "ionic", "polar", "weak_polar", "carbonyl", "metal_complex"];

/**
 * Below this no hydrogen bond or salt bridge is real (the closest N...O in
 * crystal structures is about 2.5 A), so a pair that close is a clash whatever
 * else it is called.
 */
export const IMPOSSIBLY_CLOSE = 2.5;

/** Whether a `vdw_clash` row is a clash worth counting, or just a close polar contact. */
export function isClash(row) {
  if (!row.bond_types.includes("vdw_clash")) return false;
  if (row.distance < IMPOSSIBLY_CLOSE) return true;
  return !row.bond_types.some((type) => EXPECTED.includes(type));
}

const residueId = (chain, number) => `${chain}\u0001${number}`;

/**
 * Each clash is one atom pair, and is counted once whichever side it was
 * reported from. It is also owned by one residue only - the one whose position
 * is the less certain, since that is the one to doubt - and the other residue is
 * just what it clashes with. So the counts add up to the number of clashes, and
 * the list can be read from the least trustworthy position down.
 *
 * @param {object[]} rows the engine's rows
 * @param {(chain: string, number: number) => number | undefined} plddtOf
 * @returns {{
 *   pairs: number,
 *   clashing: number,
 *   average: number,
 *   closest: number,
 *   flagged: {chain: string, number: number, resname: string, clashes: number, closest: number,
 *     plddt: number | undefined, severity: number,
 *     partners: {chain: string, number: number, resname: string, clashes: number}[]}[],
 * }}
 *   `pairs` is the distinct clashing atom pairs, `clashing` the residues that own
 *   any, `average` the mean owned by one of those, and `flagged` those with more
 *   than it, most clashes first, each with its `severity`: how many times the average
 */
export function clashConcerns(rows, plddtOf = () => undefined) {
  const seen = new Set();
  let closest = Infinity;
  const owners = new Map();

  for (const row of rows) {
    if (!isClash(row)) continue;
    const from = `${row.from_chain}${row.from_residue}:${row.from_atom}`;
    const to = `${row.to_chain}${row.to_residue}:${row.to_atom}`;
    const key = from < to ? `${from}|${to}` : `${to}|${from}`;
    if (seen.has(key)) continue;
    seen.add(key);
    closest = Math.min(closest, row.distance);

    const ends = [
      { chain: row.from_chain, number: row.from_residue, resname: row.from_aa },
      { chain: row.to_chain, number: row.to_residue, resname: row.to_aa },
    ].map((end) => ({ ...end, plddt: plddtOf(end.chain, end.number) }));
    // The lower pLDDT owns it; a tie, or no numbers, goes to the earlier residue.
    ends.sort((p, q) => (p.plddt ?? 100) - (q.plddt ?? 100)
      || p.chain.localeCompare(q.chain) || p.number - q.number);
    const [own, other] = ends;

    const id = residueId(own.chain, own.number);
    let entry = owners.get(id);
    if (entry === undefined) {
      entry = { ...own, clashes: 0, closest: Infinity, partners: new Map() };
      owners.set(id, entry);
    }
    entry.clashes += 1;
    entry.closest = Math.min(entry.closest, row.distance);
    const partnerId = residueId(other.chain, other.number);
    const partner = entry.partners.get(partnerId)
      ?? { chain: other.chain, number: other.number, resname: other.resname, clashes: 0 };
    partner.clashes += 1;
    entry.partners.set(partnerId, partner);
  }

  const clashing = owners.size;
  const average = clashing === 0 ? 0 : seen.size / clashing;
  const flagged = [...owners.values()]
    .filter((entry) => entry.clashes > average)
    .map((entry) => ({
      ...entry,
      partners: [...entry.partners.values()]
        .sort((p, q) => q.clashes - p.clashes || p.chain.localeCompare(q.chain) || p.number - q.number),
    }))
    // Most clashes first. Ordering by pLDDT would put the chain ends at the top,
    // which are poorly predicted and clash with little, ahead of what is worth a look.
    .map((entry) => ({ ...entry, severity: entry.clashes / average }))
    .sort((p, q) => q.clashes - p.clashes || (p.plddt ?? 100) - (q.plddt ?? 100) || p.number - q.number);
  return { pairs: seen.size, clashing, average, closest, flagged };
}

/** Pairs per residue under which a structure rates green, and over which red. */
export const RATING_LIMITS = { green: 0.1, red: 0.3 };
/** Any clash closer than this is red whatever the count: atoms nearly on top of each other. */
export const SEVERE = 2.0;

/**
 * A traffic light for the whole structure, from how many clashes it has for its
 * size, and whether any is severe. The limits are rules of thumb, not a standard.
 * @param {{pairs: number, closest?: number}} found clashConcerns's result
 * @param {number} residues how many residues the structure has
 * @returns {"green" | "amber" | "red"}
 */
export function rate({ pairs, closest = Infinity }, residues) {
  const density = residues > 0 ? pairs / residues : 0;
  if (closest < SEVERE || density >= RATING_LIMITS.red) return "red";
  return density >= RATING_LIMITS.green ? "amber" : "green";
}

/**
 * Bond-typed contacts from the
 * vendored histo_contacts_lite engine (vendor/histo-contacts) running in a
 * worker on Pyodide. This is the main-thread side: it starts the worker on first
 * use, keeps it, and turns a PDB into the engine's rows - the peptide's
 * interactions, or every van der Waals clash in the structure.
 *
 * The engine is a port of PDBe Arpeggio, so each row is one atom-atom (or
 * group) contact with its Arpeggio bond types: hbond, ionic, hydrophobic, vdw,
 * polar and so on. The result is the CLI's `--output` JSON, row for row.
 */

let worker = null;
let counter = 0;
const pending = new Map();

function ask(message) {
  return new Promise((resolve, reject) => {
    const id = ++counter;
    pending.set(id, { resolve, reject });
    start().postMessage({ id, ...message });
  });
}

function start() {
  if (worker !== null) return worker;
  worker = new Worker(new URL("./contacts-worker.js", import.meta.url), { type: "module" });
  worker.onmessage = ({ data: { id, ok, result, error } }) => {
    const waiting = pending.get(id);
    pending.delete(id);
    if (ok) waiting?.resolve(result);
    else waiting?.reject(new Error(error));
  };
  worker.onerror = (event) => {
    const error = new Error(`The contacts engine failed to start: ${event.message ?? "unknown error"}`);
    for (const { reject } of pending.values()) reject(error);
    pending.clear();
    worker.terminate();
    worker = null;
  };
  return worker;
}

/**
 * The interactions of one selection with the chains around it.
 *
 * @param {string} pdb
 * @param {object} [options]
 * @param {string} [options.query] the peptide chain
 * @param {string[]} [options.target] the chains it is measured against
 * @param {number} [options.distance] cutoff in Angstroms
 * @returns {Promise<{rows: object[], query_residues: {chain: string, resnum: number, resname: string}[],
 *   seconds: number, info: {has_hydrogens: boolean, untyped_residues: string[]}}>}
 */
export function peptideContacts(pdb, { query = "C", target = ["A", "B"], distance = 5 } = {}) {
  return ask({ op: "contacts", text: pdb, filename: "prediction.pdb", query, target, distance });
}

/**
 * Every van der Waals clash between any two residues, each as the engine's row
 * (a pair found from both sides is in there twice - see concerns.js).
 *
 * @param {string} pdb
 * @param {{distance?: number}} [options] a clash is closer than the atoms' radii
 *   sum, at most about 3.6 A, so the default cutoff loses none
 * @returns {Promise<{rows: object[], residues: number, info: object}>}
 */
export function structureClashes(pdb, { distance = 3.6 } = {}) {
  return ask({ op: "clashes", text: pdb, filename: "prediction.pdb", distance });
}

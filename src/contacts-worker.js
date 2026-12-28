/* Module Web Worker: Pyodide + numpy + the vendored histo_contacts_lite engine,
 * answering bond-typed contact requests so the page stays responsive.
 *
 * Pyodide is the copy vendored for the Amber relax, not a CDN's, so this loads
 * from this origin and works offline. */

const PYODIDE = new URL("../vendor/openmm-relax/pyodide/", import.meta.url).href;
const ENGINE = new URL("../vendor/histo-contacts/histo_contacts_lite/", import.meta.url).href;
const FILES = ["__init__.py", "engine.py", "selectors.py", "structure.py", "tables.py", "webapi.py"];

let ready = null;

async function boot() {
  const { loadPyodide } = await import(`${PYODIDE}pyodide.mjs`);
  const py = await loadPyodide({ indexURL: PYODIDE });
  await py.loadPackage("numpy");
  py.FS.mkdirTree("/lib/hcl/histo_contacts_lite");
  for (const file of FILES) {
    const response = await fetch(ENGINE + file);
    if (!response.ok) throw new Error(`Could not fetch ${ENGINE}${file}: ${response.status}`);
    py.FS.writeFile(`/lib/hcl/histo_contacts_lite/${file}`, await response.text());
  }
  py.runPython(`import sys; sys.path.insert(0, "/lib/hcl"); import histo_contacts_lite.webapi as webapi`);
  return py;
}

/** The residues of a PDB in file order, as [chain, number], from its alpha-carbons. */
export function residuesOf(text) {
  const found = [];
  for (const line of text.split("\n")) {
    if (line.startsWith("ATOM") && line.slice(12, 16).trim() === "CA") found.push([line[21], Number(line.slice(22, 26))]);
  }
  return found;
}

/** Residues as the engine's selector: runs of consecutive numbers become ranges. */
export function selectorFor(residues) {
  const tokens = [];
  for (let i = 0; i < residues.length;) {
    const [chain, first] = residues[i];
    let last = first;
    let j = i + 1;
    while (j < residues.length && residues[j][0] === chain && residues[j][1] === last + 1) { last += 1; j += 1; }
    tokens.push(first === last ? `${chain}:${first}` : `${chain}:${first}-${last}`);
    i = j;
  }
  return tokens.join(",");
}

const run = (py, args) => {
  py.globals.set("_run_json", JSON.stringify(args));
  return JSON.parse(py.runPython("webapi.run(_run_json)"));
};

/**
 * Every van der Waals clash in the structure.
 *
 * 🔴 THE ENGINE COMPARES A SELECTION WITH THE ATOMS OUTSIDE IT, as Arpeggio does,
 * so no single run sees two residues that are both in the selection. A pair of
 * residues is therefore only seen when exactly one of them is selected. Giving
 * every residue its position number and running once per bit of it - the
 * residues whose bit is set, against the rest - puts any two residues on
 * opposite sides in at least one run, because two different numbers differ in
 * some bit. Nine runs cover 512 residues, and each clash is found from both
 * sides in some of them, so the caller de-duplicates.
 */
function clashes(py, { text, distance }) {
  const residues = residuesOf(text);
  const chains = [...new Set(residues.map(([chain]) => chain))];
  const found = [];
  const bits = Math.max(1, Math.ceil(Math.log2(residues.length + 1)));
  for (let bit = 0; bit < bits; bit += 1) {
    const picked = residues.filter((_, index) => (index >> bit) & 1);
    if (picked.length === 0) continue;
    const { rows } = run(py, { query: selectorFor(picked), target: chains, distance });
    for (const row of rows) if (row.bond_types.includes("vdw_clash")) found.push(row);
  }
  return { rows: found, residues: residues.length };
}

self.onmessage = async ({ data: { id, op = "contacts", text, filename, query, target, distance } }) => {
  try {
    // A failed boot is forgotten, so the next request tries again; a Python error is not a failed boot.
    ready ??= boot().catch((error) => { ready = null; throw error; });
    const py = await ready;
    py.globals.set("_load_json", JSON.stringify({ text, filename }));
    const info = JSON.parse(py.runPython("webapi.load(_load_json)"));
    const result = op === "clashes"
      ? clashes(py, { text, distance })
      : run(py, { query, target, distance });
    self.postMessage({ id, ok: true, result: { ...result, info } });
  } catch (error) {
    // The Python exception's last line is the message; the traceback is for the console.
    const message = String(error?.message ?? error);
    console.error(message);
    self.postMessage({ id, ok: false, error: message.trim().split("\n").at(-1) || message });
  }
};

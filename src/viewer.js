/**
 * The structure viewer: Mol* (vendor/molstar), one instance for the page.
 *
 * Mol* is 5 MB of script, so it is loaded the first time a structure is shown
 * and not with the page - a reader who only sets up an alignment never pays for
 * it. It is served from this origin; nothing is fetched from a CDN, and the
 * structure never leaves the browser.
 *
 * The scene is written as MolViewSpec rather than driven through Mol*'s plugin
 * API: the chains are selected and coloured declaratively, which is a few lines
 * of data where the plugin API is a page of builders, and it does not reach into
 * Mol*'s internals. The colours are the page's own chain key (and histo.fyi's):
 * MHC alpha chain, beta-2 microglobulin and peptide.
 */

const SCRIPT = new URL("../vendor/molstar/molstar.js", import.meta.url).href;
const STYLE = new URL("../vendor/molstar/molstar.css", import.meta.url).href;

/** ColorBrewer Dark2, as histo.fyi draws the three chains. */
export const CHAIN_COLOURS = Object.freeze({ A: "#1b9e77", B: "#d95f02", C: "#7570b3" });

/** AlphaFold's pLDDT bands, which are also the key beside the plots. */
const PLDDT_COLOURS = [[90, "#0053d6"], [70, "#65cbf3"], [50, "#ffdb13"], [-Infinity, "#ff7d45"]];
const plddtColour = (value) => PLDDT_COLOURS.find(([min]) => value >= min)[1];

/**
 * The alpha-carbons of a PDB in file order: chain, residue number, and the
 * pLDDT that goes with each, which is the n-th number of `plddt`.
 */
export function residuesOf(pdb, plddt) {
  const residues = [];
  for (const line of pdb.split("\n")) {
    if (!line.startsWith("ATOM") || line.slice(12, 16).trim() !== "CA") continue;
    residues.push({ chain: line[21], number: Number(line.slice(22, 26)), plddt: plddt?.[residues.length] });
  }
  return residues;
}

/**
 * Runs of residues in one chain that share a pLDDT band, as the ranges a
 * MolViewSpec colour can select: a few dozen nodes where one per residue would
 * be hundreds.
 */
export function plddtRuns(residues) {
  const runs = [];
  for (const { chain, number, plddt } of residues) {
    if (!Number.isFinite(plddt)) continue;
    const colour = plddtColour(plddt);
    const last = runs.at(-1);
    if (last !== undefined && last.chain === chain && last.colour === colour && last.end + 1 === number) last.end = number;
    else runs.push({ chain, colour, begin: number, end: number });
  }
  return runs;
}

let loading = null;
function loadMolstar() {
  loading ??= new Promise((resolve, reject) => {
    const style = document.createElement("link");
    style.rel = "stylesheet";
    style.href = STYLE;
    const script = document.createElement("script");
    script.src = SCRIPT;
    script.onload = () => resolve(globalThis.molstar);
    script.onerror = () => { loading = null; reject(new Error("Mol* did not load")); };
    document.head.append(style, script);
  });
  return loading;
}

/** "rgb(12, 9, 38)" -> "#0c0926": MolViewSpec takes names and hex, not rgb(). */
export function cssToHex(colour) {
  const channels = /^rgba?\(\s*(\d+)[\s,]+(\d+)[\s,]+(\d+)/.exec(colour);
  if (channels === null) return "#ffffff";
  return `#${channels.slice(1, 4).map((c) => Number(c).toString(16).padStart(2, "0")).join("")}`;
}

let viewer = null;
let host = null;
let shown = null; // what is on screen, so the colouring can change without being told it again

/**
 * The scene for one pMHC: cartoon for every chain, and the peptide's side
 * chains as sticks, because they are what the groove is read for.
 *
 * @param {string} url where Mol* can read the PDB
 * @param {string} background a hex colour, so the canvas matches the page
 * @param {{colouring?: "chain" | "plddt", residues?: {chain: string, number: number, plddt?: number}[],
}} [options]
 *   "plddt" needs `residues` to carry the numbers; without them it is "chain"
 */
export function sceneFor(url, background, { colouring = "chain", residues = [] } = {}) {
  const runs = colouring === "plddt" ? plddtRuns(residues) : [];
  const byConfidence = runs.length > 0;
  const colours = (id) => (byConfidence
    ? runs.filter((run) => run.chain === id).map((run) => ({
      kind: "color",
      params: {
        color: run.colour,
        selector: { auth_asym_id: id, beg_auth_seq_id: run.begin, end_auth_seq_id: run.end },
      },
    }))
    : [{ kind: "color", params: { color: CHAIN_COLOURS[id] } }]);
  const chain = (id, ...representations) => ({
    kind: "component",
    params: { selector: { auth_asym_id: id } },
    children: representations.map(([type, extra]) => ({
      kind: "representation",
      params: { type, ...extra },
      children: colours(id),
    })),
  });
  return {
    metadata: { version: "1" },
    root: {
      kind: "root",
      children: [
        { kind: "canvas", params: { background_color: background } },
        {
          kind: "download",
          params: { url },
          children: [{
            kind: "parse",
            params: { format: "pdb" },
            children: [{
              kind: "structure",
              params: { type: "model" },
              children: [
                chain("A", ["cartoon"]),
                chain("B", ["cartoon"]),
                chain("C", ["cartoon"], ["ball_and_stick"]),
              ],
            }],
          }],
        },
      ],
    },
  };
}

/**
 * Show a PDB in the container, replacing whatever was there.
 *
 * @param {HTMLElement} container
 * @param {string} pdb
 * @param {object} [options]
 * @param {"chain" | "plddt"} [options.colouring]
 * @param {ArrayLike<number>} [options.plddt] one number per residue, in file order
 * @param {boolean} [options.keepCamera] leave the view where the reader put it
 * @throws if Mol* cannot be loaded or started - the caller decides what the
 *   page does without a picture
 */
export async function showStructure(container, pdb, { colouring = "chain", plddt, keepCamera = false } = {}) {
  const molstar = await loadMolstar();
  // The viewer is bound to the element it was made in, so a different
  // container means a new viewer.
  if (viewer === null || host !== container) {
    viewer?.dispose?.();
    container.replaceChildren();
    viewer = await molstar.Viewer.create(container, {
      layoutIsExpanded: false,
      layoutShowControls: false,
      layoutShowRemoteState: false,
      layoutShowSequence: false,
      layoutShowLog: false,
      layoutShowLeftPanel: false,
      viewportShowExpand: false,
      viewportShowSelectionMode: false,
      viewportShowAnimation: false,
    });
    host = container;
    keepCamera = false;
  }
  const residues = residuesOf(pdb, plddt);
  const url = URL.createObjectURL(new Blob([pdb], { type: "chemical/x-pdb" }));
  try {
    const scene = sceneFor(url, cssToHex(getComputedStyle(container).backgroundColor), { colouring, residues });
    // `keepCamera` is Mol*'s own: the scene is replaced and the view is not
    // touched, so a recolour does not move what the reader is looking at.
    await viewer.loadMvsData(JSON.stringify(scene), "mvsj", { keepCamera });
  } finally {
    URL.revokeObjectURL(url);
  }
  shown = { container, pdb, plddt };
}

/** Where the camera is, as numbers, or null before there is a viewer. For tests. */
export function cameraState() {
  const camera = viewer?.plugin.canvas3d?.camera.getSnapshot();
  if (camera === undefined) return null;
  return { position: [...camera.position], target: [...camera.target], up: [...camera.up], radius: camera.radius };
}

/** Recolour what is on screen, from where the reader has the camera. */
export async function recolour(colouring) {
  if (shown === null) return;
  await showStructure(shown.container, shown.pdb, { ...shown, colouring, keepCamera: true });
}

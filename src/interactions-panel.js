/**
 * The peptide's bond-typed interactions as a self-contained widget: a map of the
 * peptide's residues against every partner residue they touch, a bond-type
 * filter, a table of the atom pairs behind a cell, and downloads.
 *
 * 🔴 NOT ON THE PAGE YET. It is kept whole, and tested on its own
 * (test/fixtures/interactions.html), for a full-width panel: it wants a
 * width the half-width plots beside the structure do not have. Mount it with
 * `mountInteractions(element, options)` and feed it structures with `setStructure`.
 *
 * The engine is Python in a worker, a few megabytes to start, so nothing runs
 * until `load()` is called - when the panel is first shown - and a new structure
 * only makes the result stale; it is worked out again at the next `load()`.
 */
import { peptideContacts } from "./contacts-engine.js";
import { summarise, bondCounts, describeCell, drawInteractions, toCsv, pairKey, shade, oneLetter, BOND_LABEL }
  from "./interactions.js";

const STYLE = new URL("./interactions.css", import.meta.url).href;

/**
 * @param {HTMLElement} root
 * @param {object} [options]
 * @param {Record<string, string>} [options.chainNames] column headings, by chain id
 * @param {Record<string, string>} [options.shortNames] chain names for the table and tooltips
 * @param {(name: string, text: string, type: string) => void} [options.save] how a download is delivered
 * @param {() => string} [options.stem] the start of a download's file name
 * @returns {{setStructure: (pdb: string | null) => void, load: () => Promise<void>}}
 */
export function mountInteractions(root, {
  chainNames = { A: "MHC \u03b1", B: "\u03b22m", C: "peptide" },
  shortNames = { A: "\u03b1", B: "\u03b22m", C: "pep" },
  save = defaultSave,
  stem = () => "prediction",
} = {}) {
  if (!document.querySelector(`link[href="${STYLE}"]`)) {
    document.head.append(Object.assign(document.createElement("link"), { rel: "stylesheet", href: STYLE }));
  }
  root.classList.add("interactions-panel");
  root.innerHTML = `
    <div class="bonds-bar">
      <label>Peptide interactions within 5 &Aring;, shown:
        <select class="bond-filter" disabled><option value="__all__">all</option></select></label>
    </div>
    <p class="field-note bonds-status" role="status"></p>
    <div class="bonds-map"></div>
    <div class="bonds-legend"></div>
    <div class="bond-table-wrap" hidden>
      <div class="pair-label" hidden><span class="pair-text"></span> <button type="button" class="link pair-clear">clear</button></div>
      <table class="bond-table"><thead><tr><th>Type</th><th>Peptide</th><th>Atom</th><th>Partner</th><th>Atom</th><th>&Aring;</th><th>Bonds</th></tr></thead><tbody></tbody></table>
    </div>
    <div class="actions bonds-actions" hidden>
      <button type="button" class="ghost dl-json">JSON</button>
      <button type="button" class="ghost dl-csv">CSV</button>
    </div>
    <div class="tooltip" role="tooltip"></div>`;
  const $ = (selector) => root.querySelector(selector);
  const filterSelect = $(".bond-filter");
  const tooltip = $(".tooltip");

  let input = null;   // the structure the map should describe
  let state = null;   // { pdb, result, filter, pair, summary } once it has been worked out
  let run = 0;

  const status = (text, bad = false) => {
    $(".bonds-status").textContent = text;
    $(".bonds-status").style.color = bad ? "var(--bad)" : "";
  };

  function clear() {
    state = null;
    run += 1;
    $(".bonds-map").replaceChildren();
    $(".bonds-legend").replaceChildren();
    $(".bond-table-wrap").hidden = true;
    $(".bonds-actions").hidden = true;
    filterSelect.disabled = true;
    status("");
  }

  function render() {
    const { result, filter, pair } = state;
    const summary = summarise(result.rows, filter);
    state.summary = summary;
    const counts = bondCounts(result.rows);
    filterSelect.replaceChildren(new Option(`all (${result.rows.length})`, "__all__"),
      ...counts.map(([type, n]) => new Option(`${BOND_LABEL[type] ?? type} (${n})`, type)));
    filterSelect.value = filter;
    filterSelect.disabled = false;

    const touching = new Set(result.rows.map((row) => row.from_residue)).size;
    const hbonds = counts.find(([type]) => type === "hbond")?.[1] ?? 0;
    status(`${result.rows.length.toLocaleString()} interactions; ${touching} of ${result.query_residues.length} peptide residues in contact; ${hbonds} H-bond${hbonds === 1 ? "" : "s"}.`
      + (result.info.has_hydrogens ? "" : " No hydrogens here, so H-bonds are under-called; Amber relax adds them."));

    const svg = drawInteractions($(".bonds-map"), { summary, queryResidues: result.query_residues, chainNames, selected: pair });
    const legend = $(".bonds-legend");
    legend.replaceChildren();
    if (svg === null) {
      status(`No ${BOND_LABEL[filter] ?? filter} interactions.`);
    } else {
      const ramp = document.createElement("span");
      const steps = document.createElement("span");
      steps.className = "ramp";
      for (let step = 1; step <= 7; step += 1) {
        const swatch = document.createElement("i");
        swatch.style.background = shade(step);
        steps.append(swatch);
      }
      ramp.append(`${filter === "__all__" ? "interactions" : BOND_LABEL[filter] ?? filter} per pair: 1`, steps, String(summary.max));
      legend.append(ramp);
      for (const text of ["H = has an H-bond", "\u00b1 = has an ionic interaction", "click a cell for its atoms"]) {
        legend.append(Object.assign(document.createElement("span"), { textContent: text }));
      }
    }

    const shown = pair === null ? summary.rows : summary.rows.filter((row) => pairKey(row) === pair);
    $(".pair-label").hidden = pair === null;
    if (pair !== null) {
      const text = describeCell(summary.cells.get(pair), result.query_residues, summary.columns, shortNames);
      $(".pair-text").textContent = `${text.title}: ${shown.length} row${shown.length === 1 ? "" : "s"}`;
    }
    $(".bond-table").tBodies[0].replaceChildren(...shown.slice(0, 2000).map((row) => {
      const tr = document.createElement("tr");
      const cells = [
        row.type, `${oneLetter(row.from_aa)}${row.from_residue}`, row.from_atom,
        `${shortNames[row.to_chain] ?? row.to_chain} ${oneLetter(row.to_aa)}${row.to_residue}`, row.to_atom, row.distance.toFixed(2),
      ].map((text) => Object.assign(document.createElement("td"), { textContent: text }));
      const bondsCell = document.createElement("td");
      for (const type of row.bond_types) {
        bondsCell.append(Object.assign(document.createElement("span"), { className: "chip", textContent: BOND_LABEL[type] ?? type }));
      }
      tr.append(...cells, bondsCell);
      return tr;
    }));
    $(".bond-table-wrap").hidden = false;
    $(".bonds-actions").hidden = false;
  }

  async function load() {
    if (input === null) return;
    if (state !== null && state.pdb === input) { render(); return; }
    const mine = ++run;
    const pdb = input;
    status("Working out the interactions (the first time, this loads Python \u2013 a few seconds)\u2026");
    try {
      const result = await peptideContacts(pdb);
      if (mine !== run) return;
      state = { pdb, result, filter: "__all__", pair: null };
      render();
    } catch (error) {
      if (mine === run) status(`Could not work out the interactions: ${error?.message ?? error}`, true);
    }
  }

  filterSelect.addEventListener("change", () => {
    if (state === null) return;
    state.filter = filterSelect.value;
    state.pair = null;
    render();
  });
  $(".pair-clear").addEventListener("click", () => { if (state !== null) { state.pair = null; render(); } });
  $(".bonds-map").addEventListener("click", (event) => {
    const key = event.target.closest?.("rect.cell")?.dataset.key;
    if (!key || state === null) return;
    state.pair = state.pair === key ? null : key;
    render();
  });
  $(".bonds-map").addEventListener("mousemove", (event) => {
    const cell = state?.summary?.cells.get(event.target.closest?.("rect.cell")?.dataset.key);
    if (!cell) { tooltip.style.display = "none"; return; }
    const text = describeCell(cell, state.result.query_residues, state.summary.columns, shortNames);
    const muted = Object.assign(document.createElement("span"), { className: "muted", textContent: text.types });
    tooltip.replaceChildren(Object.assign(document.createElement("b"), { textContent: text.title }),
      document.createElement("br"), text.detail, document.createElement("br"), muted);
    tooltip.style.display = "block";
    const box = tooltip.getBoundingClientRect();
    const left = event.clientX + 14 + box.width > innerWidth - 8 ? event.clientX - box.width - 14 : event.clientX + 14;
    const above = event.clientY + 14 + box.height > innerHeight - 8;
    tooltip.style.left = `${left}px`;
    tooltip.style.top = `${above ? event.clientY - box.height - 14 : event.clientY + 14}px`;
  });
  $(".bonds-map").addEventListener("mouseleave", () => { tooltip.style.display = "none"; });
  $(".dl-json").addEventListener("click", () => state && save(`${stem()}_peptide_interactions.json`, JSON.stringify(state.result.rows, null, 2), "application/json"));
  $(".dl-csv").addEventListener("click", () => state && save(`${stem()}_peptide_interactions.csv`, toCsv(state.result.rows), "text/csv"));

  return {
    setStructure(pdb) { input = pdb; clear(); },
    load,
  };
}

function defaultSave(name, text, type) {
  const link = Object.assign(document.createElement("a"), {
    href: URL.createObjectURL(new Blob([text], { type })), download: name,
  });
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}

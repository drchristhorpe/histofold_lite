/**
 * The peptide's bond-typed interactions as a map and a table.
 *
 * The rows come from the vendored histo_contacts_lite engine (see
 * contacts-engine.js): one row per atom-atom contact, with the Arpeggio bond
 * types it falls under. Everything here is arrangement - grouping those rows
 * into residue pairs, filtering by bond type, and drawing - with no chemistry of
 * its own.
 */
import { rampColour, CONTACT_RAMP } from "./charts.js";

const SVG = "http://www.w3.org/2000/svg";

/** Most specific first: an H-bond is the interesting thing to say about a pair. */
export const BOND_ORDER = Object.freeze(["hbond", "weak_hbond", "ionic", "polar", "weak_polar", "hydrophobic",
  "aromatic", "carbonyl", "vdw", "vdw_clash", "proximal", "covalent", "clash", "metal_complex", "xbond"]);
export const BOND_LABEL = Object.freeze({
  hbond: "H-bond", weak_hbond: "weak H-bond", ionic: "ionic", polar: "polar", weak_polar: "weak polar",
  hydrophobic: "hydrophobic", aromatic: "aromatic", carbonyl: "carbonyl", vdw: "vdW", vdw_clash: "vdW clash",
  proximal: "proximal", covalent: "covalent", clash: "clash", metal_complex: "metal complex", xbond: "halogen bond",
});

const ONE = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I", LEU: "L",
  LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V",
};
export const oneLetter = (resname) => ONE[resname] ?? resname;

/** A residue as one string, so it can key a map. */
export const residueKey = (chain, number) => `${chain}\u0001${number}`;
export const pairKey = (row) => `${residueKey(row.from_chain, row.from_residue)}|${residueKey(row.to_chain, row.to_residue)}`;

/** How many rows carry each bond type, in the order they are listed. */
export function bondCounts(rows) {
  const counts = new Map();
  for (const row of rows) for (const type of row.bond_types) counts.set(type, (counts.get(type) ?? 0) + 1);
  const rank = (type) => { const at = BOND_ORDER.indexOf(type); return at < 0 ? 99 : at; };
  return [...counts].sort(([a], [b]) => rank(a) - rank(b) || a.localeCompare(b));
}

/**
 * Group rows into the residue pairs the map draws.
 *
 * @param {object[]} rows the engine's rows
 * @param {string} [filter] a bond type, or "__all__"
 * @returns {{rows: object[], cells: Map<string, {n: number, atom: number, min: number,
 *   types: Record<string, number>, from: string, to: string}>,
 *   columns: {chain: string, resnum: number, resname: string}[], max: number}}
 */
export function summarise(rows, filter = "__all__") {
  const kept = filter === "__all__" ? rows : rows.filter((row) => row.bond_types.includes(filter));
  const cells = new Map();
  const targets = new Map();
  for (const row of kept) {
    const from = residueKey(row.from_chain, row.from_residue);
    const to = residueKey(row.to_chain, row.to_residue);
    targets.set(to, { chain: row.to_chain, resnum: row.to_residue, resname: row.to_aa });
    const key = `${from}|${to}`;
    let cell = cells.get(key);
    if (cell === undefined) {
      cell = { n: 0, atom: 0, min: Infinity, types: {}, from, to };
      cells.set(key, cell);
    }
    cell.n += 1;
    if (row.type === "atom-atom") cell.atom += 1;
    cell.min = Math.min(cell.min, row.distance);
    for (const type of row.bond_types) cell.types[type] = (cell.types[type] ?? 0) + 1;
  }
  const columns = [...targets.values()].sort((a, b) => a.chain.localeCompare(b.chain) || a.resnum - b.resnum);
  const max = Math.max(0, ...[...cells.values()].map((cell) => cell.n));
  return { rows: kept, cells, columns, max };
}

/** What a cell stands for, for a tooltip. */
export function describeCell(cell, queryResidues, columns, chainNames) {
  const query = queryResidues.find((r) => residueKey(r.chain, r.resnum) === cell.from);
  const target = columns.find((c) => residueKey(c.chain, c.resnum) === cell.to);
  const types = Object.entries(cell.types).sort((a, b) => b[1] - a[1])
    .map(([type, n]) => `${BOND_LABEL[type] ?? type} ${n}`).join(", ");
  return {
    title: `${oneLetter(query.resname)}${query.resnum} \u2192 ${chainNames[target.chain] ?? target.chain} ${oneLetter(target.resname)}${target.resnum}`,
    detail: `${cell.n} interaction${cell.n === 1 ? "" : "s"}, ${cell.atom} atom\u2013atom; closest ${cell.min.toFixed(2)} \u00c5`,
    types,
  };
}

/** The CLI's own columns, as CSV, for every row. */
export function toCsv(rows) {
  const columns = ["type", "from_chain", "from_residue", "from_atom", "from_aa", "to_chain", "to_residue",
    "to_atom", "to_aa", "distance", "bond_types"];
  const quote = (value) => {
    const text = String(value);
    return /[",\n]/.test(text) ? `"${text.replace(/"/g, '""')}"` : text;
  };
  return [columns.join(","),
    ...rows.map((row) => columns.map((c) => quote(c === "bond_types" ? row[c].join(";") : row[c])).join(","))].join("\n") + "\n";
}

const STEPS = 7;
/** Which of the seven shades a count takes, 1 being the palest. */
export const stepFor = (n, max) => (max <= 1 ? STEPS : Math.min(STEPS, 1 + Math.floor(((n - 1) / (max - 1)) * (STEPS - 1) + 1e-9)));
export const shade = (step) => `rgb(${rampColour(CONTACT_RAMP, 0.12 + (0.88 * (step - 1)) / (STEPS - 1)).join(",")})`;

function el(tag, attributes = {}, text) {
  const node = document.createElementNS(SVG, tag);
  for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, String(value));
  if (text !== undefined) node.textContent = text;
  return node;
}

/**
 * Draw the map: the peptide's residues down the side, every partner residue it
 * touches along the top, each cell shaded by how many interactions it holds,
 * with H marking a pair that has an H-bond and a plus-minus an ionic one.
 *
 * @param {Element} host
 * @param {object} data
 * @param {ReturnType<typeof summarise>} data.summary
 * @param {{chain: string, resnum: number, resname: string}[]} data.queryResidues
 * @param {Record<string, string>} data.chainNames
 * @param {string | null} [data.selected] the `from|to` key of the chosen cell
 * @returns {Element} the svg, with `rect.cell` elements carrying `data-key`
 */
export function drawInteractions(host, { summary, queryResidues, chainNames, selected = null }) {
  const { cells, columns, max } = summary;
  if (columns.length === 0) {
    host.replaceChildren();
    return null;
  }
  const cw = 14, ch = 20, gap = 2, chainGap = 8, labelW = 40, top = 58;
  const columnX = [];
  let x = labelW, previous = null;
  for (const column of columns) {
    if (previous !== null && column.chain !== previous) x += chainGap;
    columnX.push(x);
    x += cw;
    previous = column.chain;
  }
  const width = x + 4, height = top + queryResidues.length * ch + 4;
  const svg = el("svg", {
    viewBox: `0 0 ${width} ${height}`, role: "img", class: "chart interactions",
    "aria-label": `Interactions between each of ${queryResidues.length} peptide residues and ${columns.length} partner residues`,
  });
  // Cells stay a readable size when there are few columns, instead of growing to fill the pane.
  svg.style.maxWidth = `${Math.round(width * 1.7)}px`;
  svg.style.height = "auto";

  let start = 0;
  for (let i = 1; i <= columns.length; i += 1) {
    if (i < columns.length && columns[i].chain === columns[start].chain) continue;
    const x0 = columnX[start], x1 = columnX[i - 1] + cw - gap;
    svg.append(
      el("text", { x: (x0 + x1) / 2, y: 10, "text-anchor": "middle", class: "label" }, chainNames[columns[start].chain] ?? columns[start].chain),
      el("line", { x1: x0, x2: x1, y1: 15, y2: 15, class: "divider-solid" }),
    );
    start = i;
  }
  columns.forEach((column, i) => {
    svg.append(el("text", {
      class: "tick", transform: `translate(${columnX[i] + (cw - gap) / 2 + 3.5},${top - 5}) rotate(-90)`,
    }, `${oneLetter(column.resname)}${column.resnum}`));
  });
  queryResidues.forEach((residue, j) => {
    svg.append(el("text", {
      class: "tick", x: labelW - 6, y: top + j * ch + (ch - gap) / 2 + 4, "text-anchor": "end",
    }, `P${residue.resnum} ${oneLetter(residue.resname)}`));
  });
  queryResidues.forEach((residue, j) => {
    const from = residueKey(residue.chain, residue.resnum);
    columns.forEach((column, i) => {
      const key = `${from}|${residueKey(column.chain, column.resnum)}`;
      const cell = cells.get(key);
      const x0 = columnX[i], y0 = top + j * ch;
      if (cell === undefined) {
        svg.append(el("rect", { x: x0, y: y0, width: cw - gap, height: ch - gap, rx: 2, class: "empty" }));
        return;
      }
      const step = stepFor(cell.n, max);
      const rect = el("rect", {
        x: x0, y: y0, width: cw - gap, height: ch - gap, rx: 2, class: "cell", "data-key": key, fill: shade(step),
      });
      if (key === selected) rect.classList.add("selected");
      svg.append(rect);
      const glyph = cell.types.ionic ? "\u00b1" : cell.types.hbond ? "H" : "";
      if (glyph !== "") {
        svg.append(el("text", {
          x: x0 + (cw - gap) / 2, y: y0 + (ch - gap) / 2 + 4, "text-anchor": "middle", class: "glyph",
          fill: step >= 4 ? "#ffffff" : "#191919",
        }, glyph));
      }
    });
  });
  host.replaceChildren(svg);
  return svg;
}

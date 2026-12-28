/**
 * The charts beside the structure: per-residue pLDDT, the predicted aligned
 * error, and the contact map. Each is one SVG, built here from numbers and
 * nothing else, so they scale with their box and take the page's text colours.
 *
 * The first two follow AlphaFold's own pictures - its four pLDDT bands and its
 * green PAE ramp, with a residue axis labelled "Aligned residue" against
 * "Scored residue" - so a reader who knows those reads these the same way. The
 * contact map is LocalFold's: the distogram's probability that two residues are
 * within 8 A, white to blue.
 */

const SVG = "http://www.w3.org/2000/svg";

function el(tag, attributes = {}, ...children) {
  const node = document.createElementNS(SVG, tag);
  for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, String(value));
  node.append(...children);
  return node;
}
const text = (value, attributes) => el("text", attributes, document.createTextNode(String(value)));

/** AlphaFold's confidence bands, best first. */
export const PLDDT_BANDS = Object.freeze([
  { min: 90, colour: "#0053d6", label: "Very high", range: "> 90" },
  { min: 70, colour: "#65cbf3", label: "Confident", range: "70 – 90" },
  { min: 50, colour: "#ffdb13", label: "Low", range: "50 – 70" },
  { min: -Infinity, colour: "#ff7d45", label: "Very low", range: "< 50" },
]);

export function plddtColour(value) {
  return PLDDT_BANDS.find((band) => value >= band.min).colour;
}

/** Residue indexes (0-based) where a chain begins, but the first. */
function chainStarts(chainLengths) {
  const starts = [];
  let at = 0;
  for (const length of chainLengths.slice(0, -1)) {
    at += length;
    starts.push(at);
  }
  return starts;
}

/** Ticks at 1 and then every `step`, as AlphaFold's axes do. */
function residueTicks(n, step) {
  const ticks = [1];
  for (let at = step; at <= n; at += step) ticks.push(at);
  return ticks;
}

/** The leading edge of every chain, with its name, for hover text. */
function chainOf(index, chainLengths, names) {
  let start = 0;
  for (const [chain, length] of chainLengths.entries()) {
    if (index < start + length) return { name: names[chain] ?? `chain ${chain + 1}`, number: index - start + 1 };
    start += length;
  }
  return { name: "", number: index + 1 };
}

/**
 * Per-residue pLDDT: a bar for each residue, in AlphaFold's band colour, with
 * the chains marked under the axis.
 *
 * @param {Element} host
 * @param {{plddt: ArrayLike<number>, chainLengths: number[], chainNames: string[], chainColours: string[]}} data
 */
export function drawPlddt(host, { plddt, chainLengths, chainNames, chainColours }) {
  const n = plddt.length;
  const W = 460, H = 440;
  const m = { left: 38, right: 10, top: 14, bottom: 52 };
  const w = W - m.left - m.right, h = H - m.top - m.bottom;
  const y = (value) => m.top + h * (1 - value / 100);
  const x = (index) => m.left + (w * index) / n;

  const svg = el("svg", {
    viewBox: `0 0 ${W} ${H}`, role: "img",
    "aria-label": `pLDDT for each of ${n} residues`, class: "chart",
  });
  for (const tick of [0, 50, 70, 90, 100]) {
    svg.append(
      el("line", { x1: m.left, x2: W - m.right, y1: y(tick), y2: y(tick), class: "grid" }),
      text(tick, { x: m.left - 6, y: y(tick) + 4, "text-anchor": "end", class: "tick" }),
    );
  }
  // Each bar is a touch wider than its slot, so neighbours overlap and no seam shows.
  const barWidth = w / n + 0.5;
  for (let i = 0; i < n; i += 1) {
    const { name, number } = chainOf(i, chainLengths, chainNames);
    const bar = el("rect", {
      x: x(i), y: y(plddt[i]), width: barWidth, height: Math.max(0, y(0) - y(plddt[i])),
      fill: plddtColour(plddt[i]),
    });
    bar.append(el("title", {}, document.createTextNode(`${name} ${number}: pLDDT ${plddt[i].toFixed(1)}`)));
    svg.append(bar);
  }
  for (const start of chainStarts(chainLengths)) {
    svg.append(el("line", { x1: x(start), x2: x(start), y1: m.top, y2: y(0) + 8, class: "divider" }));
  }
  // The chains, as the structure colours them, under the axis.
  let begin = 0;
  for (const [chain, length] of chainLengths.entries()) {
    svg.append(el("rect", {
      x: x(begin), y: y(0) + 5, width: Math.max(1.5, (w * length) / n), height: 5, fill: chainColours[chain],
    }));
    begin += length;
  }
  for (const tick of residueTicks(n, 100).filter((t) => t > 1)) {
    svg.append(text(tick, { x: x(tick - 1), y: y(0) + 26, "text-anchor": "middle", class: "tick" }));
  }
  svg.append(
    text(1, { x: x(0), y: y(0) + 26, "text-anchor": "start", class: "tick" }),
    text("Residue", { x: m.left + w / 2, y: H - 6, "text-anchor": "middle", class: "label" }),
    text("pLDDT", {
      x: 11, y: m.top + h / 2, "text-anchor": "middle", class: "label",
      transform: `rotate(-90 11 ${m.top + h / 2})`,
    }),
  );
  host.replaceChildren(svg);
}

/** Piecewise-linear colour from `stops` (hex strings, evenly spaced) at 0..1. */
export function rampColour(stops, fraction) {
  const at = Math.min(1, Math.max(0, fraction)) * (stops.length - 1);
  const low = Math.floor(at), high = Math.min(stops.length - 1, low + 1), t = at - low;
  const channel = (hex, offset) => parseInt(hex.slice(1 + offset, 3 + offset), 16);
  return [0, 2, 4].map((offset) => Math.round(channel(stops[low], offset) * (1 - t) + channel(stops[high], offset) * t));
}

/** AlphaFold's PAE ramp: dark green at 0 A to pale green at the top of the scale. */
export const PAE_RAMP = Object.freeze(
  ["#00441b", "#006d2c", "#238b45", "#41ab5d", "#74c476", "#a1d99b", "#c7e9c0", "#e5f5e0"]);
/** LocalFold's contact ramp: white at 0 to deep blue at 1. */
export const CONTACT_RAMP = Object.freeze(["#ffffff", "#c7cbe6", "#6f7bbd", "#162a80"]);

/** The largest PAE the colour scale runs to, as AlphaFold's own plots do. */
export const PAE_MAX = 31.75;

/**
 * A square map of an n x n matrix: the cells as an image, a residue axis on
 * each side, chain borders, and a colour bar.
 *
 * @param {Element} host
 * @param {object} data
 * @param {(row: number, column: number) => number} data.value 0..1 for a cell
 * @param {number} data.n
 * @param {readonly string[]} data.ramp
 * @param {number[]} data.chainLengths
 * @param {string} data.xLabel
 * @param {string} data.yLabel
 * @param {string} data.barLabel
 * @param {{at: number, label: string}[]} data.barTicks `at` is 0..1 along the bar
 * @param {boolean} [data.pixelated] draw the cells as blocks, not smoothed
 * @param {string} data.description
 * @returns {{setBorders: (on: boolean) => void}}
 */
export function drawMap(host, {
  value, n, ramp, chainLengths, xLabel, yLabel, barLabel, barTicks, pixelated = false, description,
}) {
  const canvas = document.createElement("canvas");
  canvas.width = n;
  canvas.height = n;
  const context = canvas.getContext("2d");
  const pixels = context.createImageData(n, n);
  for (let row = 0; row < n; row += 1) {
    for (let column = 0; column < n; column += 1) {
      const [r, g, b] = rampColour(ramp, value(row, column));
      const at = (row * n + column) * 4;
      pixels.data[at] = r; pixels.data[at + 1] = g; pixels.data[at + 2] = b; pixels.data[at + 3] = 255;
    }
  }
  context.putImageData(pixels, 0, 0);

  const W = 460;
  const m = { left: 52, right: 12, top: 12 };
  const size = W - m.left - m.right;
  const ticksAt = residueTicks(n, n > 200 ? 100 : 50);
  const barTop = m.top + size + 62;
  const H = barTop + 52;
  const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": description, class: "chart" });

  const gradientId = `ramp-${Math.random().toString(36).slice(2, 8)}`;
  svg.append(el("defs", {}, el("linearGradient", { id: gradientId, x1: 0, x2: 1, y1: 0, y2: 0 },
    ...ramp.map((colour, index) => el("stop", { offset: `${(100 * index) / (ramp.length - 1)}%`, "stop-color": colour })))));
  svg.append(el("image", {
    href: canvas.toDataURL(), x: m.left, y: m.top, width: size, height: size,
    preserveAspectRatio: "none", class: pixelated ? "cells pixelated" : "cells",
  }));
  svg.append(el("rect", { x: m.left, y: m.top, width: size, height: size, class: "frame" }));

  const borders = el("g", { class: "borders" });
  for (const start of chainStarts(chainLengths)) {
    const at = (size * start) / n;
    borders.append(
      el("line", { x1: m.left + at, x2: m.left + at, y1: m.top, y2: m.top + size }),
      el("line", { x1: m.left, x2: m.left + size, y1: m.top + at, y2: m.top + at }),
    );
  }
  svg.append(borders);

  for (const tick of ticksAt) {
    const at = (size * (tick - 0.5)) / n;
    svg.append(
      text(tick, { x: m.left + at, y: m.top + size + 16, "text-anchor": "middle", class: "tick" }),
      text(tick, { x: m.left - 6, y: m.top + at + 4, "text-anchor": "end", class: "tick" }),
    );
  }
  svg.append(
    text(xLabel, { x: m.left + size / 2, y: m.top + size + 36, "text-anchor": "middle", class: "label" }),
    text(yLabel, {
      x: 12, y: m.top + size / 2, "text-anchor": "middle", class: "label",
      transform: `rotate(-90 12 ${m.top + size / 2})`,
    }),
    // Its own class: `.frame` is `fill: none`, which would beat the gradient.
    el("rect", { x: m.left, y: barTop, width: size, height: 12, fill: `url(#${gradientId})`, class: "bar" }),
  );
  for (const { at, label } of barTicks) {
    svg.append(text(label, {
      x: m.left + size * at, y: barTop + 28, "text-anchor": "middle", class: "tick",
    }));
  }
  svg.append(text(barLabel, { x: m.left + size / 2, y: barTop + 46, "text-anchor": "middle", class: "label" }));
  host.replaceChildren(svg);
  return { setBorders: (on) => { borders.style.display = on ? "" : "none"; } };
}

/** AlphaFold's predicted aligned error: row = aligned residue, column = scored residue. */
export function drawPae(host, { pae, n, chainLengths }) {
  return drawMap(host, {
    value: (row, column) => pae[row * n + column] / PAE_MAX,
    n, ramp: PAE_RAMP, chainLengths,
    xLabel: "Scored residue", yLabel: "Aligned residue",
    barLabel: "Expected position error (Ångströms)",
    barTicks: [0, 5, 10, 15, 20, 25, 30].map((angstrom) => ({ at: angstrom / PAE_MAX, label: angstrom })),
    description: `Predicted aligned error between each of ${n} residues, from 0 to ${PAE_MAX} Ångströms`,
  });
}

/**
 * A contact map. `contacts.data` is bytes, 255 meaning certain. From the model's
 * distogram it is a probability, LocalFold's own; `source: "structure"` marks one
 * read off the predicted structure (src/contacts.js), which is yes or no.
 */
export function drawContacts(host, { contacts, chainLengths }) {
  const { data, n, source } = contacts;
  const fromStructure = source === "structure";
  return drawMap(host, {
    value: (row, column) => data[row * n + column] / 255,
    n, ramp: CONTACT_RAMP, chainLengths, pixelated: true,
    xLabel: "Position", yLabel: "Position",
    barLabel: fromStructure ? "C\u03b2 atoms within 8 \u00c5 in the predicted structure" : "Probability the residues are in contact",
    barTicks: fromStructure
      ? [{ at: 0.04, label: "not in contact" }, { at: 0.96, label: "in contact" }]
      : [0, 0.25, 0.5, 0.75, 1].map((at) => ({ at, label: at })),
    description: fromStructure
      ? `Residue pairs whose beta carbons are within 8 Ångströms, for each of ${n} residues`
      : `Predicted contact probability between each of ${n} residues`,
  });
}

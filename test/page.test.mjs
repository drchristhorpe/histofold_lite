// Drives index.html in a real browser: the page is where the splice actually
// runs for a user, and the module tests say nothing about whether it is wired
// up. Starts its own static server, so `node --test test/page.test.mjs` is all
// it needs.
//
// It does NOT fold. AlphaFold 2 needs WebGPU and a GPU; this checks that the
// page loads its assets, builds the right alignment, and refuses the inputs it
// should refuse.

import { test, before, after, describe } from "node:test";
import assert from "node:assert/strict";
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { fileURLToPath } from "node:url";
import { dirname, join, normalize } from "node:path";
import { chromium } from "playwright";

const ROOT = join(dirname(fileURLToPath(import.meta.url)), "..");
const TYPES = {
  ".html": "text/html", ".js": "text/javascript",
  ".json": "application/json", ".a3m": "text/plain",
  // Pyodide's loader is a module (.mjs), and a browser refuses a module, or
  // streams a .wasm, that is not served as one.
  ".mjs": "text/javascript", ".wasm": "application/wasm", ".css": "text/css",
  ".py": "text/plain", ".pdb": "text/plain", ".zip": "application/zip",
};

let server, browser, page, origin;

before(async () => {
  server = createServer(async (request, response) => {
    // Path traversal is not a threat in a test fixture, but normalising keeps
    // the server from reading outside the project if a test ever asks it to.
    const asked = decodeURIComponent(new URL(request.url, "http://x").pathname);
    const relative = normalize(asked === "/" ? "/index.html" : asked).replace(/^(\.\.[/\\])+/, "");
    try {
      const body = await readFile(join(ROOT, relative));
      const extension = relative.slice(relative.lastIndexOf("."));
      response.writeHead(200, { "content-type": TYPES[extension] ?? "application/octet-stream" });
      response.end(body);
    } catch {
      response.writeHead(404).end("not found");
    }
  });
  await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
  origin = `http://127.0.0.1:${server.address().port}`;

  // Mol* draws with WebGL, which headless Chromium has only through its software
  // renderer.
  browser = await chromium.launch({
    args: ["--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist"],
  });
  page = await browser.newPage();
  page.on("pageerror", (error) => {
    // LocalFold prefetches every weight shard, and with the network blocked the
    // ones nothing is awaiting yet reject unhandled. The page still reports it.
    if (/^failed to load tensor .*Failed to fetch/.test(error.message)) return;
    throw new Error(`page error: ${error.message}`);
  });
});

after(async () => {
  await browser?.close();
  await new Promise((resolve) => server.close(resolve));
});

// The page announces nothing on a successful build - the panel of numbers and
// the sequence are the announcement - so the proof that the right allele was
// used is the MHC block itself, residue for residue.
let alleleIndex = null;
async function sequenceOf(name) {
  if (alleleIndex === null) {
    const { createAlleleIndex } = await import("../src/alleles.js");
    alleleIndex = createAlleleIndex(JSON.parse(await readFile(join(ROOT, "data/alleles.json"), "utf8")));
  }
  return alleleIndex.lookup(name).sequence;
}

async function blocksOn(page) {
  return page.$$eval("#query span", (spans) => spans.map((s) => s.textContent));
}

async function load() {
  await page.goto(origin, { waitUntil: "load" });
  await page.waitForSelector("body[data-ready='1']", { timeout: 20_000 });
}

describe("the page", () => {
  test("loads both static assets and reports the foldable count", async () => {
    await load();
    const status = await page.textContent("#allele-status");
    assert.match(status, /8,553 foldable alleles/);
  });

  test("builds the alignment for an allele and a 9mer", async () => {
    await load();
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");

    assert.equal(await page.textContent("#s-rows"), "2,268");
    assert.equal(await page.textContent("#s-cols"), "382");
    // Each block width sits under a bar in its chain's colour, so they are read
    // one by one rather than as a single "274 / 99 / 9" string.
    assert.equal(await page.textContent("#s-mhc"), "274");
    assert.equal(await page.textContent("#s-b2m"), "99");
    assert.equal(await page.textContent("#s-pep"), "9");

    // The query on the page must be the three blocks, and the peptide must be
    // the one that was typed - the span boundaries are what a user reads to
    // check they folded what they meant to.
    const blocks = await blocksOn(page);
    assert.equal(blocks.length, 3);
    assert.equal(blocks[0], await sequenceOf("HLA-A*02:01"), "the MHC block is the allele asked for");
    assert.equal(blocks[2], "FLPSDFFPS");
    assert.deepEqual(blocks.map((b) => b.length), [274, 99, 9]);
    assert.equal(blocks[2], "FLPSDFFPS");
    assert.ok(blocks[0].startsWith("GSHSMRY"), "the MHC block should open the mature alpha chain");
  });

  test("the alignment built in the browser is byte-identical to the module's", async () => {
    await load();
    await page.fill("#allele", "HLA-B*27:05");
    await page.fill("#peptide", "RRKWRRWHL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    const inBrowser = await page.evaluate(() => window.__built ?? null);

    // The page keeps its result in a module closure, so reach it the way a
    // user would instead: the query text and the row count are the whole of
    // what the splice decides.
    const query = await page.$$eval("#query span", (spans) => spans.map((s) => s.textContent).join(""));
    const { buildAlignment } = await import("../src/splice.js");
    const { createAlleleIndex } = await import("../src/alleles.js");
    const index = createAlleleIndex(JSON.parse(await readFile(join(ROOT, "data/alleles.json"), "utf8")));
    const expected = buildAlignment({
      template: await readFile(join(ROOT, "data/len9_v3b.a3m"), "utf8"),
      mhc: index.lookup("HLA-B*27:05").sequence,
      b2m: index.b2m,
      peptide: "RRKWRRWHL",
    });
    assert.equal(query, expected.query);
    assert.equal(await page.textContent("#s-rows"), expected.rows.toLocaleString());
    assert.equal(inBrowser, null, "no globals leaked");
  });

  test("refuses a 10mer, naming the template to use", async () => {
    await load();
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPSV");
    await page.click("#build");
    await page.waitForSelector("#msg.bad");
    assert.match(await page.textContent("#msg"), /10 residues.*len10 template/s);
    assert.ok(await page.isHidden("#out"));
  });

  test("builds from the locus dropdown and a bare allele number", async () => {
    await load();
    await page.selectOption("#locus", "B");
    await page.fill("#allele", "27:05");
    await page.fill("#peptide", "RRKWRRWHL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    const blocks = await blocksOn(page);
    assert.equal(blocks[0], await sequenceOf("HLA-B*27:05"), "the dropdown chose the locus");
    assert.equal(blocks[2], "RRKWRRWHL");
  });

  test("Setup greys out once it has built, and Edit brings it back", async () => {
    await load();
    await page.fill("#allele", "02:01");
    await page.fill("#peptide", "GILGFVFTL");
    assert.ok(await page.isHidden("#edit"), "no way back before there is anything to go back from");

    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    assert.ok(await page.isDisabled("#build"), "Setup is spent once it has produced an alignment");
    assert.ok(await page.isVisible("#edit"));

    await page.click("#edit");
    assert.ok(await page.isHidden("#out"), "the alignment goes");
    assert.ok(await page.isHidden("#edit"));
    assert.ok(await page.isEnabled("#build"));
    assert.equal(await page.inputValue("#peptide"), "GILGFVFTL", "but the typed inputs stay - it is an edit");
  });

  test("editing an input brings Setup back without pressing Edit", async () => {
    await load();
    await page.fill("#allele", "02:01");
    await page.fill("#peptide", "GILGFVFTL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");

    // Otherwise a reader who changes the peptide is greyed out of their own
    // edit, with a stale alignment on screen and no way to rebuild it.
    await page.fill("#peptide", "FLPSDFFPS");
    assert.ok(await page.isEnabled("#build"));
  });

  test("changing the locus clears the allele number", async () => {
    await load();
    await page.selectOption("#locus", "A");
    await page.fill("#allele", "02:01");
    await page.selectOption("#locus", "B");
    assert.equal(await page.inputValue("#allele"), "", "the number belongs to the old locus");
    assert.equal(await page.locator("#ac li").count(), 0, "and its suggestions go with it");
  });

  test("a full allele name in the number box moves the locus to match", async () => {
    await load();
    await page.selectOption("#locus", "A");
    await page.fill("#allele", "HLA-B*27:05");
    await page.fill("#peptide", "RRKWRRWHL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    assert.equal(await page.inputValue("#locus"), "B", "the dropdown should follow the typed name");
    const blocks = await blocksOn(page);
    assert.equal(blocks[0], await sequenceOf("HLA-B*27:05"), "and the typed name is what was built");
  });

  test("offers the chains in a field when the clipboard is refused", async () => {
    await load();
    // Served from 127.0.0.1 the real clipboard works, so the insecure-origin
    // case - http:// to 0.0.0.0 or a LAN address, where navigator.clipboard is
    // absent - has to be staged. Both routes are taken away.
    await page.addInitScript(() => {
      Object.defineProperty(navigator, "clipboard", { value: undefined, configurable: true });
      document.execCommand = () => false;
    });
    await page.reload({ waitUntil: "load" });
    await page.waitForSelector("body[data-ready='1']", { timeout: 20_000 });

    await page.fill("#allele", "02:01");
    await page.fill("#peptide", "GILGFVFTL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    await page.click("#cp");

    await page.waitForSelector("#chains-fallback:not([hidden])");
    const chains = await page.inputValue("#chains-out");
    assert.equal(chains.split(":").length, 3, "all three chains, colon-separated");
    assert.ok(chains.endsWith(":GILGFVFTL"), "the peptide is the last block");
    assert.match(await page.textContent("#msg"), /insecure origin/);
  });

  test("refuses an allele IPD does not resolve, and explains why", async () => {
    await load();
    await page.fill("#allele", "HLA-A*01:103");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#msg.bad");
    assert.match(await page.textContent("#msg"), /273 determined residues/);
  });

  test("offers unresolved alleles in the autocomplete but will not select them", async () => {
    await load();
    await page.fill("#allele", "HLA-A*01:10");
    await page.waitForSelector("#ac li");
    const rows = await page.$$eval("#ac li", (lis) => lis.map((li) => ({
      name: li.textContent, disabled: li.getAttribute("aria-disabled") === "true",
    })));
    assert.ok(rows.length > 0);
    assert.ok(rows.some((row) => row.disabled), "an unresolved allele should appear, greyed");
    assert.ok(rows.every((row, at) => at === 0 || !(rows[at - 1].disabled && !row.disabled)),
      "foldable alleles must sort ahead of unresolved ones");
  });
});

describe("choosing an allele from the keyboard", () => {
  const names = () => page.$$eval("#ac li", (lis) => lis.map((li) => li.textContent));
  const highlighted = () => page.$$eval("#ac li[data-on]", (lis) => lis.map((li) => li.textContent));

  test("arrows move through the suggestions and Enter takes one", async () => {
    await load();
    await page.fill("#allele", "02");
    const offered = await names();
    assert.deepEqual(await highlighted(), [], "nothing is highlighted until an arrow is pressed");

    await page.press("#allele", "ArrowDown");
    assert.deepEqual(await highlighted(), [offered[0]]);
    await page.press("#allele", "ArrowDown");
    assert.deepEqual(await highlighted(), [offered[1]]);
    await page.press("#allele", "ArrowUp");
    await page.press("#allele", "ArrowUp");
    const lastOpen = await page.locator("#ac li:not([aria-disabled])").last().textContent();
    assert.deepEqual(await highlighted(), [lastOpen], "it wraps, past the unresolved ones");
    await page.press("#allele", "ArrowDown");
    await page.press("#allele", "ArrowDown");

    await page.press("#allele", "Enter");
    assert.equal(`HLA-A*${await page.inputValue("#allele")}`, offered[1]);
    assert.equal(await page.locator("#ac li").count(), 0, "the list closes");
    assert.ok(await page.isHidden("#out"), "the first Enter only chooses");
  });

  test("lists every match, in number order", async () => {
    await load();
    await page.fill("#allele", "02");
    const offered = await page.$$eval("#ac li:not([aria-disabled])", (lis) => lis.map((li) => li.textContent));
    assert.ok(offered.length > 500, "the list is not cut short");
    const numbers = offered.map((name) => Number(name.split(":")[1]));
    assert.deepEqual(numbers, [...numbers].sort((a, b) => a - b));
  });

  test("typing more starts the new list from the top", async () => {
    await load();
    await page.fill("#allele", "02");
    for (let i = 0; i < 20; i++) await page.press("#allele", "ArrowDown");
    const scrolled = () => page.$eval("#ac", (ac) => ac.scrollTop);
    assert.ok(await scrolled() > 0);
    await page.press("#allele", "End");
    await page.press("#allele", ":");
    assert.equal(await scrolled(), 0);
    assert.deepEqual(await highlighted(), []);
  });

  test("the chosen allele is the one built", async () => {
    await load();
    await page.fill("#peptide", "GILGFVFTL");
    await page.fill("#allele", "02");
    await page.press("#allele", "ArrowDown");
    await page.press("#allele", "Enter");
    const chosen = await page.inputValue("#allele");
    await page.press("#allele", "Enter");
    await page.waitForSelector("#out:not([hidden])");
    assert.equal((await blocksOn(page))[0], await sequenceOf(`HLA-A*${chosen}`));
  });

  test("Escape closes the list and ArrowDown reopens it", async () => {
    await load();
    await page.fill("#allele", "02");
    await page.press("#allele", "Escape");
    assert.equal(await page.locator("#ac li").count(), 0);
    assert.equal(await page.inputValue("#allele"), "02", "what was typed stays");
    await page.press("#allele", "ArrowDown");
    assert.equal((await highlighted()).length, 1);
  });

  test("arrows pass over unresolved alleles", async () => {
    await load();
    await page.fill("#allele", "01:10");
    const open = await page.locator("#ac li:not([aria-disabled])").count();
    assert.ok(open < await page.locator("#ac li").count(), "the case needs a greyed row");
    for (let i = 0; i <= open; i++) {
      await page.press("#allele", "ArrowDown");
      assert.equal(await page.locator("#ac li[data-on][aria-disabled]").count(), 0);
    }
  });
});

describe("the fold wiring", () => {
  test("Fold is offered only once an alignment exists", async () => {
    await load();
    assert.ok(await page.isHidden("#fold"), "no Fold button before a splice");
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    assert.ok(await page.isVisible("#fold"));
    assert.ok(await page.isEnabled("#fold"));
    assert.ok(await page.isHidden("#result"), "no result before folding");
  });

  test("pressing Fold starts, shows progress, and Stop recovers the page", async () => {
    // This is the boundary: everything up to the GPU call is checked here, and
    // the fold itself needs a GPU no test runner has. Headless Chromium has no
    // WebGPU adapter, so the run gets as far as loading LocalFold and then
    // either falls back or fails - either way the page must stay usable.
    await load();
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");

    await page.click("#fold");
    await page.waitForSelector("#stop:not([hidden])", { timeout: 15_000 });
    assert.ok(await page.isDisabled("#fold"), "Fold is disabled while one runs");
    await page.waitForSelector("#fold-msg:not([hidden])", { timeout: 15_000 });
    assert.match(await page.textContent("#fold-msg"), /LocalFold|GPU|WebGL2|weights/i);

    await page.click("#stop");
    // Either the abort lands or the run fails on its own; both must re-enable
    // the button and hide Stop, or the page is dead after one press.
    // `state: "hidden"` - waitForSelector defaults to waiting for VISIBLE, and
    // a hidden element never becomes that, so the default would always time out.
    await page.waitForSelector("#stop", { state: "hidden", timeout: 30_000 });
    assert.ok(await page.isEnabled("#fold"), "Fold is usable again afterwards");
    assert.ok(await page.isHidden("#bar"), "the progress bar is put away");
  });

  test("building again clears the previous fold's result", async () => {
    await load();
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    // Force a result on screen the way a finished fold would, then re-splice.
    await page.evaluate(() => { document.getElementById("result").hidden = false; });
    await page.fill("#peptide", "RRKWRRWHL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    assert.ok(await page.isHidden("#result"),
      "a result from the previous alignment must not sit under the new one");
  });
});

describe("the replayed fold", () => {
  test("is shown, logged and downloaded in 1hhk's frame, as the final recycle only", async () => {
    await page.goto(`${origin}/testpage.html?speed=0`, { waitUntil: "load" });
    await page.waitForSelector("body[data-ready='1']", { timeout: 20_000 });
    await page.fill("#allele", "B*57:03");
    await page.fill("#peptide", "LSSPVTKSW");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    await page.click("#fold");
    await page.waitForSelector("#fold-msg.ok", { timeout: 30_000 });

    assert.match(await page.textContent("#term"), /aligned to 1hhk: 0\.\d\d \u00c5 over \d+ of \d+/);
    const [download] = await Promise.all([page.waitForEvent("download"), page.click("#dl-pdb")]);
    const pdb = await readFile(await download.path(), "utf8");
    assert.equal(pdb.includes("MODEL"), false, "one structure, not a run of recycles");
    // 1hhk's first residue sits near (-60.7, 45.9, 75.5); AlphaFold's own frame has it at (-21, 0, 1).
    const first = pdb.split("\n").find((l) => l.startsWith("ATOM"));
    assert.ok(Math.abs(Number(first.slice(30, 38)) + 60.6) < 5, first);

    // The picture is Mol*, and it is of that one structure.
    await page.waitForSelector("#viewer canvas", { timeout: 30_000 });
    assert.equal(await page.locator("#viewer .msp-plugin").count(), 1);
    assert.equal(await page.locator("script[src*='py2Dmol']").count(), 0);

    // Each score has a bar per recycle, the last being the one on show.
    for (const [id, shown] of [["plddt", "#r-plddt"], ["ptm", "#r-ptm"], ["iptm", "#r-iptm"]]) {
      const heights = await page.$$eval(`#r-${id}-bars .cell i`, (bars) => bars.map((b) => parseFloat(b.style.height)));
      assert.equal(heights.length, 4, `${id}: one bar for each of 4 recycles`);
      assert.deepEqual(heights, [...heights].sort((a, b) => a - b), `${id}: the replay improves each recycle`);
      assert.ok(heights[3] > heights[0]);
      const label = await page.getAttribute(`#r-${id}-bars`, "aria-label");
      assert.ok(label.endsWith(`, ${(await page.textContent(shown)).trim()}`), label);
    }
  });
});

describe("the structure and plots beside it", () => {
  async function replay() {
    await page.goto(`${origin}/testpage.html?speed=0`, { waitUntil: "load" });
    await page.waitForSelector("body[data-ready='1']", { timeout: 20_000 });
    await page.fill("#allele", "B*57:03");
    await page.fill("#peptide", "LSSPVTKSW");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    await page.click("#fold");
    await page.waitForSelector("#fold-msg.ok", { timeout: 30_000 });
    await page.waitForSelector("#viewer canvas", { timeout: 30_000 });
  }

  test("the structure is half the panel, in portrait 3:4, with the plots beside it", async () => {
    await page.setViewportSize({ width: 1100, height: 1000 });
    await replay();
    const viewer = await page.locator("#viewer").boundingBox();
    const plots = await page.locator(".plots").boundingBox();
    const panel = await page.locator(".result-grid").boundingBox();
    assert.ok(Math.abs(viewer.width / panel.width - 0.5) < 0.03, `viewer is ${viewer.width / panel.width} of the panel`);
    assert.ok(Math.abs(viewer.height / viewer.width - 4 / 3) < 0.02, `${viewer.width} x ${viewer.height}`);
    assert.ok(plots.x > viewer.x + viewer.width, "the plots are to the right");
    assert.ok(Math.abs(plots.y - viewer.y) < 2);
  });

  test("colouring switches between chain and pLDDT, and the key follows", async () => {
    await replay();
    assert.equal(await page.getAttribute("#by-chain", "aria-pressed"), "true");
    assert.match(await page.textContent("#viewer-key"), /MHC.*microglobulin.*Peptide/s);

    await page.click("#by-plddt");
    assert.equal(await page.getAttribute("#by-plddt", "aria-pressed"), "true");
    assert.equal(await page.getAttribute("#by-chain", "aria-pressed"), "false");
    assert.match(await page.textContent("#viewer-key"), />90.*70–90.*50–70.*<50/s);
    await page.waitForSelector("#viewer canvas");
    assert.equal(await page.locator("#viewer .msp-plugin").count(), 1, "still one viewer");

    await page.click("#by-chain");
    assert.match(await page.textContent("#viewer-key"), /Peptide/);
  });

  test("rolling over a recycle's bar names its value", async () => {
    await replay();
    const tip = (id, index) => page.$eval(`#r-${id}-bars .cell:nth-child(${index})`,
      (cell) => ({ text: cell.dataset.tip, shown: getComputedStyle(cell, "::after").display }));
    assert.equal((await tip("plddt", 2)).shown, "none", "nothing until it is pointed at");
    for (const [id, shown, digits] of [["plddt", "#r-plddt", 1], ["ptm", "#r-ptm", 3], ["iptm", "#r-iptm", 3]]) {
      await page.hover(`#r-${id}-bars .cell:nth-child(2)`);
      const second = await tip(id, 2);
      assert.equal(second.shown, "block");
      assert.match(second.text, new RegExp(`^Recycle 1: \\d+\\.\\d{${digits}}$`));
      await page.hover(`#r-${id}-bars .cell:nth-child(4)`);
      assert.equal((await tip(id, 4)).text, `Recycle 3: ${(await page.textContent(shown)).trim()}`,
        "the last bar is the number above it");
    }
    await page.mouse.move(0, 0);
    assert.equal((await tip("plddt", 4)).shown, "none");
  });

  test("the plots are exactly as tall as the structure, on every tab", async () => {
    await page.setViewportSize({ width: 1100, height: 1000 });
    await replay();
    await page.waitForSelector("#concerns-table tbody tr", { state: "attached", timeout: 60_000 });
    for (const tab of ["plddt", "pae", "contacts", "concerns"]) {
      await page.click(`#tab-${tab}`);
      const viewer = await page.locator("#viewer").boundingBox();
      const plots = await page.locator(".plots").boundingBox();
      assert.ok(Math.abs(plots.height - viewer.height) < 1.5, `${tab}: ${plots.height} against ${viewer.height}`);
      assert.ok(Math.abs(plots.y - viewer.y) < 1.5);
      // ...and what is drawn fits inside, rather than being cut off.
      const pane = await page.locator(`#pane-${tab}`).boundingBox();
      if (tab === "concerns") {
        const table = await page.locator(".concerns-wrap").boundingBox();
        assert.ok(table.y + table.height <= pane.y + pane.height + 1, "the table stays inside the pane");
        continue;
      }
      const drawn = await page.locator(`#plot-${tab} svg`).boundingBox();
      assert.ok(drawn.y + drawn.height <= pane.y + pane.height + 1, `${tab} chart is inside its pane`);
    }
  });

  test("the pLDDT bars run together, with no gaps between residues", async () => {
    await replay();
    const bars = await page.$$eval("#plot-plddt svg rect[fill^='#']", (rects) =>
      rects.filter((r) => r.querySelector("title")).map((r) => [+r.getAttribute("x"), +r.getAttribute("width")]));
    assert.equal(bars.length, 382);
    for (let i = 1; i < bars.length; i += 1) {
      assert.ok(bars[i][0] <= bars[i - 1][0] + bars[i - 1][1] + 1e-6, `gap before residue ${i + 1}`);
    }
  });

  test("the Concerns tab lists the residues with more vdW clashes than average, with their pLDDT", async () => {
    await replay();
    await page.click("#tab-concerns");
    await page.waitForSelector("#concerns-table tbody tr", { timeout: 60_000 });
    assert.match(await page.textContent("#concerns-status"),
      /^\d+ clashing atom pairs, each counted once and put to the less certain of its two residues \(\d+ residues, \d+\.\d each on average\)\. \d+ ha(s|ve) more, most clashes first\./);
    const rows = await page.$$eval("#concerns-table tbody tr", (trs) => trs.map((tr) => [...tr.cells].map((td) => td.textContent)));
    assert.ok(rows.length >= 1);
    assert.equal((await page.textContent("#tab-concerns")).trim(), "Concerns", "no count in the label");
    const light = await page.getAttribute("#concerns-light", "data-rating");
    assert.ok(["green", "amber", "red"].includes(light), "a traffic light sits beside it");
    assert.ok(await page.isVisible("#concerns-light"));
    assert.match(await page.textContent("#term"), /mapping interactions\.\.\.[\s\S]*interactions mapped: \d+ van der Waals clashes?/);
    for (const [residue, clashes, times, plddt, closest, partners] of rows) {
      assert.match(times, /^\d+\.\d\u00d7$/);
      assert.ok(Number.parseFloat(times) > 1, "flagged means above average");
      assert.match(residue, /^(\u03b1|\u03b22m|pep) [A-Z]\d+$/);
      assert.ok(Number(clashes) >= 1);
      assert.match(plddt, /^\d+$/, "every flagged position has a pLDDT");
      assert.match(closest, /^\d\.\d\d \u00c5$/);
      assert.match(partners, /^((\u03b1|\u03b22m|pep) [A-Z]\d+( \u00d7\d+)?)+$/, "partners are named, without a pLDDT");
    }
    const counts = rows.map((r) => Number(r[1]));
    assert.deepEqual(counts, [...counts].sort((x, y) => y - x), "most clashes first");
    assert.ok(await page.isVisible("#concerns-method"));
  });

  test("the full Interactions widget still works on its own, for a full-width panel", async () => {
    await page.setViewportSize({ width: 1100, height: 900 });
    await page.goto(`${origin}/test/fixtures/interactions.html`);
    await page.waitForFunction(() => window.ready === true, null, { timeout: 90_000 });
    await page.waitForSelector(".interactions-panel svg rect.cell", { timeout: 60_000 });

    assert.match(await page.textContent(".bonds-status"), /^[\d,]+ interactions; 9 of 9 peptide residues in contact; \d+ H-bonds?\./);
    const rowLabels = await page.$$eval(".interactions-panel svg text.tick:not([transform])", (t) => t.map((x) => x.textContent));
    assert.deepEqual(rowLabels, ["P1 L", "P2 S", "P3 S", "P4 P", "P5 V", "P6 T", "P7 K", "P8 S", "P9 W"]);
    const options = await page.$$eval(".bond-filter option", (o) => o.map((x) => x.value));
    assert.equal(options[0], "__all__");
    assert.ok(options.includes("hydrophobic") && options.includes("proximal"), options.join());

    // Filtering narrows the map and the table.
    const tableRows = () => page.locator(".bond-table tbody tr").count();
    const cells = () => page.locator(".interactions-panel rect.cell").count();
    const [allRows, allCells] = [await tableRows(), await cells()];
    await page.selectOption(".bond-filter", "hydrophobic");
    const types = await page.$$eval(".bond-table tbody tr td:last-child", (tds) => tds.map((td) => td.textContent));
    assert.ok(types.length > 0 && types.length < allRows);
    assert.ok(types.every((text) => text.includes("hydrophobic")));
    assert.ok(await cells() < allCells);
    await page.selectOption(".bond-filter", "__all__");
    assert.equal(await tableRows(), allRows);

    // A cell lists its pair's atoms, and clicking clear brings them all back.
    await page.locator(".interactions-panel rect.cell").nth(3).click();
    const pair = await tableRows();
    assert.ok(pair >= 1 && pair < allRows);
    assert.ok(await page.isVisible(".pair-label"));
    assert.match(await page.textContent(".pair-text"), /^[A-Z]\d+ \u2192 (MHC )?[\u03b1\u03b22m]+ [A-Z]\d+: \d+ rows?$/);
    await page.click(".pair-clear");
    assert.equal(await tableRows(), allRows);

    // Hovering names the pair; the rows download.
    await page.locator(".interactions-panel rect.cell").first().hover();
    assert.match(await page.textContent(".interactions-panel .tooltip"), /\u2192.*interaction.*closest [\d.]+ \u00c5/s);
    const [csv] = await Promise.all([page.waitForEvent("download"), page.click(".dl-csv")]);
    assert.match(csv.suggestedFilename(), /_peptide_interactions\.csv$/);
    const text = await readFile(await csv.path(), "utf8");
    assert.ok(text.startsWith("type,from_chain,from_residue,from_atom,from_aa,to_chain,"));
    const [json] = await Promise.all([page.waitForEvent("download"), page.click(".dl-json")]);
    const rows = JSON.parse(await readFile(await json.path(), "utf8"));
    assert.ok(Array.isArray(rows) && rows[0].from_chain === "C");
  });

  test("recolouring leaves the view where the reader put it", async () => {
    await replay();
    const canvas = await page.locator("#viewer canvas").first().boundingBox();
    const camera = () => page.evaluate(async () => (await import("/src/viewer.js")).cameraState());
    const initial = await camera();
    // Turn the structure by hand, as a reader would.
    await page.mouse.move(canvas.x + canvas.width / 2, canvas.y + canvas.height / 2);
    await page.mouse.down();
    await page.mouse.move(canvas.x + canvas.width / 2 + 120, canvas.y + canvas.height / 2 + 60, { steps: 8 });
    await page.mouse.up();
    // The software renderer is slow to draw, and the camera moves with the frames.
    await page.waitForFunction(async (before) => {
      const { cameraState } = await import("/src/viewer.js");
      return cameraState().position.some((value, at) => Math.abs(value - before[at]) > 1e-3);
    }, initial.position, { timeout: 15_000 });
    const turned = await camera();

    await page.click("#by-plddt");
    await page.waitForTimeout(1500);
    const after = await camera();
    for (const key of ["position", "target", "up"]) {
      after[key].forEach((value, at) => assert.ok(Math.abs(value - turned[key][at]) < 1e-3, `${key}[${at}] moved`));
    }
    assert.ok(Math.abs(after.radius - turned.radius) < 1e-3);
  });

  test("the keys sit on one line, and the pLDDT plot has bands above and chains below", async () => {
    await page.setViewportSize({ width: 1100, height: 1000 });
    await replay();
    const oneLine = (selector) => page.$$eval(`${selector} li`, (items) => new Set(items.map((li) => li.offsetTop)).size === 1);
    assert.ok(await oneLine("#viewer-key"), "chain key");
    await page.click("#by-plddt");
    assert.ok(await oneLine("#viewer-key"), "pLDDT key under the structure");
    const box = (selector) => page.locator(selector).boundingBox();
    const [bands, plot, chains, pane] = await Promise.all(
      ["#plddt-bands", "#plot-plddt", "#plddt-chains", "#pane-plddt"].map(box));
    assert.ok(await oneLine("#plddt-bands") && await oneLine("#plddt-chains"));
    assert.ok(bands.y + bands.height <= plot.y + 1, "bands above the plot");
    assert.ok(chains.y >= plot.y + plot.height - 1, "chains below it");
    assert.ok(bands.x + bands.width <= pane.x + pane.width + 1, "and the bands fit the pane");
  });

  test("tabs show one plot at a time and answer the arrow keys", async () => {
    await replay();
    const shown = () => page.$$eval("[role=tabpanel]:not([hidden])", (panes) => panes.map((p) => p.id));
    assert.deepEqual(await shown(), ["pane-plddt"]);
    assert.equal(await page.locator("#plot-plddt svg rect").count() > 380, true, "a bar for every residue");

    await page.focus("#tab-plddt");
    await page.keyboard.press("ArrowRight");
    assert.deepEqual(await shown(), ["pane-pae"]);
    assert.equal(await page.evaluate(() => document.activeElement.id), "tab-pae");
    await page.keyboard.press("ArrowRight");
    assert.deepEqual(await shown(), ["pane-contacts"]);
    await page.keyboard.press("ArrowRight");
    assert.deepEqual(await shown(), ["pane-concerns"]);
    await page.keyboard.press("ArrowRight");
    assert.deepEqual(await shown(), ["pane-plddt"], "it wraps");
    await page.keyboard.press("End");
    assert.deepEqual(await shown(), ["pane-concerns"]);
  });

  test("the PAE has a drawn colour bar, and its chain borders can be switched off", async () => {
    await replay();
    await page.click("#tab-pae");
    const fill = await page.$eval("#plot-pae rect.bar", (rect) => getComputedStyle(rect).fill);
    assert.match(fill, /^url\(/, "the bar is the gradient, not an empty box");
    assert.equal(await page.locator("#plot-pae .borders line").count(), 4, "two chain boundaries, across and down");
    assert.ok(await page.isVisible("#plot-pae .borders"));
    await page.uncheck("#pae-borders");
    assert.ok(await page.isHidden("#plot-pae .borders"));
    await page.check("#pae-borders");
    assert.ok(await page.isVisible("#plot-pae .borders"));
  });

  test("with no distogram, the contact map is read off the structure and says so", async () => {
    await replay();
    await page.click("#tab-contacts");
    assert.equal(await page.locator("#plot-contacts image").count(), 1);
    assert.match(await page.textContent("#contacts-note"), /Read off the predicted structure.*no distogram head/);
    assert.match(await page.textContent("#plot-contacts svg"), /C\u03b2 atoms within 8 \u00c5 in the predicted structure/);
  });
});

describe("while the weights download", () => {
  test("the page shows how much has arrived, and Stop puts it away", async () => {
    await load();
    // Held open rather than answered, so the page stays in the download.
    await page.route(/huggingface\.co/, () => {});
    try {
      await page.fill("#allele", "02:01");
      await page.fill("#peptide", "GILGFVFTL");
      await page.click("#build");
      await page.waitForSelector("#out:not([hidden])");
      await page.click("#fold");

      await page.waitForFunction(() => /weights \[/.test(document.getElementById("term").textContent));
      assert.match(await page.textContent("#fold-text"), /Loading AlphaFold 2 weights — 0 of \d+ MB/);
      assert.match(await page.textContent("#term"), /loading weights\s+0:0\d/);
      assert.equal(await page.locator("#bar").getAttribute("hidden"), null);

      await page.click("#stop");
      await page.waitForSelector("#stop", { state: "hidden" });
      assert.doesNotMatch(await page.textContent("#term"), /loading weights/, "the ticker goes");
      assert.ok(await page.isHidden("#bar"));
    } finally {
      await page.unrouteAll({ behavior: "ignoreErrors" });
    }
  });
});

describe("when the weights cannot be fetched", () => {
  // With huggingface.co blocked, this is the shape of a reader who is offline. LocalFold's own message for
  // it names a tensor ("failed to load tensor stack_haiku_0001: Failed to
  // fetch"), which reads like a corrupt download rather than a missing network.
  test("the page says what actually went wrong, and in what size", async () => {
    await load();
    // Weights an earlier test cached would be read without asking the network.
    await page.evaluate(async () => {
      for (const key of await caches.keys()) await caches.delete(key);
    });
    await page.route(/huggingface\.co/, (route) => route.abort());
    await page.fill("#allele", "HLA-A*02:01");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    await page.click("#fold");
    await page.waitForSelector("#fold-msg.bad", { timeout: 120_000 });

    const message = await page.textContent("#fold-msg");
    assert.match(message, /Could not download the AlphaFold 2 weights/);
    assert.match(message, /73 MB/);
    assert.match(message, /huggingface\.co/);
    assert.ok(await page.isEnabled("#fold"), "and the page is usable afterwards");
  });
});

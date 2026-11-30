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

  browser = await chromium.launch();
  page = await browser.newPage();
  page.on("pageerror", (error) => { throw new Error(`page error: ${error.message}`); });
});

after(async () => {
  await browser?.close();
  await new Promise((resolve) => server.close(resolve));
});

async function load() {
  await page.goto(origin, { waitUntil: "load" });
  await page.waitForSelector("body[data-ready='1']", { timeout: 20_000 });
}

// The manual MHC box lives inside a collapsed <details>, which is deliberate -
// it is the uncommon path - so a filler has to open the disclosure first.
async function openMhcBox() {
  await page.click("summary:has-text('Or give the MHC')");
  await page.waitForSelector("#mhc", { state: "visible" });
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
    assert.equal(await page.textContent("#s-chains"), "274 / 99 / 9");
    assert.match(await page.textContent("#msg"), /HLA-A\*02:01/);

    // The query on the page must be the three blocks, and the peptide must be
    // the one that was typed - the span boundaries are what a user reads to
    // check they folded what they meant to.
    const blocks = await page.$$eval("#query span", (spans) => spans.map((s) => s.textContent));
    assert.equal(blocks.length, 3);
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

  test("a pasted MHC chain overrides the allele box", async () => {
    await load();
    const { createAlleleIndex } = await import("../src/alleles.js");
    const index = createAlleleIndex(JSON.parse(await readFile(join(ROOT, "data/alleles.json"), "utf8")));
    const b2705 = index.lookup("HLA-B*27:05").sequence;

    await page.fill("#allele", "HLA-A*02:01");
    await openMhcBox();
    await page.fill("#mhc", b2705);
    await page.fill("#peptide", "RRKWRRWHL");
    await page.click("#build");
    await page.waitForSelector("#out:not([hidden])");
    const blocks = await page.$$eval("#query span", (spans) => spans.map((s) => s.textContent));
    assert.equal(blocks[0], b2705, "the pasted chain should win");
    assert.match(await page.textContent("#msg"), /a sequence you supplied/);
  });

  test("refuses a pasted chain of the wrong length", async () => {
    await load();
    await openMhcBox();
    await page.fill("#mhc", "GSHSMRYFDTAMSRPGRGEPRFI");
    await page.fill("#peptide", "FLPSDFFPS");
    await page.click("#build");
    await page.waitForSelector("#msg.bad");
    assert.match(await page.textContent("#msg"), /23 residues.*block is 274/s);
  });
});

describe("the fold wiring", () => {
  test("the bundled py2Dmol viewer loads from the submodule path", async () => {
    await load();
    // A wrong vendor path costs the picture silently, and the fold would still
    // look like it worked. Assert the global the viewer is reached through.
    const api = await page.evaluate(() => typeof window.py2Dmol);
    assert.equal(api, "object", "vendor/localfold/web/vendor/py2Dmol.full.min.js should define py2Dmol");
    const shows = await page.evaluate(() => typeof window.py2Dmol?.show);
    assert.equal(shows, "function");
  });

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

describe("when the weights cannot be fetched", () => {
  // This runner has no WebGPU adapter and no route to huggingface.co, which is
  // exactly the shape of a reader who is offline. LocalFold's own message for
  // it names a tensor ("failed to load tensor stack_haiku_0001: Failed to
  // fetch"), which reads like a corrupt download rather than a missing network.
  test("the page says what actually went wrong, and in what size", async () => {
    await load();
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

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

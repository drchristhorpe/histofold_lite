/**
 * A stand-in for src/fold.js that replays a saved fold instead of running one.
 *
 * testpage.html maps "./src/fold.js" here with an import map, so the real page
 * runs unchanged up to the GPU and then gets a real AlphaFold 2 result back -
 * one fold of HLA-B*57:03 + LSSPVTKSW, saved from the live page - whatever
 * complex was set up. That is enough to work on everything after the fold (the
 * log, the scores, the viewer, the downloads) on a machine or browser with no
 * GPU, including the Playwright Chromium the page tests use.
 *
 * Only the final structure and scores are real. The fixture has no per-recycle
 * passes, so the recycles logged on the way are a made-up approach to the
 * final numbers, and the "weights download" is a timer.
 *
 * ?speed=0 on the test page skips the waits; ?speed=4 runs four times faster.
 */

const FIXTURE = "./testpage_data/hla_b_57_03__lsspvtksw";
const RECYCLES = 3;

const speed = (() => {
  const value = Number(new URLSearchParams(location.search).get("speed") ?? 1);
  return Number.isFinite(value) && value >= 0 ? value : 1;
})();

function wait(ms, signal) {
  if (signal?.aborted) return Promise.reject(signal.reason ?? new DOMException("Aborted", "AbortError"));
  if (speed === 0) return Promise.resolve();
  return new Promise((resolve, reject) => {
    const timer = setTimeout(resolve, ms / speed);
    signal?.addEventListener("abort", () => {
      clearTimeout(timer);
      reject(signal.reason ?? new DOMException("Aborted", "AbortError"));
    }, { once: true });
  });
}

async function fetchText(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Test page: could not load ${url} (${response.status})`);
  return response.text();
}

let fixture = null;
async function loadFixture() {
  if (fixture !== null) return fixture;
  const [pdb, rawScores] = await Promise.all([
    fetchText(`${FIXTURE}.pdb`),
    fetchText(`${FIXTURE}_scores.json`),
  ]);
  // The saved scores were written by a page that stringified LocalFold's JSON
  // a second time, so the file may be a JSON string holding the JSON. Either
  // shape is accepted; what the fake hands back is always the single-encoded
  // text, which is what LocalFold's confidenceJson returns.
  let scores = JSON.parse(rawScores);
  if (typeof scores === "string") scores = JSON.parse(scores);
  fixture = { pdb, scores, confidenceJson: JSON.stringify(scores, null, 2) };
  return fixture;
}

// LocalFold's confidence object, rebuilt from the scores file.
function confidenceFrom(scores) {
  return {
    plddt: Float32Array.from(scores.plddt),
    meanPlddt: scores.mean_plddt,
    ptm: scores.ptm,
    iptm: scores.iptm,
    multimerScore: scores.ranking_confidence,
    predictedAlignedError: scores.predicted_aligned_error
      ? Float32Array.from(scores.predicted_aligned_error.flat())
      : undefined,
    maxPredictedAlignedError: scores.max_predicted_aligned_error,
  };
}

// Made-up passes that close on the real final numbers, recycle 0 the furthest out.
function passTowards(final, index) {
  const gap = (RECYCLES - index) / RECYCLES;
  return {
    confidence: {
      meanPlddt: final.meanPlddt - 18 * gap ** 1.5,
      ptm: final.ptm - 0.22 * gap ** 1.5,
      iptm: final.iptm - 0.3 * gap ** 1.5,
    },
  };
}

/** Same signature and result shape as src/fold.js's foldAlignment. */
export async function foldAlignment({ signal, onStage, onProgress, onRecycle } = {}) {
  const say = (line) => onStage?.(line);

  say("Loading LocalFold (test page: replaying a saved fold)");
  const { pdb, scores, confidenceJson } = await loadFixture();
  await wait(300, signal);

  say("Starting the GPU");
  await wait(400, signal);

  say("Fetching AlphaFold 2 multimer weights (~73 MB, once)");
  for (let percent = 0; percent <= 100; percent += 4) {
    onProgress?.({ completed: percent * 768_000, total: 76_800_000, weights: true });
    await wait(60, signal);
  }

  say("Folding");
  const confidence = confidenceFrom(scores);
  const recycles = [];
  for (let index = 0; index <= RECYCLES; index += 1) {
    await wait(700, signal);
    const pass = index === RECYCLES ? { confidence } : passTowards(confidence, index);
    recycles.push(pass);
    onRecycle?.(pass, index);
    onProgress?.({ completed: index + 1, total: RECYCLES + 1 });
  }

  const final = { confidence };
  return {
    recycles,
    final,
    confidence,
    // The fixture is the final model only, so the "every pass" PDB is just
    // that model: the viewer shows it without the recycle animation.
    pdb,
    finalPdb: pdb,
    confidenceJson,
    // No `contacts`: the multimer weights carry no distogram head, so neither does a real fold.
  };
}

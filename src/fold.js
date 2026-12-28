/**
 * Folding a spliced pMHC alignment with LocalFold's AlphaFold 2 multimer.
 *
 * This module is split in two on purpose:
 *
 *   - `multimerFoldOptions` is PURE. It builds the options object the driver
 *     takes, and it is covered by tests.
 *   - `foldAlignment` imports LocalFold and calls the GPU. It cannot be tested
 *     without a GPU, so it is kept as thin as it can be - it resolves a module,
 *     loads weights, calls one method, and returns what comes back.
 *
 * Everything decided here is decided in the tested half.
 *
 * 🔴 THE MULTIMER REGIME IS NOT OPTIONAL AND IT IS NOT THE DEFAULT. LocalFold's
 * own page sets four fields on a multimer fold - `outerProductMeanFirst`,
 * `positionScale`, `chainAware` and `chainSequences` (web/app.js) - and the
 * driver accepts an options object without them, folding the complex through
 * the monomer's regime and returning a plausible structure. A pMHC is three
 * chains; folding it without these is folding the wrong thing quietly.
 */

/**
 * What LocalFold's page folds AlphaFold 2 with, unless a dial is moved.
 *
 * `maxMsaSequences` is 508 rather than 512 because AlphaFold 2's monomer config
 * asks for 512 MSA clusters and spends four of them on templates - LocalFold's
 * `maxMsaConfig` makes the same substitution, and matching it is what lets a
 * fold here be compared with one from that page.
 */
export const AF2_MULTIMER_DEFAULTS = Object.freeze({
  recycles: 3,
  randomSeed: 42,
  maxMsaSequences: 508,
  maxExtraSequences: 1024,
  tolerance: 0,
});

// LocalFold keeps the callback it was first given for as long as the download
// lasts, which can be longer than the fold that asked: Stop abandons the wait,
// not the download. So it is handed one forwarder, pointed at whichever fold is
// waiting now, or at nothing.
let weightsListener = null;
const forwardWeights = ({ loadedBytes, totalBytes }) => {
  weightsListener?.({ completed: loadedBytes, total: totalBytes, weights: true });
};

/** The LocalFold modules this needs, relative to this file. */
const MODULES = Object.freeze({
  model: "../vendor/localfold/web/model.js",
  driver: "../vendor/localfold/webgpu/af2/multimer/model.js",
  webgl2: "../vendor/localfold/web/af2-webgl2.js",
  results: "../vendor/localfold/web/prediction-results.js",
});

/**
 * The options object `predictA3m` takes for an AlphaFold 2 MULTIMER fold.
 *
 * @param {object} input
 * @param {readonly string[]} input.chainSequences the chains, in query order
 * @param {object} [input.settings] overrides on AF2_MULTIMER_DEFAULTS
 * @param {AbortSignal} [input.signal]
 * @param {unknown} [input.distogram] `weights.distogram`, for the contact map
 * @returns {object} the options, with the multimer regime set
 */
export function multimerFoldOptions({ chainSequences, settings = {}, signal, distogram }) {
  if (!Array.isArray(chainSequences) || chainSequences.length === 0) {
    throw new TypeError("chainSequences must be a non-empty array");
  }
  for (const [at, chain] of chainSequences.entries()) {
    if (typeof chain !== "string" || chain.length === 0) {
      throw new TypeError(`chain ${at + 1} is not a non-empty string`);
    }
  }
  // 🔴 A ONE-CHAIN "COMPLEX" IS REFUSED RATHER THAN FOLDED. The multimer graph
  // with a single chain is a configuration nothing here produces and nothing
  // here has checked; a pMHC is always three.
  if (chainSequences.length < 2) {
    throw new Error("the multimer graph wants at least 2 chains");
  }

  const unknown = Object.keys(settings).filter((key) => !(key in AF2_MULTIMER_DEFAULTS));
  if (unknown.length > 0) {
    // An ignored setting is a dial that appears to work. See LocalFold's own
    // allow-list trap, which it records having hit four times.
    throw new Error(`unknown fold setting(s): ${unknown.join(", ")}`);
  }

  const resolved = { ...AF2_MULTIMER_DEFAULTS, ...settings };
  for (const [key, value] of Object.entries(resolved)) {
    if (!Number.isFinite(value) || value < 0) {
      throw new Error(`${key} must be a non-negative number, not ${JSON.stringify(value)}`);
    }
  }
  if (!Number.isInteger(resolved.recycles)) {
    throw new Error(`recycles must be a whole number, not ${resolved.recycles}`);
  }

  return {
    ...resolved,
    chainLengths: chainSequences.map((chain) => chain.length),
    signal,
    contacts: distogram,
    // No template: a HISTOFold fold is the alignment's answer, and a template
    // would be a second, unmeasured input.
    template: undefined,
    // Nothing here continues a previous fold's recycles.
    resume: undefined,
    resumable: false,
    // --- the multimer regime (web/app.js) ---
    outerProductMeanFirst: true,
    positionScale: 20,
    chainAware: true,
    chainSequences: [...chainSequences],
  };
}

/**
 * Resolve LocalFold's modules against this file's own location, so the page
 * that imports this does not have to know where the submodule sits.
 */
function moduleUrl(which) {
  return new URL(MODULES[which], import.meta.url).href;
}

function contactsOf(results, prediction) {
  const probabilities = prediction.final?.contactProbs ?? prediction.recycles.at(-1)?.contactProbs;
  if (probabilities === undefined) return undefined;
  try {
    return results.contactMapFor(probabilities, undefined);
  } catch {
    return undefined;
  }
}

/**
 * Fold a spliced alignment.
 *
 * 🔴 UNTESTED BY ANY SUITE HERE, because it needs a GPU. Everything it decides
 * comes from `multimerFoldOptions`, which is tested; what is left is the wiring.
 *
 * @param {object} input
 * @param {string} input.a3m the spliced alignment, query first
 * @param {readonly string[]} input.chainSequences the chains, in query order
 * @param {object} [input.settings] overrides on AF2_MULTIMER_DEFAULTS
 * @param {AbortSignal} [input.signal]
 * @param {(stage: string) => void} [input.onStage] a line for the reader
 * @param {(progress: {completed: number, total: number, weights?: boolean}) => void} [input.onProgress]
 *   recycle progress, or with `weights` set, bytes of the weights download
 * @param {(pass: object, index: number) => void} [input.onRecycle]
 * @returns {Promise<{recycles: object[], final: object, pdb: string, confidence: object,
 *   contacts?: {data: Uint8Array, n: number}}>}
 */
export async function foldAlignment({
  a3m, chainSequences, settings, signal, onStage, onProgress, onRecycle,
}) {
  const say = (line) => onStage?.(line);

  say("Loading LocalFold");
  const [{ getDevice, loadModel }, results] = await Promise.all([
    import(moduleUrl("model")),
    import(moduleUrl("results")),
  ]);

  // WebGPU where there is any, and LocalFold's WebGL2 driver where there is
  // not. The WebGL2 driver takes no device, which is the whole of the
  // difference at this level.
  say("Starting the GPU");
  let device = null;
  let webgl2 = false;
  try {
    device = await getDevice();
  } catch (error) {
    say("No WebGPU - falling back to WebGL2");
    webgl2 = true;
    if (signal?.aborted) throw error;
  }

  // 🔴 THE WEIGHTS ARE ~73 MiB AND COME FROM THE NETWORK ONCE. The browser
  // caches them, so this is a first-fold cost, but it IS a cost and the reader
  // should be told rather than watching a still progress bar.
  say("Fetching AlphaFold 2 multimer weights (~73 MB, once)");
  let model;
  try {
    weightsListener = onProgress ?? null;
    model = await loadModel("msa", forwardWeights, signal, "multimer");
  } catch (error) {
    if (signal?.aborted) throw error;
    // 🔴 LOCALFOLD'S OWN MESSAGE NAMES A TENSOR, WHICH IS NO USE TO A READER.
    // The commonest cause by far is that the weights could not be fetched -
    // offline, or a network that blocks huggingface.co - and "failed to load
    // tensor stack_haiku_0001: Failed to fetch" reads like a corrupt file.
    const cause = String(error?.message ?? error);
    if (/failed to fetch|networkerror|load failed|err_/i.test(cause)) {
      throw new Error(
        "Could not download the AlphaFold 2 weights (~73 MB, from huggingface.co)."
        + " Check the connection and try again - they are cached by the browser"
        + ` once they arrive. The underlying error was: ${cause}`,
      );
    }
    throw error;
  } finally {
    weightsListener = null;
  }

  const driver = webgl2
    ? new (await import(moduleUrl("webgl2"))).AlphaFoldWebGl2({ graph: "multimer" })
    : new (await import(moduleUrl("driver"))).AlphaFoldUnifiedGpu(device);

  const options = multimerFoldOptions({
    chainSequences, settings, signal, distogram: model.weights.distogram,
  });

  say("Folding");
  const prediction = await driver.predictA3m(
    a3m, model.weights, model.featureTables, options, model.paeBreaks,
    onRecycle, onProgress,
  );

  const query = chainSequences.join("");
  return {
    recycles: prediction.recycles,
    final: prediction.final,
    confidence: prediction.final.confidence,
    // Every pass as one multi-model PDB, which is what makes a viewer animate
    // the recycles rather than show only the answer.
    pdb: results.recyclesToPdb(query, prediction.recycles, options.chainLengths),
    finalPdb: results.predictionToPdb(
      query, prediction.final.structure, prediction.final.confidence.plddt, options.chainLengths,
    ),
    confidenceJson: results.confidenceJson(query, prediction.final.confidence),
    // The distogram's contact probabilities for the last pass, as LocalFold's
    // own page draws them. 🔴 ABSENT FOR EVERY MULTIMER FOLD SO FAR: the pinned
    // multimer bundle has no `distogramHead` section (its manifest names none),
    // so `weights.distogram` is undefined and the driver is never asked for
    // contacts. The page reads a map off the structure instead (src/contacts.js).
    contacts: contactsOf(results, prediction),
  };
}

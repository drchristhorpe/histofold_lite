/**
 * Amber relaxation of a predicted structure, through the vendored
 * openmm-relax worker (vendor/openmm-relax): AlphaFold's own relax pipeline -
 * PDBFixer, restrained amber99sb minimisation, a violation check and up to
 * three outer iterations - running in Pyodide, on the CPU, off the main thread.
 *
 * The worker is started on first use and kept, because loading its runtime is
 * ~20 MB and a few seconds; later relaxes reuse it. Stopping a relax has to
 * terminate it (the minimiser is one synchronous call with no way in), so the
 * next relax pays the load again.
 */

const WORKER_URL = new URL("../vendor/openmm-relax/worker.mjs", import.meta.url);

let worker = null;
let ready = null;   // Promise of the worker's "ready" info
let pending = null; // { resolve, reject, onLog } for the relax in flight
let failLoad = null; // rejects `ready` while the runtime is still loading

function stopWorker(reason) {
  worker?.terminate();
  worker = null;
  ready = null;
  failLoad?.(reason);
  failLoad = null;
  if (pending !== null) {
    pending.reject(reason);
    pending = null;
  }
}

function startWorker() {
  if (ready !== null) return ready;
  worker = new Worker(WORKER_URL, { type: "module" });
  ready = new Promise((resolve, reject) => {
    failLoad = reject;
    worker.onmessage = ({ data }) => {
      if (data.type === "ready") {
        failLoad = null;
        resolve(data);
      }
      else if (data.type === "progress") pending?.onLog?.(String(data.message).trim());
      else if (data.type === "result") {
        pending?.resolve(data.result);
        pending = null;
      } else if (data.type === "error") {
        const error = new Error(`Relaxation failed: ${data.message}`);
        if (pending !== null) {
          pending.reject(error);
          pending = null;
        } else {
          // Failed while loading: reset, so the next relax tries afresh.
          stopWorker(error);
        }
      }
    };
    worker.onerror = (event) => {
      const error = new Error(`The relaxation worker failed to start: ${event.message ?? "unknown error"}`);
      reject(error);
      stopWorker(error);
    };
  });
  // Eight threads is where the engine stops getting faster on a 382-residue
  // complex, and leaves the rest of the machine usable.
  const threads = Math.max(1, Math.min(navigator.hardwareConcurrency || 4, 8));
  worker.postMessage({ type: "init", threads });
  return ready;
}

/** Whether the fast, threaded engine is available to this page. */
export function relaxIsThreaded() {
  return globalThis.crossOriginIsolated === true;
}

/**
 * Relax a PDB. Resolves with relax_af2.run's result: relaxed_pdb, n_residues,
 * outer_iterations, remaining_violating_residues, initial_energy_kcal,
 * final_energy_kcal, rmsd_A (heavy-atom shift, last iteration), wall_s, plus
 * `engine`, the minimiser that ran.
 *
 * @param {string} pdb
 * @param {{signal?: AbortSignal, onStage?: (line: string) => void, onLog?: (line: string) => void}} [options]
 */
export async function relaxPdb(pdb, { signal, onStage, onLog } = {}) {
  if (signal?.aborted) throw signal.reason ?? new DOMException("Aborted", "AbortError");
  const onAbort = () => stopWorker(signal.reason ?? new DOMException("Aborted", "AbortError"));
  signal?.addEventListener("abort", onAbort, { once: true });
  try {
    if (ready === null) onStage?.("Loading the relaxation runtime (OpenMM in WebAssembly, ~20 MB, once)");
    const info = await startWorker();
    onStage?.(`Relaxing with Amber - ${info.engine}`);
    const result = await new Promise((resolve, reject) => {
      pending = { resolve, reject, onLog };
      worker.postMessage({ type: "relax", pdb });
    });
    return { ...result, engine: info.engine };
  } finally {
    signal?.removeEventListener("abort", onAbort);
  }
}

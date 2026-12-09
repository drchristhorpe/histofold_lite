// Web Worker: Pyodide + AlphaFold's relax pipeline (vendored, JAX-free).
// Minimisation runs in the multithreaded OpenMM CPU-platform engine when the page
// is cross-origin isolated (SharedArrayBuffer available); otherwise it falls back
// to the single-threaded OpenMM Reference platform inside Pyodide.
import { loadPyodide } from "./pyodide/pyodide.mjs";

const base = new URL(".", import.meta.url).href;
let ready = null;

async function init(threadsWanted) {
  const t0 = performance.now();
  const py = await loadPyodide({ indexURL: base + "pyodide/" });
  await py.loadPackage(["numpy", "biopython"]);
  const zip = await (await fetch(base + "site-packages.zip")).arrayBuffer();
  py.unpackArchive(zip, "zip", { extractDir: "/lib/python3.14/site-packages" });

  let engine = null, reason = "";
  if (self.crossOriginIsolated) {
    try {
      const { loadEngine } = await import("./engine/omm_engine_api.mjs");
      engine = await loadEngine(threadsWanted);
      self.ommEngineMinimize = (xml, pos, tol, maxIt) => engine.minimize(xml, pos, tol, maxIt);
    } catch (e) {
      reason = "engine failed to load: " + (e.message || e);
    }
  } else {
    reason = "page is not cross-origin isolated (needs COOP/COEP headers)";
  }
  self.ommProgress = (msg) => postMessage({ type: "progress", message: msg });
  await py.runPythonAsync(`
import warnings
warnings.filterwarnings("ignore")
import numpy as np, js, openmm, relax_af2

def _engine_minimize(xml, xyz, tol, maxit):
    r = js.ommEngineMinimize(xml, js.Float64Array.new(xyz.ravel().tolist()), tol, maxit)
    return np.asarray(r.positions.to_py()), r.eInit, r.eFinal
`);
  const info = {
    type: "ready",
    version: py.runPython("openmm.__version__"),
    engine: engine ? `OpenMM CPU platform, ${engine.threads} threads (WebAssembly SIMD)` : "OpenMM Reference platform, 1 thread",
    fallbackReason: reason,
    loadSeconds: (performance.now() - t0) / 1000,
  };
  postMessage(info);
  return { py, useEngine: !!engine };
}

onmessage = async (ev) => {
  try {
    if (ev.data.type === "init") {
      ready = ready || init(ev.data.threads);
      await ready;
      return;
    }
    const { py, useEngine } = await ready;
    if (ev.data.type !== "relax") return;
    py.globals.set("PDB_IN", ev.data.pdb);
    py.globals.set("USE_ENGINE", useEngine);
    const out = await py.runPythonAsync(`
import json
r = relax_af2.run(PDB_IN, "Reference",
                  external_minimizer=_engine_minimize if USE_ENGINE else None,
                  progress=js.ommProgress)
json.dumps(r)
`);
    postMessage({ type: "result", result: JSON.parse(out) });
  } catch (e) {
    postMessage({ type: "error", message: String(e && e.message ? e.message : e).slice(-2000) });
  }
};

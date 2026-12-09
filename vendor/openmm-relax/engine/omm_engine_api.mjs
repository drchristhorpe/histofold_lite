// JS wrapper around the threaded OpenMM engine. The call is synchronous: the
// calling thread (a Web Worker or Node) blocks while the engine's pthreads work.
import createOmmEngine from "./omm_engine.mjs";

export async function loadEngine(threads) {
  const M = await createOmmEngine({ ommThreads: threads });
  const minimize = M.cwrap("omm_minimize", "number",
    ["number", "number", "number", "number", "number", "number", "number", "number", "number"]);
  return {
    threads,
    version: M.UTF8ToString(M.ccall("omm_version", "number", [], [])),
    /** positions: Float64Array (3N, nm); tolerance in kJ/mol/nm. Returns
     *  {positions: Float64Array, eInit, eFinal} with energies in kJ/mol. */
    minimize(systemXml, positions, tolerance, maxIterations) {
      const n = positions.length / 3;
      const xmlPtr = M.stringToNewUTF8(systemXml);
      const posPtr = M._malloc(positions.length * 8);
      const outPtr = M._malloc(16);
      const errPtr = M._malloc(1024);
      try {
        M.HEAPF64.set(positions, posPtr / 8);
        const rc = minimize(xmlPtr, posPtr, n, tolerance, maxIterations, threads, outPtr, errPtr, 1024);
        if (rc !== 0) throw new Error("OpenMM engine: " + M.UTF8ToString(errPtr));
        return {
          positions: M.HEAPF64.slice(posPtr / 8, posPtr / 8 + positions.length),
          eInit: M.HEAPF64[outPtr / 8],
          eFinal: M.HEAPF64[outPtr / 8 + 1],
        };
      } finally {
        M._free(xmlPtr); M._free(posPtr); M._free(outPtr); M._free(errPtr);
      }
    },
  };
}

# openmm-relax (vendored)

AlphaFold's own Amber relax (`alphafold/relax`, Apache-2.0, JAX removed) running
in the browser: Pyodide in a Web Worker, with OpenMM 8.2 compiled to
WebAssembly. Copied from the `web/` folder of the sibling `openmm-wasm-relax`
project, which is not a git repository, so it cannot be a submodule the way
LocalFold is.

| File | What it is |
|---|---|
| `worker.mjs` | The worker: loads Pyodide, unpacks the Python packages, relaxes a PDB |
| `pyodide/` | Pyodide 314.0.8 runtime, with numpy and biopython wheels |
| `site-packages.zip` | OpenMM's Python layer, PDBFixer, AlphaFold's relax code and `relax_af2.py` |
| `engine/` | The multithreaded OpenMM CPU-platform minimiser (WebAssembly SIMD + pthreads) |
| `LICENSE-alphafold` | AlphaFold's licence, covering the relax code in `site-packages.zip` |

Unchanged from the source. To update, copy those files across again from
`openmm-wasm-relax/web/`. `src/relax.js` is the only thing in this repository
that talks to it.

The threaded engine needs `SharedArrayBuffer`, which a browser only gives a page
served cross-origin isolated (COOP `same-origin` + COEP `require-corp`). Without
those headers the worker falls back to OpenMM's single-threaded Reference
platform, about 8x slower.

**This page is deliberately served without them for now.** On macOS in Chrome
158 the threaded engine starts its minimisation and never finishes: Chrome's
threads sit idle, and the openmm-wasm-relax project's own page hangs the same
way on its own example (which its README times at 27 s). The Reference
fallback works: that example relaxed in 168 s on one thread. Turn the headers
back on once the engine is fixed upstream.

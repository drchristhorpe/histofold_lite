# histo-contacts (vendored)

`histo_contacts_lite/` is the engine of the sibling `histo_contacts_lite`
project (commit 2efa456), copied unchanged: a pure Python + numpy port of the
PDBe Arpeggio contact classification, which reproduces the output of the
[histo-contacts](https://github.com/drchristhorpe/histo_contacts) CLI row for
row. It runs in Pyodide, in `src/contacts-worker.js`, on the Pyodide runtime
already vendored for the Amber relax (`vendor/openmm-relax/pyodide`), so nothing
is fetched from a CDN. `src/contacts-engine.js` is the only thing that talks to
the worker.

Re-copy the six `.py` files if the sibling changes.

## Licence

**Unresolved.** PDBe Arpeggio is GPL-3.0, and the sibling project says that
`tables.py` and the rule logic in `engine.py` are derived from it, so this is a
derivative work of Arpeggio, and the sibling has no licence file yet. This
repository is MIT. Shipping GPL-3.0-derived code inside an MIT project means
the combined work is distributed under GPL-3.0 terms; settle that (relicense
this project, keep the contacts engine as a separately-licensed optional
download, or replace the engine) before this is published or released.

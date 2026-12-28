/**
 * Putting a predicted structure into the standard coordinate frame.
 *
 * AlphaFold writes every prediction in its own arbitrary frame, so two folds
 * cannot be laid over one another, or compared, until they share one. The frame
 * is 1hhk's, and the fit is histo-aligner's: a sequence-guided alignment of the
 * MHC chain onto 1hhk, then a least-squares fit of the alpha-carbons at the
 * framework residues (3-13, 20-37, 43-48, 92-103, 110-127, 133-135 in 1hhk
 * numbering) - the floor of the antigen-binding domain, alpha1 and alpha2 -
 * with the same outlier rejection (2 A, up to 5 cycles).
 *
 * Only the MHC chain is fitted. The peptide and beta-2 microglobulin ride along
 * with the whole structure, so what is compared afterwards is where the peptide
 * sits in the groove and not how well it was fitted.
 *
 * The aligner is vendored whole (vendor/histo-aligner) and does the fitting; this
 * module only loads it and hands it the reference.
 */
import "../vendor/histo-aligner/core.js";

const REFERENCE_URL = new URL("../vendor/histo-aligner/class_i_1hhk.pdb", import.meta.url);

/** The chain the MHC alpha chain is written as, ahead of beta-2m and the peptide. */
export const MHC_CHAIN = "A";

let canonical = null;

/**
 * 1hhk, parsed once. `text` is for a caller with no fetch (a test); a page
 * leaves it out and the file is fetched.
 */
async function reference(text) {
  if (canonical !== null) return canonical;
  const { parseStructure, prepareCanonical } = globalThis.HistoCore;
  const source = text ?? await (async () => {
    const response = await fetch(REFERENCE_URL);
    if (!response.ok) throw new Error(`could not load the 1hhk reference (${response.status})`);
    return response.text();
  })();
  canonical = prepareCanonical(parseStructure(source, "class_i_1hhk.pdb"));
  return canonical;
}

/**
 * Superimpose a predicted pMHC onto 1hhk and rewrite its coordinates.
 *
 * @param {string} pdb a single-model PDB, MHC alpha chain as chain A
 * @param {{referencePdb?: string, chain?: string}} [options]
 * @returns {Promise<{pdb: string, rmsd: number, pairs: number, kept: number,
 *   rotation: number[][], translation: number[]}>}
 *   `rmsd` is the fit over the `kept` residues, of `pairs` matched
 * @throws if the MHC chain cannot be matched to 1hhk, rather than returning the
 *   structure in its old frame as though it had been moved
 */
export async function alignToStandardFrame(pdb, { referencePdb, chain = MHC_CHAIN } = {}) {
  const { parseStructure, alignParsed, writeStructure } = globalThis.HistoCore;
  const parsed = parseStructure(pdb, "prediction.pdb");
  const result = alignParsed(await reference(referencePdb), parsed, { chain });
  return {
    pdb: writeStructure(parsed, result.rotation, result.translation, "pdb"),
    rmsd: result.rmsd,
    pairs: result.frameworkMatchedCount,
    kept: result.atomCount,
    rotation: result.rotation,
    translation: result.translation,
  };
}

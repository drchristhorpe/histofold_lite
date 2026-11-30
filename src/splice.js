/**
 * Build a pMHC class I alignment by splicing a query into a HISTOFold template.
 *
 * This is the whole of the method, as code: the tuning lives in the template
 * file, not here. A template is ~2,266 rows of real pMHC complexes pre-aligned
 * to three fixed column blocks - MHC alpha, beta-2 microglobulin, peptide - and
 * all this module does is put the sequence being predicted into it as the query
 * row. Nothing is searched, nothing is fetched, and the template never changes.
 *
 * The template carries a ColabFold header declaring the block widths and the
 * chain cardinality:
 *
 *     #274,99,9<TAB>1,1,1
 *     ###                      <- the marker this module replaces
 *     >hla_b_27_05<TAB>beta2m<TAB>armilmthf
 *     GSHSMRYFHT...
 *
 * 🔴 THE HEADER IS THE ONLY THING THAT SAYS WHERE THE CHAINS DIVIDE, AND
 * LOCALFOLD THROWS IT AWAY. Its parser skips every line beginning with '#'
 * (shared/input/a3m.js), so a consumer handed only the a3m sees one 382-residue
 * protein. Fold that and you get a plausible-looking monomer that is
 * biologically meaningless. So this module returns the block widths it parsed
 * out of the header as `chains`, alongside the alignment, and a caller MUST
 * use them - that is what `chainsJoined` is for.
 */

// The residues a query may hold. IPD-IMGT/HLA canonical sequences use X for an
// undetermined position and nothing else outside the 20; a '-' is a GAP and is
// rejected here on purpose - see normaliseMhc in ./alleles.js, which strips
// them before truncation, because a gap in a query row has no meaning.
const RESIDUES = new Set("ACDEFGHIKLMNPQRSTVWXY");

const MARKER = "###";

// ColabFold's chain-id header for the query row of a paired alignment. Kept
// byte-for-byte as run_msa_predictions.py writes it, so one spliced file folds
// in both ColabFold and LocalFold and a parity comparison has nothing to
// explain away.
const QUERY_HEADER = ">101\t102\t103";

/**
 * Uppercase, with all whitespace removed.
 *
 * People paste sequences out of papers, FASTA files and spreadsheets, so they
 * arrive with newlines, spaces and lowercase in them. Normalising is not
 * leniency about the alphabet: anything that is not a residue after this still
 * raises.
 */
export function normaliseSequence(value, what) {
  if (typeof value !== "string") throw new TypeError(`${what} must be a string`);
  const cleaned = value.replace(/\s+/g, "").toUpperCase();
  for (const residue of cleaned) {
    if (!RESIDUES.has(residue)) {
      throw new Error(
        `${what} contains ${residue === "-" ? "a gap ('-')" : `'${residue}'`}, `
        + "which is not one of the 20 residues or X",
      );
    }
  }
  return cleaned;
}

/**
 * The three block widths and the chain cardinality a template declares.
 *
 * @param {string} template the a3m text
 * @returns {{ chains: number[], cardinality: number[] }}
 */
export function readTemplateHeader(template) {
  if (typeof template !== "string") throw new TypeError("template must be a string");
  const break_ = template.indexOf("\n");
  const firstLine = break_ === -1 ? template : template.slice(0, break_);
  if (!firstLine.startsWith("#")) {
    throw new Error("the template's first line is not a '#' header declaring the chain widths");
  }
  const [widths, counts] = firstLine.slice(1).trim().split(/\s+/);
  if (widths === undefined || counts === undefined) {
    throw new Error(`cannot read the template header: ${firstLine === "" ? "(empty)" : firstLine}`);
  }
  const chains = widths.split(",").map((field) => {
    const width = Number(field);
    if (!Number.isInteger(width) || width <= 0) {
      throw new Error(`the template header declares a non-integer chain width: ${field}`);
    }
    return width;
  });
  const cardinality = counts.split(",").map(Number);
  if (chains.length !== 3) {
    throw new Error(
      `this template declares ${chains.length} chains; a class I template declares 3 `
      + "(MHC alpha, beta-2 microglobulin, peptide)",
    );
  }
  if (cardinality.some((count) => count !== 1)) {
    throw new Error(`this template declares cardinality ${counts}; only 1,1,1 is supported`);
  }
  return { chains, cardinality };
}

/**
 * A spliced alignment, ready to fold.
 *
 * @param {object} options
 * @param {string} options.template the a3m template text, containing one `###`
 * @param {string} options.mhc the MHC class I alpha chain, exactly as wide as
 *   the template's first block (274)
 * @param {string} options.b2m beta-2 microglobulin (99)
 * @param {string} options.peptide the peptide (9)
 * @returns {{
 *   a3m: string, query: string, chains: number[],
 *   chainsJoined: string, rows: number,
 * }}
 */
export function buildAlignment({ template, mhc, b2m, peptide }) {
  const { chains } = readTemplateHeader(template);
  const [mhcWidth, b2mWidth, peptideWidth] = chains;

  const parts = [
    { name: "MHC alpha chain", value: normaliseSequence(mhc, "the MHC alpha chain"), width: mhcWidth },
    { name: "beta-2 microglobulin", value: normaliseSequence(b2m, "beta-2 microglobulin"), width: b2mWidth },
    { name: "peptide", value: normaliseSequence(peptide, "the peptide"), width: peptideWidth },
  ];

  for (const part of parts) {
    if (part.value.length !== part.width) {
      throw new Error(
        `the ${part.name} is ${part.value.length} residues and this template's `
        + `block is ${part.width}`
        + (part.name === "peptide"
          ? ` - use the len${part.value.length} template for a ${part.value.length}mer`
          : ""),
      );
    }
  }

  // 🔴 ONE MARKER, CHECKED. Python's str.replace substitutes EVERY occurrence
  // and JavaScript's String.replace(string, ...) substitutes only the FIRST, so
  // a template with two markers would splice differently in the two languages
  // and the difference would show up as a silently wrong alignment rather than
  // an error. The shipped templates hold exactly one; this holds them to it.
  const markers = template.split(MARKER).length - 1;
  if (markers !== 1) {
    throw new Error(`the template holds ${markers} '${MARKER}' markers; it must hold exactly 1`);
  }

  const query = parts.map((part) => part.value).join("");
  const a3m = template.replace(MARKER, `${QUERY_HEADER}\n${query}`);

  // The invariant LocalFold itself enforces before it will fold a complex
  // (web/app.js: "The complex A3M query does not match the colon-separated
  // chain sequences"). Checked here so a mismatch is a clear error from this
  // module rather than a thrown string from inside a fold.
  if (query.length !== mhcWidth + b2mWidth + peptideWidth) {
    throw new Error(
      `the spliced query is ${query.length} residues and the template's columns sum to `
      + `${mhcWidth + b2mWidth + peptideWidth}`,
    );
  }

  return {
    a3m,
    query,
    chains,
    // What a caller hands LocalFold's sequence box. The colons are the chain
    // breaks the '#' header would have carried.
    chainsJoined: parts.map((part) => part.value).join(":"),
    rows: countRows(a3m),
  };
}

/** The number of sequence records in an a3m, the query included. */
export function countRows(a3m) {
  let rows = 0;
  for (const line of a3m.split("\n")) {
    if (line.startsWith(">")) rows += 1;
  }
  return rows;
}

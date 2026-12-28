/**
 * Allele lookup over the index built by tools/build-allele-index.py.
 *
 * The index is a flat map of slug -> [name, sequence], where the sequence is
 * already gap-stripped and truncated to the template's MHC block width. A
 * sequence SHORTER than that width is an allele that cannot be folded against
 * a 274-column template: 1,134 of the 9,687 in IPD-IMGT/HLA hold only 273
 * residues, because IPD does not determine their first one. They stay in the
 * index at their real length so a lookup can say why, rather than 404.
 */

// Orders names by the numbers in them, so 02:11 comes before 02:100.
const byName = new Intl.Collator("en", { numeric: true });

/** HLA-A*02:01, HLA-A*02:01:01:01, hla_a_02_01, A*02:01 -> hla_a_02_01 */
export function slugify(query) {
  if (typeof query !== "string") throw new TypeError("the allele must be a string");
  const text = query.trim();
  if (text === "") throw new Error("no allele given");

  // Already a slug.
  if (/^hla_[abc]_\d+_\d+$/i.test(text)) return text.toLowerCase();

  // HLA-A*02:01 and friends, with or without the HLA- prefix, and with any
  // number of trailing fields (IPD's :01:01:01 suffixes name a nucleotide
  // allele; the protein allele is the first two fields and is what the
  // canonical sequence belongs to).
  const match = /^(?:HLA[-_])?([ABC])\*?(\d{1,3}):(\d{2,3})/i.exec(text);
  if (match === null) {
    throw new Error(
      `cannot read '${query}' as a class I allele - write it as HLA-A*02:01 or hla_a_02_01`,
    );
  }
  const [, locus, group, protein] = match;
  return `hla_${locus.toLowerCase()}_${group.padStart(2, "0")}_${protein}`;
}

/** hla_a_02_01 -> HLA-A*02:01 */
export function deslugify(slug) {
  const parts = slug.split("_");
  if (parts.length !== 4) throw new Error(`not a four-part allele slug: ${slug}`);
  return `${parts[0]}-${parts[1]}*${parts[2]}:${parts[3]}`.toUpperCase();
}

/**
 * An allele index with lookup over it.
 *
 * @param {{ mhcColumns: number, b2m: string, alleles: Record<string, [string, string]> }} payload
 */
export function createAlleleIndex(payload) {
  const { mhcColumns, b2m, alleles } = payload;
  if (!Number.isInteger(mhcColumns)) throw new Error("the index declares no mhcColumns");
  if (typeof b2m !== "string" || b2m === "") throw new Error("the index carries no b2m sequence");
  if (alleles === null || typeof alleles !== "object") throw new Error("the index carries no alleles");

  const slugs = Object.keys(alleles);

  return {
    mhcColumns,
    b2m,
    size: slugs.length,

    /** Every allele that can fill the MHC block. */
    get foldableCount() {
      return slugs.reduce((count, slug) => count + (alleles[slug][1].length >= mhcColumns ? 1 : 0), 0);
    },

    /**
     * The sequence for an allele written any of the accepted ways.
     *
     * @returns {{ slug: string, name: string, sequence: string }}
     * @throws if the allele is unknown, or too short to fold
     */
    lookup(query) {
      const slug = slugify(query);
      const record = alleles[slug];
      if (record === undefined) {
        throw new Error(`${deslugify(slug)} is not in IPD-IMGT/HLA class I (looked up as ${slug})`);
      }
      const [name, sequence] = record;
      if (sequence.length < mhcColumns) {
        throw new Error(
          `${name} has ${sequence.length} determined residues and the template's MHC block is `
          + `${mhcColumns}. IPD does not resolve this allele's full alpha chain, so it cannot be `
          + "folded this way - use a close relative, or supply the sequence yourself",
        );
      }
      return { slug, name, sequence };
    },

    /**
     * Alleles whose name or slug starts with the text, for an autocomplete.
     * Foldable ones first; the rest are returned too, marked, so the UI can
     * show them greyed rather than hide them.
     */
    search(text, limit = 20) {
      const needle = String(text ?? "").trim().toLowerCase().replace(/[^a-z0-9]/g, "");
      if (needle === "") return [];
      const hits = [];
      for (const slug of slugs) {
        const [name, sequence] = alleles[slug];
        const flat = name.toLowerCase().replace(/[^a-z0-9]/g, "");
        if (flat.startsWith(needle) || slug.replace(/_/g, "").startsWith(needle)) {
          hits.push({ slug, name, foldable: sequence.length >= mhcColumns });
          if (hits.length >= limit * 3) break;
        }
      }
      hits.sort((a, b) => (a.foldable === b.foldable
        ? byName.compare(a.name, b.name)
        : a.foldable ? -1 : 1));
      return hits.slice(0, limit);
    },
  };
}

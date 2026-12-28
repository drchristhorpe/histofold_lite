/* histo-aligner web core: a browser/Node port of histo_aligner (Python).
 *
 * Pipeline, mirroring histo_aligner.core:
 *   1. parse PDB / mmCIF into Biopython-equivalent models/chains/residues
 *      (auth chain + residue ids, standard residues only, highest-occupancy
 *      altloc wins with first-seen on ties, coordinates rounded to float32)
 *   2. global Needleman-Wunsch/Gotoh alignment of the canonical chain against
 *      every CA-bearing mobile chain (BLOSUM62, gap open -10, extend -0.5,
 *      free end gaps), keeping aligned columns at framework residues
 *   3. pick the chain with most framework pairs (then score, then chain id)
 *   4. CA least-squares fit with iterative outlier rejection (cutoff, cycles)
 *   5. apply the transform to every atom of every model and write the result
 *
 * Transform convention matches Biopython's Superimposer.rotran:
 *   x' = x @ rotation + translation  (row vector times 3x3 matrix)
 */
(function (root) {
  'use strict';

  const DEFAULT_FRAMEWORK_RESIDUES = '3-13,20-37,43-48,92-103,110-127,133-135';
  const MIN_PAIRS = 3;

  class AlignmentError extends Error {}
  class SelectorError extends AlignmentError {}

  /* ---------------- residue selectors (port of selectors.py) ------------- */

  const isDigits = (s) => /^[0-9]+$/.test(s);

  function parseResidueToken(token) {
    const text = String(token).trim();
    if (!text) throw new SelectorError('Empty residue token');
    let chain = null, rest = text;
    if (text.includes(':')) {
      const k = text.indexOf(':');
      chain = text.slice(0, k).trim();
      rest = text.slice(k + 1).trim();
      if (!chain) throw new SelectorError(`Empty chain id in selector token '${text}'`);
    }
    if (rest.includes('-')) {
      const k = rest.indexOf('-');
      const left = rest.slice(0, k).trim().replace(/^\++/, '');
      const right = rest.slice(k + 1).trim();
      if (isDigits(left) && isDigits(right)) {
        const a = parseInt(left, 10), b = parseInt(right, 10);
        if (a > b) throw new SelectorError(`Invalid residue range '${rest}': start > end`);
        const out = [];
        for (let r = a; r <= b; r++) out.push({ chain, resseq: r });
        return out;
      }
    }
    const bare = rest.replace(/^\++/, '');
    if (isDigits(bare)) return [{ chain, resseq: parseInt(bare, 10) }];
    throw new SelectorError(`Could not parse residue token '${text}'`);
  }

  function parseResidues(spec) {
    const tokens = String(spec).split(',').map((t) => t.trim()).filter(Boolean);
    if (!tokens.length) throw new SelectorError('Empty selector');
    return tokens.flatMap(parseResidueToken);
  }

  /* ---------------- residue names ---------------------------------------- */

  const THREE_TO_ONE = {
    ALA: 'A', CYS: 'C', ASP: 'D', GLU: 'E', PHE: 'F', GLY: 'G', HIS: 'H', ILE: 'I',
    LYS: 'K', LEU: 'L', MET: 'M', ASN: 'N', PRO: 'P', GLN: 'Q', ARG: 'R', SER: 'S',
    THR: 'T', VAL: 'V', TRP: 'W', TYR: 'Y', ASX: 'B', XAA: 'X', GLX: 'Z', XLE: 'J',
    SEC: 'U', PYL: 'O',
  };
  const seq1 = (resname) => THREE_TO_ONE[resname.trim().toUpperCase()] || 'X';

  /* ---------------- structure model (Biopython StructureBuilder rules) --- */

  // Builds models -> chains -> residues -> selected atoms from a flat atom list.
  function buildModels(atoms) {
    const models = [];
    let model = null, chain = null, residue = null;
    let curModel = null, curChain = null, curResKey = null, curResname = null;
    for (const a of atoms) {
      if (a.modelKey !== curModel) {
        curModel = a.modelKey;
        model = { serial: a.modelKey, chains: new Map() };
        models.push(model);
        curChain = null; curResKey = null; curResname = null;
      }
      if (a.chain !== curChain) {
        curChain = a.chain;
        chain = model.chains.get(a.chain);
        if (!chain) { chain = { id: a.chain, residues: new Map() }; model.chains.set(a.chain, chain); }
        curResKey = null; curResname = null;
      }
      const het = a.rec === 'HETATM' ? ((a.resname === 'HOH' || a.resname === 'WAT') ? 'W' : 'H') : ' ';
      const resKey = het + '|' + a.resseq + '|' + a.icode;
      if (resKey !== curResKey || a.resname !== curResname) {
        curResKey = resKey; curResname = a.resname;
        residue = chain.residues.get(resKey);
        if (!residue) {
          residue = { het, resseq: a.resseq, icode: a.icode, resname: a.resname, atoms: new Map() };
          chain.residues.set(resKey, residue);
        }
      }
      // Atom selection: blank-altloc duplicates are dropped (first kept);
      // disordered atoms keep the highest occupancy, first seen on ties.
      const prev = residue.atoms.get(a.name);
      if (a.altloc === ' ') {
        if (!prev) residue.atoms.set(a.name, { sel: a, disordered: false, occ: a.occ });
      } else if (!prev) {
        residue.atoms.set(a.name, { sel: a, disordered: true, occ: a.occ });
      } else if (prev.disordered) {
        if (a.occ > prev.occ) { prev.sel = a; prev.occ = a.occ; }
      } else {
        // ordered atom followed by an altloc copy: new one added first, then old
        const entry = { sel: a, disordered: true, occ: a.occ };
        if (prev.sel.occ > a.occ) { entry.sel = prev.sel; entry.occ = prev.sel.occ; }
        residue.atoms.set(a.name, entry);
      }
    }
    if (!models.length) throw new AlignmentError('No atoms found in structure');
    return models;
  }

  /* ---------------- PDB parsing ------------------------------------------ */

  function parsePDB(text) {
    const lines = text.split(/\r?\n/);
    const atoms = [];
    let modelKey = 0, modelCount = 0, inExplicitModel = false;
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i];
      const rec = line.slice(0, 6);
      if (rec === 'MODEL ') {
        modelKey = modelCount++; inExplicitModel = true; continue;
      }
      if (rec === 'ENDMDL') { inExplicitModel = false; continue; }
      if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
      if (!inExplicitModel && modelCount === 0) modelCount = 1;
      const fullname = line.slice(12, 16);
      const parts = fullname.trim().split(/\s+/);
      const name = parts.length === 1 ? parts[0] : fullname;
      const resseqText = line.slice(22, 26).trim();
      const resseq = parseInt(resseqText, 10);
      if (!Number.isFinite(resseq)) throw new AlignmentError(`Invalid residue number on line ${i + 1}`);
      const x = parseFloat(line.slice(30, 38)), y = parseFloat(line.slice(38, 46)), z = parseFloat(line.slice(46, 54));
      if (![x, y, z].every(Number.isFinite)) throw new AlignmentError(`Invalid coordinates on line ${i + 1}`);
      const occ = parseFloat(line.slice(54, 60));
      const b = parseFloat(line.slice(60, 66));
      atoms.push({
        rec: rec.trim(), serial: parseInt(line.slice(6, 11), 10), name,
        altloc: line[16] && line[16] !== ' ' ? line[16] : ' ',
        resname: line.slice(17, 20).trim(), chain: line[21] || ' ',
        resseq, icode: line[26] && line[26] !== ' ' ? line[26] : ' ',
        x, y, z, occ: Number.isFinite(occ) ? occ : 0, b: Number.isFinite(b) ? b : 0,
        element: line.slice(76, 78).trim().toUpperCase(),
        modelKey, line: i,
      });
    }
    return { format: 'pdb', text, lines, atoms, models: buildModels(atoms) };
  }

  /* ---------------- mmCIF tokenising + parsing --------------------------- */

  // Tokens carry raw span [rs, re) (for in-place edits) and value span [vs, ve).
  function tokenizeCIF(text) {
    const rs = [], re = [], vs = [], ve = [], kind = []; // kind: 0 bare, 1 quoted, 2 text field
    const n = text.length;
    let i = 0;
    const isWS = (c) => c === 32 || c === 9 || c === 10 || c === 13;
    while (i < n) {
      const c = text.charCodeAt(i);
      if (isWS(c)) { i++; continue; }
      if (c === 35) { // '#'
        while (i < n && text.charCodeAt(i) !== 10) i++;
        continue;
      }
      const atLineStart = i === 0 || text.charCodeAt(i - 1) === 10;
      if (c === 59 && atLineStart) { // ';' text field
        let j = text.indexOf('\n;', i + 1);
        if (j < 0) throw new AlignmentError('Unterminated text field in mmCIF');
        rs.push(i); re.push(j + 2); vs.push(i + 1); ve.push(j); kind.push(2);
        i = j + 2;
        continue;
      }
      if (c === 39 || c === 34) { // quoted
        let j = i + 1;
        while (j < n && !(text.charCodeAt(j) === c && (j + 1 >= n || isWS(text.charCodeAt(j + 1))))) j++;
        rs.push(i); re.push(Math.min(j + 1, n)); vs.push(i + 1); ve.push(j); kind.push(1);
        i = j + 1;
        continue;
      }
      let j = i;
      while (j < n && !isWS(text.charCodeAt(j))) j++;
      rs.push(i); re.push(j); vs.push(i); ve.push(j); kind.push(0);
      i = j;
    }
    return { rs, re, vs, ve, kind, count: rs.length };
  }

  function cifStructure(text, tok) {
    // Returns items: [{tag, t (token index)}] and loops: [{tags, first, count, start, end}]
    const items = [], loops = [];
    const val = (k) => text.slice(tok.vs[k], tok.ve[k]);
    const bareStarts = (k, s) => tok.kind[k] === 0 && text.startsWith(s, tok.vs[k]);
    let k = 0;
    while (k < tok.count) {
      if (bareStarts(k, 'data_') || bareStarts(k, 'save_') || bareStarts(k, 'global_')) { k++; continue; }
      if (tok.kind[k] === 0 && val(k).toLowerCase() === 'loop_') {
        const start = k; k++;
        const tags = [];
        while (k < tok.count && bareStarts(k, '_')) { tags.push(val(k)); k++; }
        const first = k;
        while (k < tok.count && !bareStarts(k, '_') && !(tok.kind[k] === 0 && /^(loop_|data_|save_|global_)/i.test(val(k)))) k++;
        loops.push({ tags, first, count: k - first, start, end: k - 1 });
        continue;
      }
      if (bareStarts(k, '_')) {
        items.push({ tag: val(k), t: k + 1, start: k });
        k += 2;
        continue;
      }
      k++;
    }
    return { items, loops };
  }

  function parseCIF(text) {
    const tok = tokenizeCIF(text);
    const { items, loops } = cifStructure(text, tok);
    const site = loops.find((l) => l.tags.some((t) => t.toLowerCase().startsWith('_atom_site.')));
    if (!site) throw new AlignmentError('No _atom_site loop found in mmCIF');
    const ncol = site.tags.length;
    if (site.count % ncol !== 0) throw new AlignmentError('Malformed _atom_site loop (value count is not a multiple of column count)');
    const col = {};
    site.tags.forEach((t, idx) => { col[t.toLowerCase().slice('_atom_site.'.length)] = idx; });
    for (const req of ['label_atom_id', 'label_comp_id', 'cartn_x', 'cartn_y', 'cartn_z']) {
      if (!(req in col)) throw new AlignmentError(`mmCIF _atom_site loop is missing _atom_site.${req}`);
    }
    const chainCol = 'auth_asym_id' in col ? col.auth_asym_id : col.label_asym_id;
    const seqCol = 'auth_seq_id' in col ? col.auth_seq_id : col.label_seq_id;
    if (chainCol === undefined || seqCol === undefined) throw new AlignmentError('mmCIF _atom_site loop lacks chain or residue numbering');
    const nrows = site.count / ncol;
    const atoms = [];
    const v = (row, c) => (c === undefined ? '?' : text.slice(tok.vs[site.first + row * ncol + c], tok.ve[site.first + row * ncol + c]));
    const unassigned = (s) => s === '.' || s === '?';
    for (let r = 0; r < nrows; r++) {
      const resseqText = v(r, seqCol);
      if (resseqText === '.') continue; // Biopython skips these atoms
      const resseq = parseInt(resseqText, 10);
      if (!Number.isFinite(resseq)) throw new AlignmentError(`Invalid residue number '${resseqText}' in mmCIF`);
      const alt = v(r, col.label_alt_id), ic = v(r, col.pdbx_pdb_ins_code);
      const x = parseFloat(v(r, col.cartn_x)), y = parseFloat(v(r, col.cartn_y)), z = parseFloat(v(r, col.cartn_z));
      if (![x, y, z].every(Number.isFinite)) throw new AlignmentError(`Invalid coordinates in mmCIF row ${r + 1}`);
      const occ = parseFloat(v(r, col.occupancy)), b = parseFloat(v(r, col.b_iso_or_equiv));
      const base = site.first + r * ncol;
      atoms.push({
        rec: v(r, col.group_pdb) === 'HETATM' ? 'HETATM' : 'ATOM',
        serial: parseInt(v(r, col.id), 10) || r + 1,
        name: v(r, col.label_atom_id),
        altloc: unassigned(alt) ? ' ' : alt,
        resname: v(r, col.label_comp_id),
        chain: v(r, chainCol),
        resseq, icode: unassigned(ic) ? ' ' : ic,
        x, y, z,
        occ: Number.isFinite(occ) ? occ : 0, b: Number.isFinite(b) ? b : 0,
        element: unassigned(v(r, col.type_symbol)) ? '' : v(r, col.type_symbol).toUpperCase(),
        modelKey: 'pdbx_pdb_model_num' in col ? v(r, col.pdbx_pdb_model_num) : '1',
        tx: base + col.cartn_x, ty: base + col.cartn_y, tz: base + col.cartn_z,
      });
    }
    return { format: 'cif', text, tok, items, loops, atoms, models: buildModels(atoms) };
  }

  const CIF_EXT = /\.(cif|mmcif)$/i, PDB_EXT = /\.(pdb|ent)$/i;

  function stripGz(name) { return name.replace(/\.gz$/i, ''); }

  function parseStructure(text, filename) {
    const name = stripGz(filename || '');
    if (CIF_EXT.test(name)) return parseCIF(text);
    if (PDB_EXT.test(name)) return parsePDB(text);
    if (filename) {
      throw new AlignmentError(`Unrecognised structure file extension for ${filename}; expected one of .cif, .mmcif, .pdb, .ent (optionally .gz)`);
    }
    // No name: sniff
    return /^\s*data_/m.test(text) && /_atom_site\./.test(text) ? parseCIF(text) : parsePDB(text);
  }

  /* ---------------- chains, sequences ------------------------------------ */

  function caSequence(chain) {
    const residues = [];
    for (const res of chain.residues.values()) {
      if (res.het === ' ' && res.atoms.has('CA')) residues.push(res);
    }
    const seq = residues.map((r) => seq1(r.resname)).join('');
    return { seq, residues };
  }

  const caCoord = (res) => {
    const a = res.atoms.get('CA').sel;
    return [Math.fround(a.x), Math.fround(a.y), Math.fround(a.z)];
  };

  function longestChain(model) {
    const cands = [];
    for (const chain of model.chains.values()) {
      const n = caSequence(chain).residues.length;
      if (n > 0) cands.push([chain, n]);
    }
    if (!cands.length) throw new AlignmentError('Structure has no CA atoms in any chain');
    cands.sort((p, q) => q[1] - p[1] || (p[0].id < q[0].id ? -1 : p[0].id > q[0].id ? 1 : 0));
    return cands[0][0];
  }

  /* ---------------- pairwise alignment ----------------------------------- */

  const B62_ALPHA = 'ARNDCQEGHILKMFPSTWYVBZX*';
  const B62_ROWS = [
    [4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0,-2,-1,0,-4],
    [-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3,-1,0,-1,-4],
    [-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3,3,0,-1,-4],
    [-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3,4,1,-1,-4],
    [0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3,-3,-2,-4],
    [-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2,0,3,-1,-4],
    [-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2,1,4,-1,-4],
    [0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3,-1,-2,-1,-4],
    [-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3,0,0,-1,-4],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3,-3,-3,-1,-4],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1,-4,-3,-1,-4],
    [-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2,0,1,-1,-4],
    [-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1,-3,-1,-1,-4],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1,-3,-3,-1,-4],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2,-2,-1,-2,-4],
    [1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2,0,0,0,-4],
    [0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0,-1,-1,0,-4],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3,-4,-3,-2,-4],
    [-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1,-3,-2,-1,-4],
    [0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4,-3,-2,-1,-4],
    [-2,-1,3,4,-3,0,1,-1,0,-3,-4,0,-3,-3,-2,0,-1,-4,-3,-3,4,1,-1,-4],
    [-1,0,0,1,-3,3,4,-2,0,-3,-3,1,-1,-3,-1,0,-1,-3,-2,-2,1,4,-1,-4],
    [0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2,0,0,-2,-1,-1,-1,-1,-1,-4],
    [-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,1],
  ];
  // J, U, O are not in BLOSUM62; score them as X.
  const b62Index = (ch) => { const k = B62_ALPHA.indexOf(ch); return k < 0 ? B62_ALPHA.indexOf('X') : k; };

  const GAP_OPEN = -10, GAP_EXTEND = -0.5;

  /* Global alignment with affine gaps and free end gaps (Gotoh).
   * Returns {score, pairs: [[targetIndex, queryIndex], ...]} (aligned columns). */
  function globalAlign(target, query) {
    const n = target.length, m = query.length;
    const W = m + 1;
    const NEG = -Infinity;
    const M = new Float64Array((n + 1) * W).fill(NEG);
    const X = new Float64Array((n + 1) * W).fill(NEG); // target residue vs gap (moves i)
    const Y = new Float64Array((n + 1) * W).fill(NEG); // query residue vs gap (moves j)
    const tI = Array.from(target, b62Index), qI = Array.from(query, b62Index);
    M[0] = 0;
    for (let i = 1; i <= n; i++) X[i * W] = 0;   // free left end gap
    for (let j = 1; j <= m; j++) Y[j] = 0;       // free left end gap
    for (let i = 1; i <= n; i++) {
      const row = B62_ROWS[tI[i - 1]];
      for (let j = 1; j <= m; j++) {
        const d = (i - 1) * W + (j - 1);
        M[i * W + j] = row[qI[j - 1]] + Math.max(M[d], X[d], Y[d]);
        const up = (i - 1) * W + j;
        const xo = (j === m) ? 0 : GAP_OPEN, xe = (j === m) ? 0 : GAP_EXTEND;
        X[i * W + j] = Math.max(M[up] + xo, X[up] + xe, Y[up] + xo);
        const left = i * W + (j - 1);
        const yo = (i === n) ? 0 : GAP_OPEN, ye = (i === n) ? 0 : GAP_EXTEND;
        Y[i * W + j] = Math.max(M[left] + yo, Y[left] + ye, X[left] + yo);
      }
    }
    const end = n * W + m;
    const score = Math.max(M[end], X[end], Y[end]);
    // Traceback, preferring M, then X, then Y on ties.
    let i = n, j = m;
    let state = M[end] === score ? 0 : X[end] === score ? 1 : 2;
    const pairs = [];
    while (i > 0 || j > 0) {
      const c = i * W + j;
      if (state === 0) {
        pairs.push([i - 1, j - 1]);
        const d = (i - 1) * W + (j - 1);
        const prev = M[c] - B62_ROWS[tI[i - 1]][qI[j - 1]];
        state = M[d] === prev ? 0 : X[d] === prev ? 1 : 2;
        i--; j--;
      } else if (state === 1) {
        if (j === 0) { i--; continue; }
        const up = (i - 1) * W + j;
        const xo = (j === m) ? 0 : GAP_OPEN, xe = (j === m) ? 0 : GAP_EXTEND;
        const cur = X[c];
        state = M[up] + xo === cur ? 0 : X[up] + xe === cur ? 1 : 2;
        i--;
      } else {
        if (i === 0) { j--; continue; }
        const left = i * W + (j - 1);
        const yo = (i === n) ? 0 : GAP_OPEN, ye = (i === n) ? 0 : GAP_EXTEND;
        const cur = Y[c];
        state = M[left] + yo === cur ? 0 : Y[left] + ye === cur ? 2 : 1;
        j--;
      }
      if (i === 0 && j === 0) break;
    }
    pairs.reverse();
    return { score, pairs };
  }

  /* ---------------- superposition ---------------------------------------- */

  // Jacobi eigen-decomposition of a symmetric 4x4 matrix.
  function jacobi4(A) {
    const a = A.map((r) => r.slice());
    const V = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) off += a[p][q] * a[p][q];
      if (off < 1e-30) break;
      for (let p = 0; p < 4; p++) {
        for (let q = p + 1; q < 4; q++) {
          if (Math.abs(a[p][q]) < 1e-300) continue;
          const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
          const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
          const c = 1 / Math.sqrt(t * t + 1), s = t * c;
          for (let k = 0; k < 4; k++) {
            const akp = a[k][p], akq = a[k][q];
            a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
          }
          for (let k = 0; k < 4; k++) {
            const apk = a[p][k], aqk = a[q][k];
            a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
          }
          for (let k = 0; k < 4; k++) {
            const vkp = V[k][p], vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq;
          }
        }
      }
    }
    return { values: [0, 1, 2, 3].map((k) => a[k][k]), vectors: V };
  }

  /* Least-squares rotation/translation taking `mobile` onto `fixed`
   * (Horn's quaternion method; same optimum as Kabsch/SVD).
   * Returns {rot (row-vector convention), tran, rms}. */
  function superimpose(fixed, mobile) {
    const n = fixed.length;
    const cf = [0, 0, 0], cm = [0, 0, 0];
    for (let k = 0; k < n; k++) for (let d = 0; d < 3; d++) { cf[d] += fixed[k][d]; cm[d] += mobile[k][d]; }
    for (let d = 0; d < 3; d++) { cf[d] /= n; cm[d] /= n; }
    const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let k = 0; k < n; k++) {
      const m = [mobile[k][0] - cm[0], mobile[k][1] - cm[1], mobile[k][2] - cm[2]];
      const f = [fixed[k][0] - cf[0], fixed[k][1] - cf[1], fixed[k][2] - cf[2]];
      for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) S[r][c] += m[r] * f[c];
    }
    const [[Sxx, Sxy, Sxz], [Syx, Syy, Syz], [Szx, Szy, Szz]] = S;
    const N = [
      [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
      [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
      [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
      [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ];
    const { values, vectors } = jacobi4(N);
    let best = 0;
    for (let k = 1; k < 4; k++) if (values[k] > values[best]) best = k;
    let [q0, q1, q2, q3] = [0, 1, 2, 3].map((r) => vectors[r][best]);
    const qn = Math.hypot(q0, q1, q2, q3); q0 /= qn; q1 /= qn; q2 /= qn; q3 /= qn;
    // R acts on column vectors: f ≈ R m
    const R = [
      [q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
      [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
      [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3],
    ];
    const rot = [[R[0][0], R[1][0], R[2][0]], [R[0][1], R[1][1], R[2][1]], [R[0][2], R[1][2], R[2][2]]];
    const tran = [0, 1, 2].map((c) => cf[c] - (cm[0] * rot[0][c] + cm[1] * rot[1][c] + cm[2] * rot[2][c]));
    let ss = 0;
    for (let k = 0; k < n; k++) {
      const p = applyPoint(mobile[k], rot, tran);
      ss += (p[0] - fixed[k][0]) ** 2 + (p[1] - fixed[k][1]) ** 2 + (p[2] - fixed[k][2]) ** 2;
    }
    return { rot, tran, rms: Math.sqrt(ss / n) };
  }

  function applyPoint(v, rot, tran) {
    return [
      v[0] * rot[0][0] + v[1] * rot[1][0] + v[2] * rot[2][0] + tran[0],
      v[0] * rot[0][1] + v[1] * rot[1][1] + v[2] * rot[2][1] + tran[1],
      v[0] * rot[0][2] + v[1] * rot[1][2] + v[2] * rot[2][2] + tran[2],
    ];
  }

  function iterativeSuperimpose(pairs, cutoff, maxCycles) {
    const fit = (cur) => superimpose(cur.map((p) => p.cXYZ), cur.map((p) => p.mXYZ));
    let current = pairs.slice();
    let f = fit(current);
    const startingRms = f.rms, startingCount = current.length;
    let cycles = 0;
    const distances = (cur, fr) => cur.map((p) => {
      const q = applyPoint(p.mXYZ, fr.rot, fr.tran);
      return Math.hypot(q[0] - p.cXYZ[0], q[1] - p.cXYZ[1], q[2] - p.cXYZ[2]);
    });
    for (let c = 0; c < maxCycles; c++) {
      const d = distances(current, f);
      const kept = current.filter((_, k) => d[k] <= cutoff);
      if (kept.length === current.length || kept.length < MIN_PAIRS) break;
      current = kept; cycles++;
      f = fit(current);
    }
    return { fit: f, kept: current, startingRms, startingCount, cycles };
  }

  /* ---------------- canonical + alignment -------------------------------- */

  function prepareCanonical(parsed, frameworkResidues = DEFAULT_FRAMEWORK_RESIDUES) {
    const chain = longestChain(parsed.models[0]);
    const refs = parseResidues(frameworkResidues);
    const framework = new Set(refs.map((r) => r.resseq));
    if (!framework.size) throw new AlignmentError('framework_residues selector resolved to no residues');
    const { seq, residues } = caSequence(chain);
    return { parsed, chainId: chain.id, seq, residues, framework, frameworkResidues };
  }

  function matchChain(canon, chain) {
    const { seq, residues } = caSequence(chain);
    if (!seq) return { chainId: chain.id, score: 0, pairs: [], seq, residues, columns: [] };
    const aln = globalAlign(canon.seq, seq);
    const pairs = [];
    for (const [ci, mi] of aln.pairs) {
      const cRes = canon.residues[ci];
      if (canon.framework.has(cRes.resseq)) pairs.push({ ci, mi, cRes, mRes: residues[mi] });
    }
    return { chainId: chain.id, score: aln.score, pairs, seq, residues, columns: aln.pairs };
  }

  function alignParsed(canon, parsed, opts = {}) {
    const cutoff = opts.cutoff ?? 2.0, maxCycles = opts.maxCycles ?? 5;
    const model = parsed.models[0];
    let match, candidates;
    if (opts.chain) {
      const chain = model.chains.get(opts.chain);
      if (!chain) {
        throw new AlignmentError(`No such chain '${opts.chain}' in mobile structure; available chains: ${[...model.chains.keys()].join(', ')}`);
      }
      match = matchChain(canon, chain);
      candidates = [match];
      if (match.pairs.length < MIN_PAIRS) {
        throw new AlignmentError(`Chain '${opts.chain}' has only ${match.pairs.length} matched framework CA pairs against the canonical reference (need at least ${MIN_PAIRS})`);
      }
    } else {
      const chains = [...model.chains.values()].filter((c) => caSequence(c).residues.length);
      if (!chains.length) throw new AlignmentError('Mobile structure has no CA-bearing chains');
      candidates = chains.map((c) => matchChain(canon, c));
      const ranked = candidates.slice().sort((p, q) =>
        (q.pairs.length - p.pairs.length) || (q.score - p.score) || (p.chainId < q.chainId ? -1 : p.chainId > q.chainId ? 1 : 0));
      match = ranked[0];
      if (match.pairs.length < MIN_PAIRS) {
        throw new AlignmentError(`No mobile chain has at least ${MIN_PAIRS} matched framework CA pairs against the canonical reference (best: chain '${match.chainId}' with ${match.pairs.length})`);
      }
    }
    for (const p of match.pairs) { p.cXYZ = caCoord(p.cRes); p.mXYZ = caCoord(p.mRes); }
    const it = iterativeSuperimpose(match.pairs, cutoff, maxCycles);
    const keptSet = new Set(it.kept);
    for (const p of match.pairs) {
      const q = applyPoint(p.mXYZ, it.fit.rot, it.fit.tran);
      p.distance = Math.hypot(q[0] - p.cXYZ[0], q[1] - p.cXYZ[1], q[2] - p.cXYZ[2]);
      p.kept = keptSet.has(p);
    }
    return {
      mobileChain: match.chainId,
      canonicalChain: canon.chainId,
      rotation: it.fit.rot,
      translation: it.fit.tran,
      rmsd: it.fit.rms,
      atomCount: it.kept.length,
      cycleCount: it.cycles,
      startingRmsd: it.startingRms,
      startingAtomCount: it.startingCount,
      alignmentScore: match.score,
      frameworkResidueCount: canon.framework.size,
      frameworkMatchedCount: match.pairs.length,
      match, candidates,
    };
  }

  /* Exactly the fields of histo_aligner's AlignmentResult.to_dict(). */
  function resultToDict(r, mobilePath, canonicalPath) {
    return {
      mobile_path: mobilePath,
      canonical_path: canonicalPath,
      mobile_chain: r.mobileChain,
      canonical_chain: r.canonicalChain,
      rmsd: r.rmsd,
      atom_count: r.atomCount,
      cycle_count: r.cycleCount,
      starting_rmsd: r.startingRmsd,
      starting_atom_count: r.startingAtomCount,
      alignment_score: r.alignmentScore,
      framework_residue_count: r.frameworkResidueCount,
      framework_matched_count: r.frameworkMatchedCount,
      rotation: r.rotation,
      translation: r.translation,
    };
  }

  /* ---------------- writing ---------------------------------------------- */

  const fmtPDBCoord = (v) => {
    const s = v.toFixed(3).padStart(8);
    if (s.length > 8) throw new AlignmentError(`Coordinate ${v.toFixed(3)} does not fit the PDB format; choose mmCIF output`);
    return s;
  };

  const DROP_PDB = /^(ANISOU|SCALE[123]|ORIGX[123])/;

  function writePDBInPlace(parsed, rot, tran) {
    const out = [];
    for (const line of parsed.lines) {
      if (DROP_PDB.test(line)) continue;
      const rec = line.slice(0, 6);
      if ((rec === 'ATOM  ' || rec === 'HETATM') && line.length >= 54) {
        const v = [parseFloat(line.slice(30, 38)), parseFloat(line.slice(38, 46)), parseFloat(line.slice(46, 54))];
        const p = applyPoint(v, rot, tran);
        out.push(line.slice(0, 30) + fmtPDBCoord(p[0]) + fmtPDBCoord(p[1]) + fmtPDBCoord(p[2]) + line.slice(54));
      } else {
        out.push(line);
      }
    }
    return out.join('\n');
  }

  function writeCIFInPlace(parsed, rot, tran) {
    const { text, tok, items, loops, atoms } = parsed;
    const edits = [];
    for (const a of atoms) {
      const p = applyPoint([a.x, a.y, a.z], rot, tran);
      edits.push([tok.rs[a.tx], tok.re[a.tx], p[0].toFixed(3)]);
      edits.push([tok.rs[a.ty], tok.re[a.ty], p[1].toFixed(3)]);
      edits.push([tok.rs[a.tz], tok.re[a.tz], p[2].toFixed(3)]);
    }
    // Rows Biopython skipped (label seq '.') still need moving: cover every row of the loop.
    const site = loops.find((l) => l.tags.some((t) => t.toLowerCase().startsWith('_atom_site.')));
    const lc = site.tags.map((t) => t.toLowerCase());
    const cx = lc.indexOf('_atom_site.cartn_x'), cy = lc.indexOf('_atom_site.cartn_y'), cz = lc.indexOf('_atom_site.cartn_z');
    const done = new Set(atoms.map((a) => a.tx));
    const ncol = site.tags.length;
    for (let r = 0; r < site.count / ncol; r++) {
      const base = site.first + r * ncol;
      if (done.has(base + cx)) continue;
      const v = [cx, cy, cz].map((c) => parseFloat(text.slice(tok.vs[base + c], tok.ve[base + c])));
      if (!v.every(Number.isFinite)) continue;
      const p = applyPoint(v, rot, tran);
      [cx, cy, cz].forEach((c, d) => edits.push([tok.rs[base + c], tok.re[base + c], p[d].toFixed(3)]));
    }
    // Remove records that describe the old coordinate frame.
    const wholeLines = (s, e) => {
      const ls = text.lastIndexOf('\n', s - 1) + 1;
      let le = text.indexOf('\n', e); le = le < 0 ? text.length : le + 1;
      const before = text.slice(ls, s), after = text.slice(e, le);
      return [/^\s*$/.test(before) ? ls : s, /^\s*$/.test(after) ? le : e];
    };
    for (const l of loops) {
      if (l.tags.some((t) => t.toLowerCase().startsWith('_atom_site_anisotrop.'))) {
        edits.push([...wholeLines(tok.rs[l.start], tok.re[l.end]), '']);
      }
    }
    for (const it of items) {
      const t = it.tag.toLowerCase();
      if (t.startsWith('_atom_site_anisotrop.') || t.startsWith('_atom_sites.fract_transf_')) {
        edits.push([...wholeLines(tok.rs[it.start], tok.re[it.t]), '']);
      }
    }
    edits.sort((p, q) => p[0] - q[0]);
    let out = '', pos = 0;
    for (const [s, e, rep] of edits) {
      if (s < pos) continue;
      out += text.slice(pos, s) + rep; pos = e;
    }
    return out + text.slice(pos);
  }

  function pdbAtomName(name, element) {
    if (name.length >= 4) return name.slice(0, 4);
    if (element.length === 2 && name.startsWith(element)) return name.padEnd(4);
    return (' ' + name).padEnd(4);
  }

  function writePDBFresh(parsed, rot, tran) {
    const out = [];
    const keys = [...new Set(parsed.atoms.map((a) => a.modelKey))];
    const multi = keys.length > 1;
    let serial = 0;
    for (const key of keys) {
      if (multi) out.push(`MODEL     ${String(keys.indexOf(key) + 1).padStart(4)}`);
      for (const a of parsed.atoms) {
        if (a.modelKey !== key) continue;
        if (a.chain.length > 1) throw new AlignmentError(`Chain id '${a.chain}' is longer than one character and cannot be written as PDB; choose mmCIF output`);
        if (a.resname.length > 3) throw new AlignmentError(`Residue name '${a.resname}' is longer than three characters and cannot be written as PDB; choose mmCIF output`);
        if (a.resseq > 9999 || a.resseq < -999) throw new AlignmentError(`Residue number ${a.resseq} does not fit the PDB format; choose mmCIF output`);
        serial = serial % 99999 + 1;
        const p = applyPoint([a.x, a.y, a.z], rot, tran);
        out.push(
          a.rec.padEnd(6) + String(serial).padStart(5) + ' ' + pdbAtomName(a.name, a.element) + a.altloc +
          a.resname.padStart(3) + ' ' + (a.chain || ' ') + String(a.resseq).padStart(4) + a.icode + '   ' +
          fmtPDBCoord(p[0]) + fmtPDBCoord(p[1]) + fmtPDBCoord(p[2]) +
          a.occ.toFixed(2).padStart(6) + a.b.toFixed(2).padStart(6) + '          ' + a.element.padStart(2) + '  ');
      }
      if (multi) out.push('ENDMDL');
    }
    out.push('END', '');
    return out.join('\n');
  }

  function cifValue(s) {
    s = String(s);
    if (s === '') return '.';
    if (/[\s]/.test(s) || /^[_#$'";[\]]/.test(s) || /^(data_|save_|loop_|stop_|global_)/i.test(s)) {
      return s.includes("'") ? `"${s}"` : `'${s}'`;
    }
    return s;
  }

  function writeCIFFresh(parsed, rot, tran, name) {
    const cols = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id',
      'label_asym_id', 'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z',
      'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'];
    const out = [`data_${(name || 'aligned').replace(/\s+/g, '_')}`, '#', 'loop_', ...cols.map((c) => `_atom_site.${c}`)];
    const keys = [...new Set(parsed.atoms.map((a) => a.modelKey))];
    parsed.atoms.forEach((a, k) => {
      const p = applyPoint([a.x, a.y, a.z], rot, tran);
      const icode = a.icode === ' ' ? '?' : a.icode;
      const alt = a.altloc === ' ' ? '.' : a.altloc;
      const chain = a.chain.trim() === '' ? '.' : a.chain;
      out.push([a.rec, k + 1, a.element || '?', a.name, alt, a.resname, chain, '?', a.resseq, icode,
        p[0].toFixed(3), p[1].toFixed(3), p[2].toFixed(3), a.occ.toFixed(2), a.b.toFixed(2), a.resseq, chain,
        /^\d+$/.test(String(a.modelKey)) && parsed.format === 'cif' ? a.modelKey : keys.indexOf(a.modelKey) + 1,
      ].map(cifValue).join(' '));
    });
    out.push('#', '');
    return out.join('\n');
  }

  /* format: 'pdb' | 'cif'. Same format as the input edits coordinates in place,
   * keeping all other records; a format change writes atoms only. */
  function writeStructure(parsed, rot, tran, format, name) {
    if (format === parsed.format) {
      return format === 'pdb' ? writePDBInPlace(parsed, rot, tran) : writeCIFInPlace(parsed, rot, tran);
    }
    return format === 'pdb' ? writePDBFresh(parsed, rot, tran) : writeCIFFresh(parsed, rot, tran, name);
  }

  const api = {
    DEFAULT_FRAMEWORK_RESIDUES, MIN_PAIRS, AlignmentError, SelectorError,
    parseResidues, parseStructure, parsePDB, parseCIF, prepareCanonical, alignParsed,
    resultToDict, writeStructure, globalAlign, superimpose, applyPoint, caSequence, stripGz,
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.HistoCore = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);

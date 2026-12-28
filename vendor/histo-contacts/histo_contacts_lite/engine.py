"""Pure-Python (numpy-only) port of the parts of PDBe Arpeggio that
``histo_contacts`` relies on, so the same bond-typed contact map can be
computed in the browser under Pyodide, where Arpeggio, OpenBabel and gemmi
are unavailable.

What is reproduced, and how (Arpeggio 1.4.4 / OpenBabel 3.2.0 as used by
``histo_contacts.arpeggio_backend``):

* Atom typing — Arpeggio overrides OpenBabel SMARTS typing for the 20
  standard residues with its fixed ``PROT_ATOM_TYPES`` dictionary; that
  dictionary is used verbatim (``tables.py``). Waters are typed as H-bond
  donor + acceptor, as in Arpeggio. Non-standard residues (ligands, modified
  residues) would need OpenBabel SMARTS typing, which is not ported: they get
  no atom types (distance classes still apply) and are reported in
  ``ContactMapper.untyped_residues``.
* Hydrogens — when the input has no hydrogens, Arpeggio's mmCIF→OpenBabel
  path only ends up adding hydrogens to atoms that OpenBabel's pH 7.4 model
  ionises: sp3 amines bonded only to carbon (Lys NZ and any chain-initial
  backbone N, as NH3+) and Arg NE (one H, guanidinium transform). Backbone
  N–H, Ser/Thr/Tyr O–H, Asn/Gln/His/Trp N–H get no hydrogens and therefore
  can never pass Arpeggio's H-bond angle test. This port reproduces that
  exactly, placing hydrogens with OpenBabel's ``OBBuilder::GetNewBondVector``
  geometry. If the input already contains hydrogens they are used instead,
  as Arpeggio does.
* Atom–atom contacts — Arpeggio's ``_calculate_atom_contacts`` rules
  (covalent/clash/vdw_clash/vdw/proximal, hbond, weak_hbond, polar,
  weak_polar, ionic, metal_complex, carbonyl, aromatic, hydrophobic),
  including its skipping of intra-residue and sequence-adjacent pairs.
* Group–group (AMIDEAMIDE) contacts between amide groups perceived with
  Arpeggio's ``[NX3][CX3](=[OX1])[#6]`` pattern.
* Aromatic rings and atom-plane / plane-plane / group-plane contacts. On
  Arpeggio's path OpenBabel only perceives aromatic rings when the input has
  explicit hydrogens, so these rows only ever appear for protonated inputs.

Deliberate deviation: when both atoms are H-bond donor *and* acceptor,
Arpeggio tests only the "bgn as donor" direction, and bgn depends on set
iteration order (nondeterministic between runs). Both directions are tested
here. This only differs when both atoms carry hydrogens.

Not reproduced: halogen/xbond typing (needs SMARTS on halogenated ligands),
SMARTS typing of non-standard residues, and OpenBabel's valence-based pruning
of distance-perceived bonds (affects the ``covalent`` flag only for atoms
closer than the sum of covalent radii + 0.45 Å).
"""

from __future__ import annotations

import math

import numpy as np

from . import tables
from .selectors import QueryPart, SelectorError, parse_query, parse_target
from .structure import THREE_TO_ONE, Residue, Structure, StructureError, parse_structure

VDW_COMP = 0.1  # Arpeggio CLI default, hardcoded as in histo_contacts
SELECTION_EXPANSION = 6.0  # Arpeggio _make_selection binding-site radius
PEPTIDE_BOND_RADIUS = 1.8  # Biopython PPBuilder default
CTD_TOLERANCE = 0.45  # OpenBabel ConnectTheDots

CONTACT_NAMES = ['clash', 'covalent', 'vdw_clash', 'vdw', 'proximal', 'hbond', 'weak_hbond',
                 'xbond', 'ionic', 'metal_complex', 'aromatic', 'hydrophobic', 'carbonyl',
                 'polar', 'weak_polar']

_STD_RES = set(tables.STD_RES)
_METALS = set(tables.METALS)
_HALOGENS = set(tables.HALOGENS)
_CT = tables.CONTACT_TYPES

# RESNAME+ATOMNAME -> set of atom types
_PROT_TYPES: dict[str, set[str]] = {}
for _t, _ids in tables.PROT_ATOM_TYPES.items():
    for _id in _ids:
        _PROT_TYPES.setdefault(_id, set()).add(_t)

_DEFAULT_ELEMENT = tables.ELEMENTS.get("XX", (0.0, 0.0, 0))


def _radii(element: str) -> tuple[float, float, int]:
    return tables.ELEMENTS.get(element.upper(), _DEFAULT_ELEMENT)


# ---------------------------------------------------------------------------
# geometry helpers mirroring Arpeggio / OpenBabel
# ---------------------------------------------------------------------------

def _norm(v):
    return v / np.linalg.norm(v)


def _get_angle(a, b, c) -> float:
    """arpeggio.core.utils.get_angle"""
    v1 = a - b
    v2 = c - b
    v1n = v1 / np.sqrt(v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2])
    v2n = v2 / np.sqrt(v2[0] * v2[0] + v2[1] * v2[1] + v2[2] * v2[2])
    res = v1n[0] * v2n[0] + v1n[1] * v2n[1] + v1n[2] * v2n[2]
    with np.errstate(invalid="ignore"):
        ang = np.arccos(res)
    return math.pi if np.isnan(ang) else float(ang)


def _signed_deg(cosangle: float) -> float:
    rad = math.acos(max(-1.0, min(1.0, cosangle)))
    if rad > math.pi / 2:
        rad = rad - math.pi
    return rad * 180 / math.pi


def _ob_new_h(atom_xyz, nbr_xyzs, hyb: int, second_shell=None):
    """OBBuilder::GetNewBondVector (3D) for explicit degree 1-3, returning the
    *unit direction* of the new bond. ``nbr_xyzs`` are the current
    neighbours in OpenBabel's neighbour order; ``second_shell`` is the a-2
    atom used for the degree-1 case."""
    atom_xyz = np.asarray(atom_xyz, dtype=np.float64)
    deg = len(nbr_xyzs)
    if deg == 1:
        bond1 = _norm(atom_xyz - nbr_xyzs[0])
        bond2 = np.asarray(nbr_xyzs[0], dtype=np.float64) - second_shell
        v1 = np.cross(bond1, bond2)
        v2 = _norm(np.cross(bond1, v1))
        if hyb == 2:
            newbond = bond1 - v2 * math.tan(math.radians(60.0))
        else:  # sp3
            newbond = bond1 - v2 * math.tan(math.radians(180.0 - 109.471))
        return _norm(newbond)
    if deg == 2:
        bond1 = _norm(atom_xyz - nbr_xyzs[0])
        bond2 = _norm(atom_xyz - nbr_xyzs[1])
        v1 = _norm(bond1 + bond2)
        if hyb == 2:
            return v1
        v2 = _norm(np.cross(bond1, bond2))
        return _norm(v2 + v1 * (math.sqrt(2.0) / 2.0))
    if deg == 3:  # sp3
        b = [_norm(atom_xyz - n) for n in nbr_xyzs]
        return _norm(b[0] + b[1] + b[2])
    raise ValueError("unsupported degree")


# ---------------------------------------------------------------------------
# the mapper
# ---------------------------------------------------------------------------

class ContactMapper:
    """Parse a structure once and compute Arpeggio-equivalent, bond-typed
    contact maps from it — the browser counterpart of
    ``histo_contacts.ContactMapper``.

    >>> cm = ContactMapper(open("1hhk.cif").read(), "1hhk.cif")
    >>> rows = cm.contact_map("C", "A,B", distance=5.0)
    """

    def __init__(self, text: str, filename: str = ""):
        self.structure: Structure = parse_structure(text, filename)
        s = self.structure
        n = len(s.names)
        self.coords = s.coords  # float32
        self.coords64 = s.coords64  # OpenBabel-side geometry (H placement, rings)
        self.is_h = np.array([e in ("H", "D") for e in s.elements])
        self.vdw = np.array([_radii(e)[0] for e in s.elements])
        self.cov = np.array([_radii(e)[1] for e in s.elements])
        self.is_water = np.array([s.residues[r].hetflag == "W" for r in s.atom_residue])
        self.has_hydrogens = bool(self.is_h.any())

        self.atom_types: list[set[str]] = [set() for _ in range(n)]
        self.untyped_residues: list[str] = []
        self._type_atoms()

        self.prev_res: dict[int, int | None] = {}
        self.next_res: dict[int, int | None] = {}
        self._build_polypeptides()

        self.h_coords: list[list[np.ndarray]] = [[] for _ in range(n)]
        if self.has_hydrogens:
            self._assign_input_hydrogens()
        else:
            self._add_ph_hydrogens()

        self.amides = self._perceive_amides()
        self.rings = self._perceive_rings()

    # -- typing ------------------------------------------------------------
    def _type_atoms(self):
        s = self.structure
        for res in s.residues:
            if res.hetflag == "W":
                for i in res.atoms:
                    self.atom_types[i].update(("hbond acceptor", "hbond donor"))
            elif res.resname in _STD_RES:
                for i in res.atoms:
                    self.atom_types[i].update(_PROT_TYPES.get(res.resname + s.names[i], ()))
            else:
                label = f"{res.chain}:{res.resname}{res.resnum}{res.icode}"
                self.untyped_residues.append(label)

    # -- polypeptides (Biopython PPBuilder, aa_only=False) --------------------
    def _accept(self, res: Residue) -> bool:
        return res.resname in _STD_RES or res.atom("CA", self.structure.names) is not None

    def _connected(self, prev: Residue, nxt: Residue) -> bool:
        s = self.structure
        cs = [i for i in prev.atoms if s.names[i] == "C"]
        ns = [i for i in nxt.atoms if s.names[i] == "N"]
        for n_ in ns:
            for c_ in cs:
                a, b = s.altlocs[n_], s.altlocs[c_]
                if a == b or a == "" or b == "":
                    if float(np.linalg.norm(self.coords[c_] - self.coords[n_])) < PEPTIDE_BOND_RADIUS:
                        return True
        return False

    def _build_polypeptides(self):
        s = self.structure
        for chain in s.chain_order:
            residues = s.chain_residues(chain)
            it = iter(residues)
            try:
                prev = next(it)
                while not self._accept(prev):
                    prev = next(it)
            except StopIteration:
                continue
            pp: list[Residue] | None = None
            for nxt in it:
                if self._accept(prev) and self._accept(nxt) and self._connected(prev, nxt):
                    if pp is None:
                        pp = [prev]
                    pp.append(nxt)
                    self.prev_res[nxt.index] = prev.index
                    self.next_res[prev.index] = nxt.index
                    self.prev_res.setdefault(prev.index, None)
                    self.next_res.setdefault(nxt.index, None)
                else:
                    pp = None
                prev = nxt

    def _adjacent(self, ra: int, rb: int) -> bool:
        if ra not in self.prev_res or rb not in self.prev_res:
            return False
        return (self.next_res.get(ra) == rb or self.prev_res.get(ra) == rb
                or self.next_res.get(rb) == ra or self.prev_res.get(rb) == ra)

    # -- bonding (OpenBabel ConnectTheDots distance criterion) ---------------
    def _bonded(self, i: int, j: int) -> bool:
        d2 = float(np.sum((self.coords64[i] - self.coords64[j]) ** 2))
        cutoff = self.cov[i] + self.cov[j] + CTD_TOLERANCE
        return 0.16 <= d2 <= cutoff * cutoff

    def _heavy_neighbours(self, i: int, candidates) -> list[int]:
        return [j for j in candidates if j != i and not self.is_h[j] and self._bonded(i, j)]

    # -- hydrogens -----------------------------------------------------------
    def _add_ph_hydrogens(self):
        """Reproduce OpenBabel CorrectForPH(7.4) + AddHydrogens as seen
        through Arpeggio's mmCIF reader: only ionised atoms get hydrogens."""
        s = self.structure
        names = s.names
        h_n_sp3 = _radii("H")[1] + _radii("N")[1]
        h_n_sp2 = _radii("H")[1] + _radii("N")[1] * 0.95
        for res in s.residues:
            if res.resname not in _STD_RES:
                continue
            for i in res.atoms:
                if s.elements[i] != "N":
                    continue
                name = names[i]
                nbrs = self._heavy_neighbours(i, self._nearby(i))
                if not nbrs:
                    continue
                if name == "NE" and res.resname == "ARG" and len(nbrs) == 2 and all(
                        res.atom(x, names) is not None for x in ("CZ", "NH1", "NH2")):
                    # guanidinium transform: NE becomes N+ with one H (sp2)
                    d = _ob_new_h(self.coords64[i], [self.coords64[j] for j in nbrs], 2)
                    self.h_coords[i].append(self.coords64[i] + d * h_n_sp2)
                    continue
                is_candidate = name in ("N", "NZ") or (name == "NE" and res.resname == "ARG")
                if not is_candidate or any(s.elements[j] != "C" for j in nbrs):
                    continue
                # amide N (peptide-bonded to a backbone carbonyl C) is sp2: no H
                if any(names[j] == "C" and int(s.atom_residue[j]) != res.index for j in nbrs):
                    continue
                if len(nbrs) > 3:
                    continue
                # pH model [N^3;!$(N~[!#6;!#1])] >> [N+]: sp3 amine -> 4 - degree H
                self._place_sp3_hs(i, nbrs, 4 - len(nbrs), h_n_sp3)

    def _nearby(self, i: int) -> list[int]:
        d2 = np.sum((self.coords64 - self.coords64[i]) ** 2, axis=1)
        return list(np.nonzero(d2 < 9.0)[0])

    def _place_sp3_hs(self, i: int, nbrs: list[int], count: int, bondlen: float):
        names = self.structure.names
        pos = self.coords64[i]
        nbr_xyz = [self.coords64[j] for j in nbrs]
        for _ in range(count):
            if len(nbr_xyz) == 1:
                x = nbrs[0]
                # a-2 atom: last neighbour of X other than this atom. For
                # CA this is C or CB depending on OpenBabel bond order; the
                # resulting staggered NH3+ set is the same either way.
                xn = [j for j in self._heavy_neighbours(x, self._nearby(x)) if j != i]
                pref = [j for j in xn if names[j] == "C"] or xn
                if not pref:
                    break
                d = _ob_new_h(pos, nbr_xyz, 3, self.coords64[pref[-1]])
            elif len(nbr_xyz) in (2, 3):
                d = _ob_new_h(pos, nbr_xyz, 3)
            else:
                break
            h = pos + d * bondlen
            self.h_coords[i].append(h)
            nbr_xyz.append(h)

    def _assign_input_hydrogens(self):
        """Input already has hydrogens: Arpeggio uses them as-is. Each H is
        attached to the closest bonded heavy atom."""
        s = self.structure
        heavy = np.nonzero(~self.is_h)[0]
        hc = self.coords64[heavy]
        for i in np.nonzero(self.is_h)[0]:
            d2 = np.sum((hc - self.coords64[i]) ** 2, axis=1)
            k = int(np.argmin(d2))
            j = int(heavy[k])
            if self._bonded(i, j):
                self.h_coords[j].append(self.coords64[i].copy())

    # -- amide groups (Arpeggio _perceive_amide_groups) ----------------------
    def _connections(self, i: int) -> int:
        """Total connections (heavy neighbours + hydrogens) as OpenBabel's
        SMARTS X primitive sees them."""
        heavy = len(self._heavy_neighbours(i, self._nearby(i)))
        return heavy + len(self.h_coords[i])

    def _perceive_amides(self) -> list[dict]:
        s = self.structure
        names, el = s.names, s.elements
        amides = []
        for i in range(len(names)):
            if el[i] != "N" or self.is_h[i] or self._connections(i) != 3:
                continue
            for c in self._heavy_neighbours(i, self._nearby(i)):
                if el[c] != "C":
                    continue
                c_nbrs = self._heavy_neighbours(c, self._nearby(c))
                c_conn = len(c_nbrs) + len(self.h_coords[c])
                if c_conn != 3:
                    continue
                # carbonyl O: X1 oxygen double-bonded to C
                o_list = [o for o in c_nbrs if el[o] == "O"
                          and len(self._heavy_neighbours(o, self._nearby(o))) + len(self.h_coords[o]) == 1
                          and self._is_carbonyl_o(c, o)]
                r_list = [r for r in c_nbrs if r != i and el[r] == "C"]
                for o in o_list[:1]:
                    for r in r_list[:1]:
                        amides.append(self._make_amide(i, c, o, r))
        return amides

    def _is_carbonyl_o(self, c: int, o: int) -> bool:
        s = self.structure
        rc, ro = s.residues[s.atom_residue[c]], s.residues[s.atom_residue[o]]
        if rc.index != ro.index:
            return False
        nm = s.names[o]
        if nm == "O":
            return s.names[c] == "C"
        return (rc.resname, s.names[c], nm) in {("ASN", "CG", "OD1"), ("GLN", "CD", "OE1")}

    def _make_amide(self, n, c, o, r) -> dict:
        s = self.structure
        atoms = [n, c, o, r]
        res_ids = [int(s.atom_residue[a]) for a in atoms]
        group_res = max(res_ids, key=res_ids.count)
        con = np.array([self.coords[c], self.coords[o], self.coords[n]])
        cn = np.array([self.coords[c], self.coords[n]])
        amide_centroid = con.sum(0) / float(len(con))
        bond_centroid = cn.sum(0) / float(len(cn))
        u, s_, vh = np.linalg.svd(con - amide_centroid)
        normal = vh.conj().transpose()[:, -1]
        return {"atoms": atoms, "residue": group_res, "center": bond_centroid, "normal": normal}

    # -- selection -------------------------------------------------------------
    def chains(self) -> list[dict]:
        """Summary of polymer chains for the UI: id, residue count, sequence."""
        out = []
        for ch in self.structure.chain_order:
            res = [r for r in self.structure.chain_residues(ch) if r.hetflag == " "]
            if not res:
                continue
            out.append({
                "chain": ch,
                "n_residues": len(res),
                "first": res[0].resnum,
                "last": res[-1].resnum,
                "sequence": "".join(THREE_TO_ONE.get(r.resname, "X") for r in res),
            })
        return out

    def _chain_exists(self, chain_id: str):
        if chain_id not in self.structure.chain_order:
            available = ", ".join(self.structure.chain_order)
            raise StructureError(f"No such chain {chain_id!r}; available chains: {available}")

    def _residues_for_part(self, part: QueryPart) -> list[Residue]:
        s = self.structure
        if part.chain:
            self._chain_exists(part.chain)
            chain = part.chain
        else:
            if len(s.chain_order) != 1:
                ids = ", ".join(s.chain_order)
                raise StructureError(
                    "A chain-less selector is only valid for single-chain structures; "
                    f"this structure has {len(s.chain_order)} chains ({ids}). "
                    "Prefix the selector with a chain id, e.g. 'A:1-180'."
                )
            chain = s.chain_order[0]
        residues = s.chain_residues(chain)
        if part.start is not None:
            residues = [r for r in residues if part.start <= r.resnum <= part.end]
            if not residues:
                rt = str(part.start) if part.start == part.end else f"{part.start}-{part.end}"
                raise StructureError(f"No residues in range {rt} found in chain {chain!r}")
        return residues

    # -- the contact map ---------------------------------------------------------
    def contact_map(self, query: str, target, distance: float = 5.0) -> list[dict]:
        """Same contract and row shape as ``histo_contacts.ContactMapper.contact_map``."""
        if distance <= 0:
            raise ValueError(f"distance must be positive, got {distance}")
        s = self.structure
        parts = parse_query(query)
        sel_res: list[Residue] = []
        for p in parts:
            sel_res.extend(self._residues_for_part(p))
        query_keys = {r.key for r in sel_res}
        if not query_keys:
            raise StructureError(f"Query selector {query!r} matched no atoms")
        target_chains = parse_target(target) if isinstance(target, str) else list(target)
        if not target_chains:
            raise SelectorError("Empty target selector")
        for c in target_chains:
            self._chain_exists(c)
        target_set = set(target_chains)

        n = len(s.names)
        in_sel = np.zeros(n, dtype=bool)
        sel_res_idx = {r.index for r in sel_res}
        for r in sel_res:
            in_sel[r.atoms] = True
        sel_idx = np.nonzero(in_sel)[0]
        if len(sel_idx) == 0:
            raise StructureError(f"Query selector {query!r} matched no atoms")

        # selection_plus: every atom within 6 A of a selection atom
        plus = in_sel.copy()
        min_d2 = np.full(n, np.inf)
        sel_xyz = self.coords64[sel_idx]
        for start in range(0, n, 2048):
            block = self.coords64[start:start + 2048]
            d2 = ((block[:, None, :] - sel_xyz[None, :, :]) ** 2).sum(-1)
            min_d2[start:start + 2048] = d2.min(1)
        plus |= min_d2 <= SELECTION_EXPANSION ** 2

        rows: list[dict] = []
        cand = np.nonzero(plus & ~in_sel)[0]
        if len(cand):
            cxyz = self.coords64[cand]
            for si in sel_idx:
                d2 = ((cxyz - self.coords64[si]) ** 2).sum(1)
                for k in np.nonzero(d2 <= distance * distance)[0]:
                    row = self._atom_contact(int(si), int(cand[k]), query_keys, target_set)
                    if row is not None:
                        rows.append(row)

        plus_res = {int(r) for r in s.atom_residue[np.nonzero(plus)[0]]}
        rows.extend(self._amide_contacts(sel_res_idx, plus_res, query_keys, target_set))
        rows.extend(self._ring_contacts(sel_res_idx, plus_res, plus, in_sel, query_keys, target_set))

        rows.sort(key=lambda r: (r["to_chain"], r["to_residue"], r["to_atom"],
                                 r["from_chain"], r["from_residue"], r["from_atom"]))
        return rows

    def _atom_contact(self, a: int, b: int, query_keys, target_set) -> dict | None:
        """One selection atom ``a`` vs non-selection atom ``b``: Arpeggio's
        _calculate_atom_contacts body, INTER pairs only."""
        s = self.structure
        if self.is_h[a] or self.is_h[b]:
            return None
        if self.is_water[a] or self.is_water[b]:
            return None  # SELECTION_WATER / NON_SELECTION_WATER, never INTER
        ra, rb = int(s.atom_residue[a]), int(s.atom_residue[b])
        if ra == rb or self._adjacent(ra, rb):
            return None
        res_a, res_b = s.residues[ra], s.residues[rb]
        if res_b.chain not in target_set:
            return None
        if res_a.key in query_keys:
            frm, to, fi, ti = res_a, res_b, a, b
        elif res_b.key in query_keys:
            frm, to, fi, ti = res_b, res_a, b, a
        else:
            return None
        if to.chain not in target_set:
            return None

        ta, tb = self.atom_types[a], self.atom_types[b]
        dist = np.linalg.norm(self.coords[a] - self.coords[b])  # float32, as Arpeggio
        sum_cov = float(self.cov[a] + self.cov[b])
        sum_vdw = float(self.vdw[a] + self.vdw[b])
        sift = [0] * 15

        if self._bonded(a, b):
            sift[1] = 1
        elif dist < sum_cov:
            sift[0] = 1
        elif dist < sum_vdw:
            sift[2] = 1
        elif dist <= sum_vdw + VDW_COMP:
            sift[3] = 1
        else:
            sift[4] = 1

        el_a, el_b = s.elements[a], s.elements[b]
        if dist <= _CT["metal"]["distance"]:
            if "hbond acceptor" in ta and el_b in _METALS:
                sift[9] = 1
            elif "hbond acceptor" in tb and el_a in _METALS:
                sift[9] = 1

        if not sift[0] and dist <= tables.CONTACT_TYPES_DIST_MAX:
            a_to_b = "hbond donor" in ta and "hbond acceptor" in tb
            b_to_a = "hbond donor" in tb and "hbond acceptor" in ta
            if a_to_b or b_to_a:
                # Arpeggio tests only one direction (bgn as donor) when both
                # atoms are donor+acceptor, and which atom is bgn depends on
                # set-iteration order, so its result is not reproducible run
                # to run. Testing both directions is the deterministic choice;
                # it only matters when both atoms carry hydrogens.
                sift[5] = int((a_to_b and self._is_hbond(a, b, "hbond")) or
                              (b_to_a and self._is_hbond(b, a, "hbond")))
                if dist <= _CT["hbond"]["polar distance"]:
                    sift[13] = 1

            if "hbond acceptor" in ta and "weak hbond donor" in tb:
                sift[6] = self._is_hbond(b, a, "weak hbond")
                if dist <= _CT["weak hbond"]["weak polar distance"]:
                    sift[14] = 1
            if "weak hbond donor" in ta and "hbond acceptor" in tb:
                sift[6] = self._is_hbond(a, b, "weak hbond")
                if dist <= _CT["weak hbond"]["weak polar distance"]:
                    sift[14] = 1
            # halogen weak H-bonds and xbonds need SMARTS-typed halogens:
            # never assigned for standard residues (see module docstring).

            if dist <= _CT["ionic"]["distance"]:
                if ("pos ionisable" in ta and "neg ionisable" in tb) or \
                        ("neg ionisable" in ta and "pos ionisable" in tb):
                    sift[8] = 1
            if dist <= _CT["carbonyl"]["distance"]:
                if ("carbonyl oxygen" in ta and "carbonyl carbon" in tb) or \
                        ("carbonyl oxygen" in tb and "carbonyl carbon" in ta):
                    sift[12] = 1
            if "aromatic" in ta and "aromatic" in tb and dist <= _CT["aromatic"]["distance"]:
                sift[10] = 1
            if "hydrophobe" in ta and "hydrophobe" in tb and dist <= _CT["hydrophobic"]["distance"]:
                sift[11] = 1

        return {
            "type": "atom-atom",
            "from_chain": frm.chain,
            "from_residue": frm.resnum,
            "from_atom": s.names[fi],
            "from_aa": frm.resname,
            "to_chain": to.chain,
            "to_residue": to.resnum,
            "to_atom": s.names[ti],
            "to_aa": to.resname,
            "distance": float(round(np.float64(dist), 2)),
            "bond_types": sorted(k for k, v in zip(CONTACT_NAMES, sift) if v == 1),
        }

    def _is_hbond(self, donor: int, acceptor: int, kind: str) -> int:
        """arpeggio.core.utils.is_hbond / is_weak_hbond"""
        acc = self.coords[acceptor]
        limit = tables.H_VDW_RADIUS + float(self.vdw[acceptor]) + VDW_COMP
        for h in self.h_coords[donor]:
            if np.linalg.norm(h - acc) <= limit:
                if _get_angle(self.coords[donor], h, acc) >= _CT[kind]["angle rad"]:
                    return 1
        return 0

    def _amide_contacts(self, sel_res_idx, plus_res, query_keys, target_set) -> list[dict]:
        """Arpeggio __calculate_group_group_contacts, INTER rows only."""
        s = self.structure
        if not self.amides:
            return []
        rows = []
        max_d = _CT["amide"]["centroid_distance"]
        for k1, am1 in enumerate(self.amides):
            if am1["residue"] not in plus_res:
                continue
            for k2, am2 in enumerate(self.amides):
                if k1 == k2 or am2["residue"] not in plus_res:
                    continue
                in1 = am1["residue"] in sel_res_idx
                in2 = am2["residue"] in sel_res_idx
                if in1 == in2:
                    continue  # not INTER
                d = float(np.linalg.norm(am1["center"] - am2["center"]))
                if d > max_d:
                    continue
                theta_point = am1["center"] - am2["center"]
                n1, n2 = am1["normal"], am2["normal"]
                dihedral = abs(_signed_deg(float(np.dot(n1, n2) / (np.linalg.norm(n1) * np.linalg.norm(n2)))))
                theta = abs(_signed_deg(float(np.dot(n1, theta_point) / (np.linalg.norm(n1) * np.linalg.norm(theta_point)))))
                if dihedral > 30.0 or theta > 30.0:
                    continue
                r1, r2 = s.residues[am1["residue"]], s.residues[am2["residue"]]
                if r1.key in query_keys:
                    frm, to, fa, ta = r1, r2, am1, am2
                elif r2.key in query_keys:
                    frm, to, fa, ta = r2, r1, am2, am1
                else:
                    continue
                if to.chain not in target_set:
                    continue
                rows.append(self._group_row("group-group", frm, fa["atoms"], to, ta["atoms"], d, ["AMIDEAMIDE"]))
        return rows

    def _group_row(self, kind, frm, frm_atoms, to, to_atoms, d, types) -> dict:
        s = self.structure
        return {
            "type": kind,
            "from_chain": frm.chain, "from_residue": frm.resnum,
            "from_atom": ",".join(sorted(s.names[i] for i in frm_atoms)),
            "from_aa": frm.resname,
            "to_chain": to.chain, "to_residue": to.resnum,
            "to_atom": ",".join(sorted(s.names[i] for i in to_atoms)),
            "to_aa": to.resname,
            "distance": float(round(np.float64(d), 2)),
            "bond_types": sorted(types),
        }

    # -- aromatic rings ----------------------------------------------------------
    _RINGS = {
        "PHE": [("CG", "CD1", "CE1", "CZ", "CE2", "CD2")],
        "TYR": [("CG", "CD1", "CE1", "CZ", "CE2", "CD2")],
        "TRP": [("CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"), ("CG", "CD1", "NE1", "CE2", "CD2")],
        "HIS": [("CG", "ND1", "CE1", "NE2", "CD2")],
    }

    def _perceive_rings(self) -> list[dict]:
        """Aromatic rings as OpenBabel perceives them on Arpeggio's path.

        Without input hydrogens OpenBabel never assigns aromaticity on this
        path (verified: 0 of 285 SSSR rings in the test structures), so no
        ring contacts exist. With input hydrogens a ring is aromatic when no
        ring carbon is sp3 (>1 H) and, for 5-membered rings, a ring N carries
        the H that donates the pi lone pair. Verified for Phe/Tyr/His and the
        Trp benzene ring; the Trp pyrrole ring follows the same rule but no
        test structure exercised it."""
        if not self.has_hydrogens:
            return []
        s = self.structure
        names = s.names
        rings = []
        for res in s.residues:
            for path in self._RINGS.get(res.resname, ()):
                idx = [res.atom(nm, names) for nm in path]
                if any(i is None for i in idx):
                    continue
                nh = [len(self.h_coords[i]) for i in idx]
                if any(h > 1 for i, h in zip(idx, nh) if s.elements[i] == "C"):
                    continue
                if len(path) == 5 and not any(h >= 1 for i, h in zip(idx, nh) if s.elements[i] == "N"):
                    continue
                xyz = self.coords64[idx]
                center = xyz.sum(0) / float(len(idx))
                norm = np.zeros(3)
                for j in range(len(idx)):
                    norm += np.cross(xyz[j] - center, xyz[(j + 1) % len(idx)] - center)
                norm /= float(len(idx))
                norm = norm / np.linalg.norm(norm)
                # residue = residue of the closest atom to the centroid (within 3 A)
                d2 = np.sum((self.coords.astype(np.float64) - center) ** 2, axis=1)
                k = int(np.argmin(d2))
                if d2[k] > 9.0:
                    continue
                rings.append({"atoms": idx, "residue": int(s.atom_residue[k]),
                              "center": center, "normal": norm})
        return rings

    def _ring_contacts(self, sel_res_idx, plus_res, plus, in_sel, query_keys, target_set) -> list[dict]:
        """Arpeggio __calculate_atom_plane_contacts, __calculate_plane_plane_contacts
        and __calculate_group_plane_contacts, INTER rows only."""
        if not self.rings:
            return []
        s = self.structure
        aro = _CT["aromatic"]
        rows = []
        plus_rings = [k for k, r in enumerate(self.rings) if r["residue"] in plus_res]
        sel_rings = {k for k in plus_rings if self.rings[k]["residue"] in sel_res_idx}

        def orient(res_a, atoms_a, res_b, atoms_b):
            ra, rb = s.residues[res_a], s.residues[res_b]
            if ra.key in query_keys:
                return ra, atoms_a, rb, atoms_b
            if rb.key in query_keys:
                return rb, atoms_b, ra, atoms_a
            return None

        # atom-plane
        plus_idx = np.nonzero(plus)[0]
        for k in plus_rings:
            ring = self.rings[k]
            d_all = np.linalg.norm(self.coords[plus_idx] - ring["center"], axis=1)
            for ai in plus_idx[d_all <= aro["met_sulphur_aromatic_distance"]]:
                ai = int(ai)
                if self.is_h[ai] or "aromatic" in self.atom_types[ai]:
                    continue
                if (k in sel_rings) == bool(in_sel[ai]):
                    continue  # not INTER
                distance = np.linalg.norm(self.coords[ai] - ring["center"])
                tp = ring["center"] - self.coords[ai]
                theta = abs(_signed_deg(float(np.dot(ring["normal"], tp) / (np.linalg.norm(ring["normal"]) * np.linalg.norm(tp)))))
                types = set()
                at = self.atom_types[ai]
                if distance <= aro["atom_aromatic_distance"] and theta <= 30.0:
                    if s.elements[ai] == "C" and "weak hbond donor" in at:
                        types.add("CARBONPI")
                    if "pos ionisable" in at:
                        types.add("CATIONPI")
                    if "hbond donor" in at:
                        types.add("DONORPI")
                    if "xbond donor" in at:
                        types.add("HALOGENPI")
                if distance <= aro["met_sulphur_aromatic_distance"]:
                    if s.residues[s.atom_residue[ai]].resname == "MET" and s.elements[ai] == "S":
                        types.add("METSULPHURPI")
                if not types:
                    continue
                o = orient(int(s.atom_residue[ai]), [ai], ring["residue"], ring["atoms"])
                if o is None or o[2].chain not in target_set:
                    continue
                rows.append(self._group_row("atom-plane", o[0], o[1], o[2], o[3], distance, types))

        # plane-plane (Arpeggio merges the two orderings of a pair into one row)
        merged: dict[tuple[int, int], list] = {}
        order: list[tuple[int, int]] = []
        for k1 in plus_rings:
            for k2 in plus_rings:
                if k1 == k2:
                    continue
                r1, r2 = self.rings[k1], self.rings[k2]
                d = float(np.linalg.norm(r1["center"] - r2["center"]))
                if d > aro["centroid_distance"]:
                    continue
                tp = r1["center"] - r2["center"]
                n1, n2 = r1["normal"], r2["normal"]
                dihedral = abs(_signed_deg(float(np.dot(n1, n2) / (np.linalg.norm(n1) * np.linalg.norm(n2)))))
                theta = abs(_signed_deg(float(np.dot(n1, tp) / (np.linalg.norm(n1) * np.linalg.norm(tp)))))
                int_type = ""
                if dihedral <= 30.0 and theta <= 30.0:
                    int_type = "FF"
                elif dihedral <= 30.0 and theta <= 60.0:
                    int_type = "OF"
                elif dihedral <= 30.0 and theta <= 90.0:
                    int_type = "EE"
                elif 30.0 < dihedral <= 60.0 and theta <= 30.0:
                    int_type = "FT"
                elif 30.0 < dihedral <= 60.0 and theta <= 60.0:
                    int_type = "OT"
                elif 30.0 < dihedral <= 60.0 and theta <= 90.0:
                    int_type = "ET"
                elif 60.0 < dihedral <= 90.0 and theta <= 30.0:
                    int_type = "FE"
                elif 60.0 < dihedral <= 90.0 and theta <= 60.0:
                    int_type = "OE"
                elif 60.0 < dihedral <= 90.0 and theta <= 90.0:
                    int_type = "EF"
                if r1["residue"] == r2["residue"] and int_type == "EE":
                    continue
                pair = (min(k1, k2), max(k1, k2))
                if pair in merged:
                    if int_type not in merged[pair][3]:
                        merged[pair][3].append(int_type)
                else:
                    merged[pair] = [k1, k2, d, [int_type]]
                    order.append(pair)
        for pair in order:
            k1, k2, d, types = merged[pair]
            if (k1 in sel_rings) == (k2 in sel_rings):
                continue
            r1, r2 = self.rings[k1], self.rings[k2]
            o = orient(r1["residue"], r1["atoms"], r2["residue"], r2["atoms"])
            if o is None or o[2].chain not in target_set:
                continue
            rows.append(self._group_row("plane-plane", o[0], o[1], o[2], o[3], d, types))

        # group-plane (amide vs ring)
        for am in self.amides:
            if am["residue"] not in plus_res:
                continue
            am_sel = am["residue"] in sel_res_idx
            for k in plus_rings:
                ring = self.rings[k]
                if am_sel == (k in sel_rings):
                    continue
                d = float(np.linalg.norm(am["center"] - ring["center"]))
                if d > _CT["amide"]["centroid_distance"]:
                    continue
                tp = am["center"] - ring["center"]
                n1, n2 = am["normal"], ring["normal"]
                dihedral = abs(_signed_deg(float(np.dot(n1, n2) / (np.linalg.norm(n1) * np.linalg.norm(n2)))))
                theta = abs(_signed_deg(float(np.dot(n1, tp) / (np.linalg.norm(n1) * np.linalg.norm(tp)))))
                if dihedral > 30.0 or theta > 30.0:
                    continue
                o = orient(am["residue"], am["atoms"], ring["residue"], ring["atoms"])
                if o is None or o[2].chain not in target_set:
                    continue
                rows.append(self._group_row("group-plane", o[0], o[1], o[2], o[3], d, ["AMIDERING"]))
        return rows


def contact_map(text: str, query: str, target, distance: float = 5.0, filename: str = "") -> list[dict]:
    """Convenience wrapper mirroring ``histo_contacts.contact_map``."""
    return ContactMapper(text, filename).contact_map(query, target, distance=distance)

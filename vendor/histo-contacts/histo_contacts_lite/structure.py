"""Minimal, dependency-free PDB / mmCIF coordinate readers.

Pyodide has neither gemmi nor a Biopython build worth loading just for
parsing, so this reads the ``ATOM``/``HETATM`` records (PDB) or the
``_atom_site`` loop (mmCIF) directly. Only the first model is kept, matching
``histo_contacts``' use of ``structure[0]``.

Identifiers follow what the Arpeggio-backed tool reports: author chain id
(``auth_asym_id``), author residue number (``auth_seq_id``), residue name
(``label_comp_id``) and atom name.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


class StructureError(ValueError):
    """Raised for problems reading or querying a structure."""


WATER_NAMES = {"HOH", "WAT"}

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M",
}


@dataclass
class Residue:
    index: int
    chain: str
    resnum: int
    icode: str
    resname: str
    hetflag: str  # " " polymer/ATOM, "W" water, "H" other HETATM (Biopython convention)
    atoms: list[int] = field(default_factory=list)  # atom indices, file order

    @property
    def key(self) -> tuple[str, int]:
        return (self.chain, self.resnum)

    def atom(self, name: str, atoms_name: list[str]) -> int | None:
        """First atom (in file order) with this name, or None."""
        for i in self.atoms:
            if atoms_name[i] == name:
                return i
        return None


@dataclass
class Structure:
    names: list[str]
    elements: list[str]
    altlocs: list[str]
    coords: np.ndarray  # (N, 3) float32, as Biopython stores Atom.coord
    coords64: np.ndarray  # (N, 3) float64, as OpenBabel stores coordinates
    atom_residue: np.ndarray  # (N,) int: residue index per atom
    residues: list[Residue]
    chain_order: list[str]

    def chain_residues(self, chain: str) -> list[Residue]:
        return [r for r in self.residues if r.chain == chain]


def _element_from_name(name: str) -> str:
    letters = "".join(c for c in name if c.isalpha())
    return letters[:1].upper() if letters else "X"


class _Builder:
    def __init__(self):
        self.names, self.elements, self.altlocs, self.xyz, self.atom_res = [], [], [], [], []
        self.residues: list[Residue] = []
        self.chain_order: list[str] = []
        self._res_lookup: dict[tuple, int] = {}

    def add(self, record, name, altloc, resname, chain, resnum, icode, x, y, z, element):
        if resname in WATER_NAMES:
            het = "W"
        elif record == "HETATM":
            het = "H"
        else:
            het = " "
        rkey = (chain, het, resnum, icode)
        ri = self._res_lookup.get(rkey)
        if ri is None:
            ri = len(self.residues)
            self._res_lookup[rkey] = ri
            self.residues.append(Residue(ri, chain, resnum, icode, resname, het))
            if chain not in self.chain_order:
                self.chain_order.append(chain)
        ai = len(self.names)
        self.residues[ri].atoms.append(ai)
        self.names.append(name)
        self.elements.append((element or _element_from_name(name)).strip().upper())
        self.altlocs.append(altloc)
        self.xyz.append((x, y, z))
        self.atom_res.append(ri)

    def build(self) -> Structure:
        if not self.names:
            raise StructureError("No atoms found in the structure file")
        return Structure(
            names=self.names,
            elements=self.elements,
            altlocs=self.altlocs,
            coords=np.array(self.xyz, dtype=np.float32).reshape(-1, 3),
            coords64=np.array(self.xyz, dtype=np.float64).reshape(-1, 3),
            atom_residue=np.array(self.atom_res, dtype=np.int64),
            residues=self.residues,
            chain_order=self.chain_order,
        )


def parse_pdb(text: str) -> Structure:
    b = _Builder()
    seen_model = False
    for line in text.splitlines():
        rec = line[:6].strip()
        if rec == "MODEL":
            if seen_model:
                break
            seen_model = True
            continue
        if rec == "ENDMDL":
            break
        if rec not in ("ATOM", "HETATM"):
            continue
        try:
            name = line[12:16].strip()
            altloc = line[16:17].strip()
            resname = line[17:20].strip()
            chain = line[21:22].strip()
            resnum = int(line[22:26])
            icode = line[26:27].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError as exc:
            raise StructureError(f"Malformed PDB coordinate record: {line!r}") from exc
        element = line[76:78].strip() if len(line) >= 78 else ""
        b.add(rec, name, altloc, resname, chain, resnum, icode, x, y, z, element)
    return b.build()


def _cif_tokens(line: str):
    """Split one mmCIF data line into tokens, honouring '...' / "..." quoting
    (a quote only closes when followed by whitespace or end of line)."""
    i, n = 0, len(line)
    while i < n:
        c = line[i]
        if c.isspace():
            i += 1
            continue
        if c in "'\"":
            j = i + 1
            while j < n and not (line[j] == c and (j + 1 == n or line[j + 1].isspace())):
                j += 1
            yield line[i + 1 : j]
            i = j + 1
        else:
            j = i
            while j < n and not line[j].isspace():
                j += 1
            yield line[i:j]
            i = j


def parse_mmcif(text: str) -> Structure:
    lines = text.splitlines()
    tags: list[str] = []
    i = 0
    # locate the _atom_site loop
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].strip().startswith("_atom_site."):
            i += 1
            while i < len(lines) and lines[i].strip().startswith("_atom_site."):
                tags.append(lines[i].strip().split()[0][len("_atom_site.") :])
                i += 1
            break
        i += 1
    if not tags:
        raise StructureError("No _atom_site loop found in mmCIF file")

    col = {t: k for k, t in enumerate(tags)}

    def pick(*names):
        for nm in names:
            if nm in col:
                return col[nm]
        return None

    c_rec = pick("group_PDB")
    c_name = pick("auth_atom_id", "label_atom_id")
    c_alt = pick("label_alt_id")
    c_resn = pick("label_comp_id", "auth_comp_id")
    c_chain = pick("auth_asym_id", "label_asym_id")
    c_seq = pick("auth_seq_id", "label_seq_id")
    c_ins = pick("pdbx_PDB_ins_code")
    c_x, c_y, c_z = pick("Cartn_x"), pick("Cartn_y"), pick("Cartn_z")
    c_el = pick("type_symbol")
    c_model = pick("pdbx_PDB_model_num")
    if None in (c_name, c_resn, c_chain, c_seq, c_x, c_y, c_z):
        raise StructureError("mmCIF _atom_site loop lacks required columns")

    def val(tok, k):
        if k is None:
            return ""
        v = tok[k]
        return "" if v in ("?", ".") else v

    b = _Builder()
    first_model = None
    pending: list[str] = []
    ntags = len(tags)
    while i < len(lines):
        raw = lines[i]
        s = raw.strip()
        i += 1
        if not s or s.startswith("#"):
            if s.startswith("#") and not pending:
                break
            continue
        if s.startswith("_") or s == "loop_" or s.startswith("data_"):
            break
        if raw.startswith(";"):  # multi-line text field (not expected in atom_site)
            text_lines = [raw[1:]]
            while i < len(lines) and not lines[i].startswith(";"):
                text_lines.append(lines[i])
                i += 1
            i += 1
            pending.append("\n".join(text_lines))
        else:
            pending.extend(_cif_tokens(raw))
        while len(pending) >= ntags:
            tok, pending = pending[:ntags], pending[ntags:]
            model = val(tok, c_model)
            if first_model is None:
                first_model = model
            elif model != first_model:
                continue
            try:
                resnum = int(val(tok, c_seq))
                x, y, z = float(tok[c_x]), float(tok[c_y]), float(tok[c_z])
            except ValueError as exc:
                raise StructureError(f"Malformed mmCIF atom_site row: {' '.join(tok)}") from exc
            b.add(
                val(tok, c_rec) or "ATOM",
                val(tok, c_name),
                val(tok, c_alt),
                val(tok, c_resn),
                val(tok, c_chain),
                resnum,
                val(tok, c_ins),
                x, y, z,
                val(tok, c_el),
            )
    return b.build()


def parse_structure(text: str, filename: str = "") -> Structure:
    """Parse PDB or mmCIF text. Format is chosen from the file extension when
    given, otherwise sniffed from the content."""
    lower = filename.lower()
    if lower.endswith((".cif", ".mmcif")):
        return parse_mmcif(text)
    if lower.endswith((".pdb", ".ent")):
        return parse_pdb(text)
    if "_atom_site." in text:
        return parse_mmcif(text)
    return parse_pdb(text)

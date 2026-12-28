"""histo_contacts_lite — a browser (Pyodide) port of histo_contacts.

Pure Python + numpy. Reproduces the PDBe Arpeggio contact classification that
``histo_contacts`` uses; see ``engine.py`` for exactly what is and is not
ported.
"""

from .engine import ContactMapper, contact_map
from .selectors import SelectorError
from .structure import StructureError, parse_structure

__all__ = ["ContactMapper", "contact_map", "SelectorError", "StructureError", "parse_structure"]

"""A named molecule library — quick reference for things you use repeatedly.

Display and convenience only, exactly like fragment aliases: a library entry is a name
you gave a SMILES, and nothing in identity, search or the pipeline depends on one
existing.

Two files, read as one list:

- the **reference** library, `data/reference/molecule_library.json` — tracked, curated, and
  the same for everyone who uses the checkout.  Read-only from here; it changes by editing
  the file in a commit.
- the **personal** library, `<data root>/molecule_library.json` — what the builder page
  saves and deletes.  Each user has their own, because each has their own data root.

A personal entry with a reference entry's name shadows it.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

from mofsbu._types import MofsbuError
from mofsbu.config import REPO_ROOT, data_root

LIBRARY_PATH = REPO_ROOT / "data" / "reference" / "molecule_library.json"

REFERENCE = "reference"
PERSONAL = "personal"


class ReferenceEntryError(MofsbuError):
    """A reference-library entry was asked to be removed from the page."""


def personal_path() -> Path:
    return data_root() / "molecule_library.json"


@dataclass(frozen=True)
class Entry:
    name: str
    smiles: str
    multiplicity: int = 1
    note: str = ""
    added_at: str = ""


def load(path: Path | None = None) -> list[Entry]:
    """The entries of one library file (the reference one by default)."""
    p = Path(path or LIBRARY_PATH)
    if not p.exists():
        return []
    raw = json.loads(p.read_text(encoding="utf-8"))
    return [Entry(**e) for e in raw.get("molecules", [])]


def load_all(personal: Path | None = None,
             reference: Path | None = None) -> list[tuple[Entry, str]]:
    """Both libraries as one list of `(entry, source)`, personal shadowing reference."""
    mine = load(personal or personal_path())
    names = {e.name for e in mine}
    shared = [e for e in load(reference or LIBRARY_PATH) if e.name not in names]
    merged = [(e, PERSONAL) for e in mine] + [(e, REFERENCE) for e in shared]
    return sorted(merged, key=lambda pair: pair[0].name.lower())


def save(entries: list[Entry], path: Path | None = None) -> Path:
    p = Path(path or personal_path())
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"molecules": [asdict(e) for e in entries]},
                            indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return p


def add(name: str, smiles: str, *, multiplicity: int = 1, note: str = "",
        path: Path | None = None) -> Entry:
    """Add or replace a personal entry.  An unparseable SMILES is refused."""
    from mofsbu.graph.from_mol import mol_from_smiles

    mol_from_smiles(smiles)                       # raises on invalid input
    target = path or personal_path()
    entry = Entry(name=name.strip(), smiles=smiles.strip(), multiplicity=int(multiplicity),
                  note=note.strip(),
                  added_at=datetime.now(timezone.utc).isoformat(timespec="seconds"))
    entries = [e for e in load(target) if e.name != entry.name]
    entries.append(entry)
    entries.sort(key=lambda e: e.name.lower())
    save(entries, target)
    return entry


def remove(name: str, path: Path | None = None, reference: Path | None = None) -> bool:
    """Remove a personal entry.  A reference-only entry is refused, not removed."""
    target = path or personal_path()
    entries = load(target)
    kept = [e for e in entries if e.name != name]
    if len(kept) == len(entries):
        if any(e.name == name for e in load(reference or LIBRARY_PATH)):
            raise ReferenceEntryError(
                f"{name!r} is in the reference library ({LIBRARY_PATH.name}), which is "
                "shared and changed only by editing that file")
        return False
    save(kept, target)
    return True

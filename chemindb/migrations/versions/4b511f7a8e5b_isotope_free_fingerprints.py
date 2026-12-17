"""Isotope-free fingerprints

Fingerprints are now computed without isotopes (chemindb.utils.get_fingerprint): recomputes the
fingerprints of the stored structures that have isotopes, and queues them for the similarity index
(update_similarity_index adds them). Their former index entries stay and are harmless: they only add
candidates, whose similarity is computed from the new fingerprints.

Revision ID: 4b511f7a8e5b
Revises: 5dd8c3d1e0bd
Create Date: 2026-12-17 10:00:00.000000

"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa
from chython import MoleculeContainer


revision: str = '4b511f7a8e5b'
down_revision: Union[str, Sequence[str], None] = '5dd8c3d1e0bd'
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

# structures with isotopes: chython writes isotopes in brackets, before the element ([2H], [13CH4])
WITH_ISOTOPES = r"smiles ~ '\[[0-9]'"


def _fingerprint(mol: MoleculeContainer, settings: dict, isotopes: bool) -> set[int]:
    """Copy of chemindb.utils.get_fingerprint as of this revision (isotopes=False), or the former one."""
    if not isotopes:
        mol = mol.copy()
        for _, a in mol.atoms():
            a.isotope = None
        mol.kekule()
        mol.implicify_hydrogens()
        mol.thiele()
    return mol.linear_bit_set(**settings)


def _recompute(isotopes: bool) -> None:
    conn = op.get_bind()
    settings = conn.scalar(sa.text("SELECT value FROM config WHERE key = 'fingerprint'"))
    rows = conn.execute(sa.text(f"SELECT id, _structure FROM molecule_structure WHERE {WITH_ISOTOPES}")).all()
    if not rows or settings is None:
        return
    values = []
    for idx, packed in rows:
        fp = sorted(_fingerprint(MoleculeContainer.unpack(packed), settings, isotopes))
        values.append({'id': idx, 'fp': fp, 'n': len(fp)})
    conn.execute(sa.text("UPDATE molecule_structure SET fingerprint = :fp, fingerprint_len = :n WHERE id = :id"), values)
    conn.execute(sa.text(f"INSERT INTO similarity_index_pending SELECT id FROM molecule_structure WHERE {WITH_ISOTOPES} "
                         "ON CONFLICT DO NOTHING"))
    print(f'{len(rows)} fingerprints of structures with isotopes recomputed: run update_similarity_index(session)')


def upgrade() -> None:
    """Upgrade schema."""
    _recompute(isotopes=False)


def downgrade() -> None:
    """Downgrade schema."""
    _recompute(isotopes=True)

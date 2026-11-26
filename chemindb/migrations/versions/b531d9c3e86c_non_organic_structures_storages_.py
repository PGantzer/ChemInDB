"""non_organic structures storages migrated from pickle to pack

Revision ID: b531d9c3e86c
Revises: ca5dd4d80765
Create Date: 2026-11-26 16:42:29.421906

"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa
import pickle
from chython import MoleculeContainer


# revision identifiers, used by Alembic.
revision: str = 'b531d9c3e86c'
down_revision: Union[str, Sequence[str], None] = 'ca5dd4d80765'
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    conn = op.get_bind()
    for idx, struct in conn.execute(sa.text("SELECT id, _structure FROM non_organic")).all():
        mol = pickle.loads(struct)
        conn.execute(sa.text("UPDATE non_organic SET _structure = :b WHERE id = :i"),
                     {"b": mol.pack(), "i": idx})


def downgrade() -> None:
    conn = op.get_bind()
    for idx, struct in conn.execute(sa.text("SELECT id, _structure FROM non_organic")).all():
        conn.execute(sa.text("UPDATE non_organic SET _structure = :b WHERE id = :i"),
                     {"b": pickle.dumps(MoleculeContainer.unpack(struct)), "i": idx})

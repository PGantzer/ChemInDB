"""new molecule signature

Revision ID: 5cd4a36e3759
Revises: 568e99866c53
Create Date: 2026-12-02 17:00:06.868939

"""
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa

# revision identifiers, used by Alembic.
revision: str = '5cd4a36e3759'
down_revision: Union[str, Sequence[str], None] = '568e99866c53'
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


def upgrade() -> None:
    op.execute("UPDATE molecule_structure SET signature = encode(sha512(convert_to(smiles, 'UTF8')), 'hex')")
    op.execute("UPDATE non_organic SET signature = encode(sha512(convert_to(smiles, 'UTF8')), 'hex')")


def downgrade() -> None:
    from hashlib import sha512
    from chython import smiles

    conn = op.get_bind()
    for table in ('molecule_structure', 'non_organic'):
        last = 0
        while True:
            rows = conn.execute(sa.text(f"SELECT id, smiles FROM {table} WHERE id > :last ORDER BY id LIMIT 10000"),
                                {'last': last}).all()
            if not rows:
                break
            conn.execute(sa.text(f"UPDATE {table} SET signature = :s WHERE id = :i"),
                         [{'i': i, 's': sha512(bytes(smiles(s))).hexdigest()} for i, s in rows])
            last = rows[-1][0]

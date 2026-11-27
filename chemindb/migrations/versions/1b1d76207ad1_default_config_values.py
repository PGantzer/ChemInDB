"""default config values

Revision ID: 1b1d76207ad1
Revises: 8d163da02b34
Create Date: 2026-11-27 15:12:54.162248

"""
from typing import Sequence, Union

import json
from alembic import op
import sqlalchemy as sa


# revision identifiers, used by Alembic.
revision: str = '1b1d76207ad1'
down_revision: Union[str, Sequence[str], None] = '8d163da02b34'
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None


DEFAULTS = {
    "fingerprint": {"min_radius": 1, "max_radius": 6, "length": 2048,
                    "number_active_bits": 2, "number_bit_pairs": 4},
    "lsh_num_permute": 64,
    "lsh_threshold": 0.7,
}

def upgrade() -> None:
    conn = op.get_bind()
    for key, value in DEFAULTS.items():
        conn.execute(sa.text("INSERT INTO config (key, value) VALUES (:k, CAST(:v AS json)) "
                             "ON CONFLICT (key) DO NOTHING"),
                     {"k": key, "v": json.dumps(value)})


def downgrade() -> None:
    """Downgrade schema."""
    pass

"""Initial schema of ChemInDB 1.0

Tables, indexes, the intarray extension, the trigger that queues new structures for the similarity
index, and the default configuration. Replaces the development migrations; it keeps the revision id of
their last one, so a database created with them is already at head.

Revision ID: 4b511f7a8e5b
Revises:
Create Date: 2026-12-18 12:00:00.000000

"""
import json
from typing import Sequence, Union

from alembic import op
import sqlalchemy as sa


revision: str = '4b511f7a8e5b'
down_revision: Union[str, Sequence[str], None] = None
branch_labels: Union[str, Sequence[str], None] = None
depends_on: Union[str, Sequence[str], None] = None

DEFAULTS = {
    "fingerprint": {"min_radius": 1, "max_radius": 6, "length": 2048,
                    "number_active_bits": 2, "number_bit_pairs": 4},
    "lsh_num_permute": 64,
    "lsh_threshold": 0.7,
}


def upgrade() -> None:
    """Upgrade schema."""
    op.execute("CREATE EXTENSION IF NOT EXISTS intarray")   # gist__intbig_ops and the & operator on int[]

    op.create_table('config',
    sa.Column('key', sa.String(), nullable=False),
    sa.Column('value', sa.JSON(), nullable=False),
    sa.PrimaryKeyConstraint('key')
    )
    op.create_table('molecule',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_table('molecule_similarity_index',
    sa.Column('band', sa.Integer(), nullable=False),
    sa.Column('key', sa.BigInteger(), nullable=False),
    sa.Column('records', sa.ARRAY(sa.Integer()), nullable=False),
    sa.PrimaryKeyConstraint('band', 'key')
    )
    op.create_table('non_organic',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('signature', sa.String(), nullable=False),
    sa.Column('smiles', sa.String(), nullable=False),
    sa.Column('_structure', sa.LargeBinary(), nullable=False),
    sa.Column('_fast_mapping', sa.ARRAY(sa.Integer()), nullable=False),
    sa.PrimaryKeyConstraint('id'),
    sa.UniqueConstraint('signature')
    )
    op.create_table('reaction',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_table('substance',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('name', sa.String(), nullable=True),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_table('molecule_structure',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('molecule_id', sa.Integer(), nullable=False),
    sa.Column('signature', sa.String(), nullable=False),
    sa.Column('smiles', sa.String(), nullable=False),
    sa.Column('fingerprint', sa.ARRAY(sa.Integer()), nullable=False),
    sa.Column('fingerprint_len', sa.Integer(), nullable=False),
    sa.Column('is_canonic', sa.Boolean(), nullable=False),
    sa.Column('structure_type', sa.String(), nullable=True),
    sa.Column('_structure', sa.LargeBinary(), nullable=False),
    sa.Column('_fast_mapping', sa.ARRAY(sa.Integer()), nullable=False),
    sa.ForeignKeyConstraint(['molecule_id'], ['molecule.id'], ),
    sa.PrimaryKeyConstraint('id'),
    sa.UniqueConstraint('signature')
    )
    op.create_index('ix_molecule_structure_fingerprint_gist', 'molecule_structure', ['fingerprint'],
                    unique=False, postgresql_using='gist', postgresql_ops={'fingerprint': 'gist__intbig_ops(siglen=256)'})
    op.create_index(op.f('ix_molecule_structure_fingerprint_len'), 'molecule_structure', ['fingerprint_len'], unique=False)
    op.create_index('uniq_canonic', 'molecule_structure', ['molecule_id'], unique=True, postgresql_where=sa.text('is_canonic'))
    op.create_table('reaction_substance',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('is_product', sa.Boolean(), nullable=False),
    sa.Column('reaction_id', sa.Integer(), nullable=False),
    sa.Column('substance_id', sa.Integer(), nullable=False),
    sa.Column('_mapping', sa.ARRAY(sa.Integer()), nullable=True),
    sa.ForeignKeyConstraint(['reaction_id'], ['reaction.id'], ),
    sa.ForeignKeyConstraint(['substance_id'], ['substance.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_index(op.f('ix_reaction_substance_reaction_id'), 'reaction_substance', ['reaction_id'], unique=False)
    op.create_index(op.f('ix_reaction_substance_substance_id'), 'reaction_substance', ['substance_id'], unique=False)
    op.create_table('substance_structure',
    sa.Column('id', sa.Integer(), nullable=False),
    sa.Column('molar_fraction', sa.Float(), nullable=True),
    sa.Column('_mapping', sa.ARRAY(sa.Integer()), nullable=True),
    sa.Column('substance_id', sa.Integer(), nullable=False),
    sa.Column('component_id', sa.Integer(), nullable=True),
    sa.Column('component_type', sa.Enum('molecule', 'non_organic', name='component_types'), nullable=True),
    sa.ForeignKeyConstraint(['substance_id'], ['substance.id'], ),
    sa.PrimaryKeyConstraint('id')
    )
    op.create_index('ix_substance_structure_component', 'substance_structure', ['component_type', 'component_id'], unique=False)
    op.create_index(op.f('ix_substance_structure_substance_id'), 'substance_structure', ['substance_id'], unique=False)
    op.create_table('similarity_index_pending',
    sa.Column('structure_id', sa.Integer(), nullable=False),
    sa.ForeignKeyConstraint(['structure_id'], ['molecule_structure.id'], ondelete='CASCADE'),
    sa.PrimaryKeyConstraint('structure_id')
    )

    # every new structure waits in similarity_index_pending until update_similarity_index() indexes it
    op.execute("""CREATE FUNCTION queue_for_similarity_index() RETURNS trigger LANGUAGE plpgsql AS $$
                  BEGIN INSERT INTO similarity_index_pending VALUES (NEW.id); RETURN NEW; END $$""")
    op.execute("""CREATE TRIGGER molecule_structure_similarity_pending AFTER INSERT ON molecule_structure
                  FOR EACH ROW EXECUTE FUNCTION queue_for_similarity_index()""")

    conn = op.get_bind()
    for key, value in DEFAULTS.items():
        conn.execute(sa.text("INSERT INTO config (key, value) VALUES (:k, CAST(:v AS json)) "
                             "ON CONFLICT (key) DO NOTHING"),
                     {"k": key, "v": json.dumps(value)})


def downgrade() -> None:
    """Downgrade schema: removes everything, data included."""
    op.execute("DROP TRIGGER IF EXISTS molecule_structure_similarity_pending ON molecule_structure")
    op.execute("DROP FUNCTION IF EXISTS queue_for_similarity_index()")
    op.drop_table('similarity_index_pending')
    op.drop_index(op.f('ix_substance_structure_substance_id'), table_name='substance_structure')
    op.drop_index('ix_substance_structure_component', table_name='substance_structure')
    op.drop_table('substance_structure')
    sa.Enum(name='component_types').drop(op.get_bind(), checkfirst=True)
    op.drop_index(op.f('ix_reaction_substance_substance_id'), table_name='reaction_substance')
    op.drop_index(op.f('ix_reaction_substance_reaction_id'), table_name='reaction_substance')
    op.drop_table('reaction_substance')
    op.drop_index('uniq_canonic', table_name='molecule_structure', postgresql_where=sa.text('is_canonic'))
    op.drop_index(op.f('ix_molecule_structure_fingerprint_len'), table_name='molecule_structure')
    op.drop_index('ix_molecule_structure_fingerprint_gist', table_name='molecule_structure', postgresql_using='gist')
    op.drop_table('molecule_structure')
    op.drop_table('substance')
    op.drop_table('reaction')
    op.drop_table('non_organic')
    op.drop_table('molecule_similarity_index')
    op.drop_table('molecule')
    op.drop_table('config')
    op.execute("DROP EXTENSION IF EXISTS intarray")

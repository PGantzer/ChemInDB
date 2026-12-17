"""Config table and set_config()."""
import warnings

import pytest
from sqlalchemy import func, select

from chemindb.database import Config, Molecule, MoleculeSimilarityIndex, MoleculeStructure, set_config
from chemindb.utils import get_fingerprint
from chemindb_testdata import canon, quiet

DEFAULTS = {
    'fingerprint': {'min_radius': 1, 'max_radius': 6, 'length': 2048, 'number_active_bits': 2, 'number_bit_pairs': 4},
    'lsh_num_permute': 64,
    'lsh_threshold': 0.7,
}


def config_values(session):
    return dict(session.execute(select(Config.key, Config.value)).all())


def index_rows(session):
    return session.scalar(select(func.count()).select_from(MoleculeSimilarityIndex))


def similar_ids(session, smi, limit=None):
    return {m.id for m, _, _ in Molecule.similars(canon(smi), session=session, tanimoto_limit=limit)}


# ---------------------------------------------------------------- Config

def test_migration_default_values(session):
    values = config_values(session)
    for key, value in DEFAULTS.items():
        assert values[key] == value


def test_get(session):
    config = Config()
    assert config.get('lsh_threshold', session) == 0.7
    assert config.get('no such key', session, default=None) is None
    with pytest.raises(KeyError):
        config.get('no such key', session)


def test_preload_and_attribute_access(session):
    config = Config()
    config.preload(session)
    assert config.lsh_num_permute == 64
    assert config.fingerprint == DEFAULTS['fingerprint']
    with pytest.raises(AttributeError):
        config.no_such_key


def test_unbound_config_needs_a_session():
    with pytest.raises(RuntimeError):
        Config().get('lsh_threshold')


# ---------------------------------------------------------------- set_config: validation (nothing written)

@pytest.mark.parametrize('values, error', [
    ({'unknown': 1}, KeyError),
    ({'lsh_threshold': 0}, ValueError),
    ({'lsh_threshold': 1.5}, ValueError),
    ({'lsh_threshold': True}, ValueError),
    ({'lsh_num_permute': 1}, ValueError),
    ({'lsh_num_permute': 64.0}, ValueError),
    ({'lsh_num_permute': True}, ValueError),
    ({'fingerprint': {'no_such_parameter': 1}}, ValueError),
])
def test_set_config_rejects_invalid_values(session, values, error):
    before = config_values(session)
    with pytest.raises(error):
        set_config(session, **values)
    assert config_values(session) == before


def test_set_config_unchanged_fingerprint_does_nothing(session):
    before = config_values(session)
    rows = index_rows(session)
    quiet(set_config, session, fingerprint=dict(DEFAULTS['fingerprint']))
    assert config_values(session) == before
    assert index_rows(session) == rows


# ---------------------------------------------------------------- set_config: changes (committed, private database)

def test_set_config_lsh_threshold_rebuilds_index(fresh_maker, ids):
    with fresh_maker() as s:
        quiet(set_config, s, lsh_threshold=0.5)
    with fresh_maker() as s:
        values = config_values(s)
        assert values['lsh_threshold'] == 0.5
        assert values['lsh_index_settings'] == {'lsh_num_permute': 64, 'lsh_threshold': 0.5}
        with warnings.catch_warnings():
            warnings.simplefilter('error')          # index up to date: no warning
            hits = list(Molecule.similars(canon('CCCO'), session=s))
        assert hits and all(t >= 0.5 for _, _, t in hits)
        assert ids.molecules['propanol'] in {m.id for m, _, _ in hits}


def test_set_config_lsh_num_permute(fresh_maker, ids):
    with fresh_maker() as s:
        quiet(set_config, s, lsh_num_permute=32)
    with fresh_maker() as s:
        assert config_values(s)['lsh_index_settings'] == {'lsh_num_permute': 32, 'lsh_threshold': 0.7}
        assert ids.molecules['toluene'] in similar_ids(s, 'Cc1ccccc1')


def test_set_config_fingerprint_recomputes_all_structures(fresh_maker, ids):
    new = dict(DEFAULTS['fingerprint'], max_radius=4, length=1024)
    with fresh_maker() as s:
        quiet(set_config, s, fingerprint=new)
    with fresh_maker() as s:
        assert config_values(s)['fingerprint'] == new
        for ms in s.scalars(select(MoleculeStructure)):
            expected = get_fingerprint(ms.structure, new)
            assert sorted(ms.fingerprint) == sorted(expected)
            assert ms.fingerprint_len == len(expected)
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            assert ids.molecules['ethyl acetate'] in similar_ids(s, 'CCOC(C)=O')


def test_set_config_failure_leaves_database_unchanged(fresh_maker, monkeypatch):
    """The index rebuild fails after the new values and fingerprints were written: set_config rolls
    back, so a later commit by the caller cannot save a half-applied change."""
    import chemindb.database.indexes as indexes

    def failing_rebuild(session, commit=True):
        raise RuntimeError('simulated failure')

    with fresh_maker() as s:
        before, rows = config_values(s), index_rows(s)
        fingerprints = dict(s.execute(select(MoleculeStructure.id, MoleculeStructure.fingerprint)).all())

    monkeypatch.setattr(indexes, 'molecule_similarity_idx_create', failing_rebuild)
    with fresh_maker() as s:
        with pytest.raises(RuntimeError, match='simulated failure'):
            quiet(set_config, s, lsh_threshold=0.5, fingerprint=dict(DEFAULTS['fingerprint'], max_radius=3))
        s.commit()                                  # the caller commits anyway

    with fresh_maker() as s:
        assert config_values(s) == before
        assert index_rows(s) == rows
        assert dict(s.execute(select(MoleculeStructure.id, MoleculeStructure.fingerprint)).all()) == fingerprints

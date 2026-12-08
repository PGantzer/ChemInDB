"""Similarity index: pending structures, incremental update, full rebuild."""
import warnings

import pytest
from sqlalchemy import func, select

from chemindb.database import (Molecule, MoleculeSimilarityIndex, MoleculeStructure, molecule_similarity_idx_create,
                               update_similarity_index)
from chemindb.database.indexes import SimilarityIndexPending
from chemindb_testdata import canon, quiet

QUERIES = ['CCO', 'CCCCO', 'Cc1ccccc1', 'OC(=O)c1ccccc1', 'CC(=O)Nc1ccccc1', 'O=C1CCCCC1', 'c1ccc2ccccc2c1']
NEW = ['CCCCCO', 'CCc1ccccc1C', 'Oc1ccc(C)cc1', 'CC(=O)OC']   # pentanol, 2-ethyltoluene, p-cresol, methyl acetate


def pending(session):
    return session.scalar(select(func.count()).select_from(SimilarityIndexPending))


def results(session, limit=0.5):
    return {q: sorted((m.id, round(float(t), 6)) for m, _, t in Molecule.similars(canon(q), session=session,
                                                                                  tanimoto_limit=limit))
            for q in QUERIES + NEW}


def add_molecules(session, smis):
    for smi in smis:
        session.add(Molecule(canon(smi), session))
    session.commit()


def test_template_index_is_complete(session):
    assert pending(session) == 0
    assert session.scalar(select(func.count()).select_from(MoleculeSimilarityIndex)) > 0


def test_no_index_yet(empty_maker):
    with empty_maker() as s:
        add_molecules(s, ['CCO'])
        assert pending(s) == 1                       # trigger registered the new structure
        with pytest.raises(RuntimeError, match='No similarity index'):
            Molecule.similars(canon('CCO'), session=s)
        quiet(update_similarity_index, s)
        assert pending(s) == 0
        (m, ms, t), = Molecule.similars(canon('CCO'), session=s)
        assert ms.smiles == 'CCO' and t == 1.0


def test_pending_structures_warn_until_update(fresh_maker):
    with fresh_maker() as s:
        add_molecules(s, NEW[:1])
        assert pending(s) == 1
        with pytest.warns(UserWarning, match='not in the similarity index'):
            hits = {ms.smiles for _, ms, _ in Molecule.similars(canon(NEW[0]), session=s)}
        assert str(canon(NEW[0])) not in hits        # not indexed yet

        quiet(update_similarity_index, s)
        assert pending(s) == 0
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            hits = {ms.smiles for _, ms, _ in Molecule.similars(canon(NEW[0]), session=s)}
        assert str(canon(NEW[0])) in hits


def test_incremental_update_equals_full_rebuild(fresh_maker):
    with fresh_maker() as s:
        add_molecules(s, NEW)
        total = s.scalar(select(func.count()).select_from(MoleculeStructure))
        assert pending(s) < 0.5 * total             # below rebuild_fraction: incremental path
        quiet(update_similarity_index, s)
        assert pending(s) == 0
        incremental = results(s)
        index = sorted(s.execute(select(MoleculeSimilarityIndex.band, MoleculeSimilarityIndex.key)).all())

        quiet(molecule_similarity_idx_create, s)
        assert results(s) == incremental
        assert sorted(s.execute(select(MoleculeSimilarityIndex.band, MoleculeSimilarityIndex.key)).all()) == index


def test_update_without_pending_changes_nothing(fresh_maker):
    with fresh_maker() as s:
        before = sorted(s.execute(select(MoleculeSimilarityIndex.band, MoleculeSimilarityIndex.key,
                                         MoleculeSimilarityIndex.records)).all())
        quiet(update_similarity_index, s)
        after = sorted(s.execute(select(MoleculeSimilarityIndex.band, MoleculeSimilarityIndex.key,
                                        MoleculeSimilarityIndex.records)).all())
        assert after == before


def test_session_type_checked():
    with pytest.raises(TypeError):
        update_similarity_index(None)
    with pytest.raises(TypeError):
        molecule_similarity_idx_create(None)

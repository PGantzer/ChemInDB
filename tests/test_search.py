"""Molecule similarity and substructure searches on the small data set."""
import pytest
from chython import smiles
from sqlalchemy import Select, select

from chemindb.database import Config, Molecule, MoleculeStructure, Substance, update_similarity_index
from chemindb.utils import get_fingerprint
from chemindb_testdata import ALT_MOLECULE, MOLECULES, alternative_form, canon

SIMILARITY_QUERIES = ['ethanol', 'butanol', 'toluene', 'benzoic acid', 'acetanilide', 'cyclohexanone', 'naphthalene']
SUBSTRUCTURE_QUERIES = ['C(=O)O', 'c1ccccc1', 'C1CCCCC1', 'CCO', 'c1ccncc1', 'Cc1ccccc1']


def tanimoto(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b)


def stored(session):
    """[(molecule_id, MoleculeStructure)] of every stored structure."""
    return [(ms.molecule_id, ms) for ms in session.scalars(select(MoleculeStructure))]


# ---------------------------------------------------------------- similarity

@pytest.mark.parametrize('name', SIMILARITY_QUERIES)
def test_similars(session, ids, name):
    hits = list(Molecule.similars(canon(MOLECULES[name]), session=session, tanimoto_limit=0.5))
    # itself with t = 1 (not always first: benzene and naphthalene have the same fingerprint)
    assert hits[0][2] == 1.0
    assert ids.molecules[name] in {m.id for m, _, t in hits if t == 1.0}
    m = next(m for m, _, _ in hits if m.id == ids.molecules[name])
    scores = [t for _, _, t in hits]
    assert scores == sorted(scores, reverse=True)
    assert all(t >= 0.5 for t in scores)
    assert len({m.id for m, _, _ in hits}) == len(hits)            # each molecule once
    query_fp = m.canonic_structure.fingerprint
    for m, ms, t in hits:
        assert ms.molecule_id == m.id
        assert t == pytest.approx(tanimoto(query_fp, ms.fingerprint))


@pytest.mark.parametrize('name', SIMILARITY_QUERIES)
def test_similars_ordered_and_unordered_agree(session, name):
    query = canon(MOLECULES[name])
    ordered = {(m.id, round(t, 9)) for m, _, t in Molecule.similars(query, session=session, tanimoto_limit=0.5)}
    unordered = {(m.id, round(t, 9)) for m, _, t in Molecule.similars(query, ordered=False, session=session,
                                                                     tanimoto_limit=0.5)}
    assert ordered == unordered


@pytest.mark.parametrize('name', SIMILARITY_QUERIES)
def test_similars_higher_limit_is_subset(session, name):
    query = canon(MOLECULES[name])
    low = {m.id: t for m, _, t in Molecule.similars(query, session=session, tanimoto_limit=0.4)}
    high = {m.id: t for m, _, t in Molecule.similars(query, session=session, tanimoto_limit=0.8)}
    assert set(high) <= set(low)
    assert high == {i: t for i, t in low.items() if t >= 0.8}


def test_similars_default_limit_is_lsh_threshold(session, ids):
    hits = list(Molecule.similars(canon('CCO'), session=session))
    assert hits and all(t >= 0.7 for _, _, t in hits)


def test_similars_from_stored_molecule(session, ids):
    stored_mol = session.get(Molecule, ids.molecules['toluene'])
    from_instance = [(m.id, t) for m, _, t in stored_mol.similars(tanimoto_limit=0.4)]
    from_container = [(m.id, t) for m, _, t in Molecule.similars(canon('Cc1ccccc1'), session=session,
                                                                 tanimoto_limit=0.4)]
    assert sorted(from_instance) == sorted(from_container)


def test_similars_finds_alternative_structure_once(session, ids):
    pyridone = session.get(Molecule, ids.molecules[ALT_MOLECULE])
    alt = alternative_form(pyridone.canonic_structure.structure)
    hits = [(m.id, ms, t) for m, ms, t in Molecule.similars(alt, session=session, tanimoto_limit=0.3)]
    matches = [(ms, t) for i, ms, t in hits if i == pyridone.id]
    assert len(matches) == 1
    ms, t = matches[0]
    assert t == 1.0 and not ms.is_canonic                           # the best structure is reported


def test_similars_request_only(session):
    assert isinstance(Molecule.similars(canon('CCO'), session=session, request_only=True), Select)


@pytest.mark.parametrize('limit', [0, 1.5, True])
def test_similars_invalid_limit(session, limit):
    with pytest.raises(ValueError):
        Molecule.similars(canon('CCO'), session=session, tanimoto_limit=limit)


def test_similars_input_errors(session):
    with pytest.raises(TypeError):
        Molecule.similars('CCO', session=session)
    with pytest.raises(RuntimeError):
        Molecule.similars(canon('CCO'))                              # no session


# ---------------------------------------------------------------- substructure

@pytest.mark.parametrize('query', SUBSTRUCTURE_QUERIES)
def test_substructures_match_brute_force(session, query):
    q = smiles(query)
    q_fp = get_fingerprint(q, Config().get('fingerprint', session))
    hits = list(Molecule.substructures(q, session=session, tanimoto_limit=0.1))

    expected = {}
    for molecule_id, ms in stored(session):
        t = len(q_fp) / ms.fingerprint_len
        if t >= 0.1 and q.is_substructure(ms.structure):
            expected[molecule_id] = max(t, expected.get(molecule_id, 0))
    assert {m.id: t for m, _, t in hits} == pytest.approx(expected)
    assert len({m.id for m, _, _ in hits}) == len(hits)
    scores = [t for _, _, t in hits]
    assert scores == sorted(scores, reverse=True)
    assert all(q.is_substructure(ms.structure) for _, ms, _ in hits)


@pytest.mark.parametrize('query', SUBSTRUCTURE_QUERIES)
def test_substructures_ordered_and_unordered_agree(session, query):
    q = smiles(query)
    ordered = {m.id for m, _, _ in Molecule.substructures(q, session=session, tanimoto_limit=0.1)}
    unordered = {m.id for m, _, _ in Molecule.substructures(q, ordered=False, session=session, tanimoto_limit=0.1)}
    assert ordered == unordered


def test_substructures_limit(session):
    q = smiles('c1ccccc1')
    low = {m.id: t for m, _, t in Molecule.substructures(q, session=session, tanimoto_limit=0.1)}
    high = {m.id: t for m, _, t in Molecule.substructures(q, session=session, tanimoto_limit=0.5)}
    assert high == {i: t for i, t in low.items() if t >= 0.5}


def test_substructures_contains_itself(session, ids):
    toluene = session.get(Molecule, ids.molecules['toluene'])
    from_instance = {m.id for m, _, _ in toluene.substructures(tanimoto_limit=0.1)}
    from_container = {m.id for m, _, _ in Molecule.substructures(canon('Cc1ccccc1'), session=session,
                                                                 tanimoto_limit=0.1)}
    assert from_instance == from_container
    assert {ids.molecules[n] for n in ('toluene', 'ethylbenzene', 'p-toluic acid')} <= from_instance
    assert ids.molecules['benzene'] not in from_instance


def test_substructures_nothing_found(session):
    assert list(Molecule.substructures(smiles('C1CCCCCCC1'), session=session, tanimoto_limit=0.1)) == []


def test_isotopes_ignored_by_screening_not_by_matching(fresh_maker):
    """Fingerprints ignore isotopes: CHCl3 and CDCl3 are similar with t = 1, and an unlabeled query finds
    labeled molecules as substructures at the default limit. Exact search and graph matching keep isotopes."""
    with fresh_maker() as s:
        for smi in ('ClC(Cl)Cl', 'ClC(Cl)(Cl)[2H]', '[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]'):
            Substance(canon(smi), s)
        s.commit()
        update_similarity_index(s)
        chcl3, cdcl3 = Molecule.get(s, canon('ClC(Cl)Cl')).id, Molecule.get(s, canon('ClC(Cl)(Cl)[2H]')).id
        benzene, benzene_d6 = (Molecule.get(s, canon('c1ccccc1')).id,
                               Molecule.get(s, canon('[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]')).id)
        assert chcl3 != cdcl3 and benzene != benzene_d6

        for query in ('ClC(Cl)Cl', 'ClC(Cl)(Cl)[2H]'):
            hits = {m.id: t for m, _, t in Molecule.similars(canon(query), session=s)}
            assert hits[chcl3] == pytest.approx(1) and hits[cdcl3] == pytest.approx(1)

        assert {benzene, benzene_d6} <= {m.id for m, _, _ in Molecule.substructures(canon('c1ccccc1'), session=s)}
        assert {chcl3, cdcl3} <= {m.id for m, _, _ in Molecule.substructures(canon('ClC(Cl)Cl'), session=s)}
        labeled = {m.id for m, _, _ in Molecule.substructures(canon('ClC(Cl)(Cl)[2H]'), session=s)}
        assert cdcl3 in labeled and chcl3 not in labeled


def test_explicit_hydrogens_of_query(fresh_maker):
    """A query written with plain explicit hydrogens finds what its implicit-H form finds; labeled ones are kept."""
    with fresh_maker() as s:
        for smi in ('ClC(Cl)Cl', 'ClC(Cl)(Cl)[2H]', 'CC(Cl)(Cl)Cl'):
            Substance(canon(smi), s)
        s.commit()
        update_similarity_index(s)
        ids = {smi: Molecule.get(s, canon(smi)).id for smi in ('ClC(Cl)Cl', 'ClC(Cl)(Cl)[2H]', 'CC(Cl)(Cl)Cl')}
        query = smiles('[H]C(Cl)(Cl)Cl')
        assert {m.id for m, _, _ in Molecule.substructures(query, session=s, tanimoto_limit=0.1)} == set(ids.values())
        hits = {m.id: t for m, _, t in Molecule.similars(query, session=s)}
        assert hits[ids['ClC(Cl)Cl']] == pytest.approx(1) and hits[ids['ClC(Cl)(Cl)[2H]']] == pytest.approx(1)
        assert len(query) == 5                                                   # the query is not modified

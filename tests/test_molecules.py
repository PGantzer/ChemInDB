"""Molecule, MoleculeStructure and NonOrganic storage and exact search."""
from hashlib import sha512

import pytest
from chython import smiles
from sqlalchemy import func, select
from sqlalchemy.exc import IntegrityError

from chemindb.database import Molecule, MoleculeStructure, NonOrganic
from chemindb_testdata import ALT_MOLECULE, MOLECULES, alternative_form, canon


def test_stored_structures_are_consistent(session):
    for ms in session.scalars(select(MoleculeStructure)):
        assert ms.signature == sha512(ms.smiles.encode()).hexdigest()
        assert ms.smiles == str(ms.structure)
        assert ms.fingerprint_len == len(ms.fingerprint)


def test_one_canonic_structure_per_molecule(session):
    counts = session.execute(select(MoleculeStructure.molecule_id, func.count())
                             .where(MoleculeStructure.is_canonic)
                             .group_by(MoleculeStructure.molecule_id)).all()
    assert len(counts) == session.scalar(select(func.count()).select_from(Molecule))
    assert all(n == 1 for _, n in counts)


@pytest.mark.parametrize('name', list(MOLECULES))
def test_get_stored_molecule(session, ids, name):
    m = Molecule.get(session, canon(MOLECULES[name]))
    assert m.id == ids.molecules[name]
    assert m.canonic_structure.smiles == str(canon(MOLECULES[name]))


def test_get_independent_of_atom_order(session, ids):
    assert Molecule.get(session, smiles('OCC')).id == ids.molecules['ethanol']
    assert MoleculeStructure.get(session, mol='OCC').molecule_id == ids.molecules['ethanol']


def test_get_unknown_molecule(session):
    assert Molecule.get(session, canon('CCCCCCCCO')) is None
    assert MoleculeStructure.get(session, mol='CCCCCCCCO') is None


def test_get_by_alternative_structure(session, ids):
    stored = session.get(Molecule, ids.molecules[ALT_MOLECULE])
    alt = alternative_form(stored.canonic_structure.structure)
    found = Molecule.get(session, alt)
    assert found.id == stored.id
    assert {ms.is_canonic for ms in found.structures} == {True, False}


def test_get_type_errors(session):
    with pytest.raises(TypeError):
        Molecule.get(session, 'CCO')
    with pytest.raises(TypeError):
        MoleculeStructure.get(session)


def test_new_molecule_from_smiles_and_container(session):
    m1 = Molecule('CCCCCCO', session)
    m2 = Molecule(canon('CCCCCCCO'), session)
    session.add_all([m1, m2])
    session.flush()
    assert Molecule.get(session, smiles('CCCCCCO')).id == m1.id
    assert Molecule.get(session, smiles('CCCCCCCO')).id == m2.id
    assert m1.canonic_structure.is_canonic


def test_duplicate_molecule_rejected(session):
    session.add(Molecule('CCO', session))
    with pytest.raises(IntegrityError):
        session.flush()


@pytest.mark.parametrize('bad, error', [('CCO.O', ValueError), (42, TypeError), (None, TypeError)])
def test_invalid_molecule_input(session, bad, error):
    with pytest.raises(error):
        Molecule(bad, session)


def test_molecule_needs_a_session():
    with pytest.raises(TypeError):
        Molecule('CCO', None)


def test_alternative_structure_rules(session, ids):
    stored = session.get(Molecule, ids.molecules['ethanol'])
    renumbered = smiles('OCC')        # same molecule, other atom numbers
    renumbered.remap({n: n + 10 for n, _ in renumbered.atoms()})
    with pytest.raises(ValueError, match='atoms order'):
        MoleculeStructure(renumbered, stored, is_canonic=False, session=session)
    with pytest.raises(ValueError, match='only one structure should be canonic'):
        MoleculeStructure(stored.canonic_structure.structure, stored, is_canonic=True, session=session)


def test_non_organic(session):
    na = NonOrganic.get(session, mol='[Na+]')
    assert na is not None and na.smiles == '[Na+]'
    assert NonOrganic.get(session, signature=na.signature).id == na.id
    assert NonOrganic.get(session, mol=smiles('[Cl-]')) is not None
    assert NonOrganic.get(session, mol='[K+]') is None
    assert session.scalar(select(func.count()).select_from(MoleculeStructure)
                          .where(MoleculeStructure.signature == na.signature)) == 0

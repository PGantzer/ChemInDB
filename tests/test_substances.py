"""Substance input forms and components."""
import pytest
from chython import smiles
from sqlalchemy import func, select

from chemindb.database import Molecule, NonOrganic, Substance


def n_molecules(session):
    return session.scalar(select(func.count()).select_from(Molecule))


def components(sub):
    return [(c.component_type, c.component_id, c.molar_fraction) for c in sub.components]


def test_single_smiles_reuses_stored_molecule(session, ids):
    before = n_molecules(session)
    sub = Substance('CCO', session)
    assert components(sub) == [('molecule', ids.molecules['ethanol'], None)]
    assert n_molecules(session) == before


def test_container_input(session, ids):
    sub = Substance(smiles('CCO'), session)
    assert components(sub) == [('molecule', ids.molecules['ethanol'], None)]


def test_dotted_smiles_gives_one_component_per_molecule(session, ids):
    sub = Substance('CCO.O', session, name='aqueous ethanol')
    assert sub.name == 'aqueous ethanol'
    assert components(sub) == [('molecule', ids.molecules['ethanol'], None), ('molecule', ids.molecules['water'], None)]


def test_same_molecule_twice(session, ids):
    sub = Substance('CCO.CCO', session)
    assert components(sub) == [('molecule', ids.molecules['ethanol'], None)] * 2


def test_list_of_molecules_and_fractions(session, ids):
    sub = Substance([('CCO', 0.6), (smiles('O'), 0.4)], session)
    assert components(sub) == [('molecule', ids.molecules['ethanol'], 0.6), ('molecule', ids.molecules['water'], 0.4)]
    sub = Substance(['CCO', smiles('CO')], session)
    assert components(sub) == [('molecule', ids.molecules['ethanol'], None), ('molecule', ids.molecules['methanol'], None)]


def test_new_molecule_is_created(session):
    before = n_molecules(session)
    sub = Substance('CCCCCCCCCO', session)
    assert n_molecules(session) == before + 1
    assert Molecule.get(session, smiles('CCCCCCCCCO')).id == sub.components[0].component_id


def test_salt_components_are_non_organic(session, ids):
    sub = session.get(Substance, ids.salt)
    assert sub.name == 'sodium chloride'
    assert [c.component_type for c in sub.components] == ['non_organic', 'non_organic']
    assert {c.non_organic.smiles for c in sub.components} == {'[Na+]', '[Cl-]'}
    assert NonOrganic.get(session, mol='[Na+]').id in {c.component_id for c in sub.components}


def test_structure_keeps_input_atom_numbers(session):
    query = smiles('OCC')                           # ethanol, other atom order than the stored one
    sub = Substance(query, session)
    structure = sub.components[0].structure
    assert str(structure) == str(query)
    assert {n: a.atomic_symbol for n, a in structure.atoms()} == {n: a.atomic_symbol for n, a in query.atoms()}


def test_substance_structure_is_union_of_components(session):
    sub = Substance('CCO.O', session)
    assert sub.structure.connected_components_count == 2
    assert {str(x) for x in sub.structure.split()} == {'CCO', 'O'}


@pytest.mark.parametrize('bad, error', [
    ([], ValueError),
    ('', ValueError),
    (42, TypeError),
    (None, TypeError),
    ('CCO>>CC=O', TypeError),
    ([('CCO', 0)], ValueError),
    ([('CCO', 1.5)], ValueError),
    ([('CCO', -0.2)], ValueError),
    ([('CCO', 'half')], TypeError),
    ([('CCO', True)], TypeError),
])
def test_invalid_input(session, bad, error):
    with pytest.raises(error):
        Substance(bad, session)


def test_session_required():
    with pytest.raises(TypeError):
        Substance('CCO', None)

"""Reaction storage, exact search and searches of molecules in reactions."""
import pytest
from chython import smiles

from chemindb.database import Molecule, NonOrganic, Reaction
from chemindb.utils import validate_molecule
from chemindb_testdata import ALT_MOLECULE, MOLECULES, REACTIONS, alternative_form, canon


def reaction_ids(result):
    return {r.id for r in result}


def containing(name, role=None):
    """Reactions of the data set that contain the molecule <name> (role: 'reactants' / 'products' / None)."""
    smi = str(canon(MOLECULES[name]))
    found = set()
    for rname, rsmi in REACTIONS.items():
        rxn = canon(rsmi)
        groups = [getattr(rxn, role)] if role else [rxn.reactants, rxn.products]
        if any(str(m) == smi for g in groups for m in g):
            found.add(rname)
    return found


# ---------------------------------------------------------------- storage and exact search

@pytest.mark.parametrize('name', list(REACTIONS))
def test_structure_round_trip(session, ids, name):
    r = session.get(Reaction, ids.reactions[name])
    expected = canon(REACTIONS[name])
    assert [str(m) for m in r.structure.reactants] == [str(m) for m in expected.reactants]
    assert [str(m) for m in r.structure.products] == [str(m) for m in expected.products]


@pytest.mark.parametrize('name', list(REACTIONS))
def test_get_stored_reaction(session, ids, name):
    assert reaction_ids(Reaction.get(canon(REACTIONS[name]), session=session)) == {ids.reactions[name]}


def test_get_from_reaction_smiles(session, ids):
    assert reaction_ids(Reaction.get(REACTIONS['esterification'], session=session)) == {ids.reactions['esterification']}


def test_get_unknown_reaction(session):
    assert reaction_ids(Reaction.get(canon('CCO>>CC=O'), session=session)) == set()


def test_get_fix_roles(session, ids):
    reverse = canon('CCOC(C)=O.O>>CC(=O)O.OCC')
    assert reaction_ids(Reaction.get(reverse, session=session)) == set()
    assert reaction_ids(Reaction.get(reverse, fix_roles=False, session=session)) == {ids.reactions['esterification']}


@pytest.mark.parametrize('bad, error', [(42, TypeError), (smiles('CCO'), TypeError)])
def test_get_invalid_input(session, bad, error):
    with pytest.raises(error):
        Reaction.get(bad, session=session)


def test_new_reaction(session):
    r = Reaction(canon('CCCO>>CCC=O'), session)
    session.add(r)
    session.flush()
    assert reaction_ids(Reaction.get(canon('CCCO>>CCC=O'), session=session)) == {r.id}
    assert Molecule.get(session, canon('CCC=O')) is not None      # new product stored as a molecule


@pytest.mark.parametrize('bad, error', [(smiles('CCO'), ValueError), (None, ValueError)])
def test_invalid_reaction(session, bad, error):
    with pytest.raises(error):
        Reaction(bad, session)


# ---------------------------------------------------------------- reactions with a molecule

@pytest.mark.parametrize('name', ['ethanol', 'water', 'acetic acid', 'benzoic acid', 'bromobenzene', 'naphthalene'])
def test_get_reactions_with(session, ids, name):
    query = canon(MOLECULES[name])
    as_ids = lambda names: {ids.reactions[n] for n in names}
    assert reaction_ids(Molecule.get_reactions_with(query, session=session)) == as_ids(containing(name))
    assert reaction_ids(Molecule.get_reactions_with(query, is_product=False, session=session)) == \
        as_ids(containing(name, 'reactants'))
    assert reaction_ids(Molecule.get_reactions_with(query, is_product=True, session=session)) == \
        as_ids(containing(name, 'products'))


@pytest.mark.parametrize('name', list(MOLECULES))
def test_reactions_equals_get_reactions_with(session, ids, name):
    m = session.get(Molecule, ids.molecules[name])
    query = canon(MOLECULES[name])
    for role in (None, True, False):
        assert reaction_ids(m.reactions(is_product=role)) == \
            reaction_ids(Molecule.get_reactions_with(query, is_product=role, session=session))


def test_get_reactions_with_alternative_structure(session, ids):
    pyridone = session.get(Molecule, ids.molecules[ALT_MOLECULE])
    alt = alternative_form(pyridone.canonic_structure.structure)
    assert reaction_ids(Molecule.get_reactions_with(alt, session=session)) == {ids.reactions['pyridone acetylation']}


def test_non_organic_reactions(session, ids):
    na = NonOrganic.get(session, mol='[Na+]')
    expected = {ids.reactions['finkelstein']}
    assert reaction_ids(na.reactions()) == expected
    assert reaction_ids(NonOrganic.get_reactions_with(smiles('[Na+]'), session=session)) == expected
    assert reaction_ids(NonOrganic.get_reactions_with(smiles('[I-]'), is_product=True, session=session)) == set()
    assert reaction_ids(NonOrganic.get_reactions_with(smiles('[Br-]'), is_product=True, session=session)) == expected
    assert reaction_ids(NonOrganic.get(session, mol='[Cl-]').reactions()) == set()     # only in the salt substance


def test_role_filter_type_checked(session):
    with pytest.raises(ValueError):
        Molecule.get_reactions_with(canon('CCO'), is_product='yes', session=session)


# ---------------------------------------------------------------- molecules similar to / containing a query, in reactions

def test_similars_in_reactions(session, ids):
    query = canon('CCO')
    hits = list(Molecule.get_similars_in_reactions(query, session, tanimoto_limit=0.5))
    molecules = {m.id for m, _, _ in Molecule.similars(query, session=session, tanimoto_limit=0.5)}
    expected = set().union(*(reaction_ids(session.get(Molecule, i).reactions()) for i in molecules))
    assert reaction_ids(r for r, _, _ in hits) == expected
    assert all(m.id in molecules for _, m, _ in hits)
    scores = [t for _, _, t in hits]
    assert scores == sorted(scores, reverse=True)
    ethanol = session.get(Molecule, ids.molecules['ethanol'])
    assert {(r.id, m.id) for r, m, _ in ethanol.similars_in_reactions(tanimoto_limit=0.5)} == \
        {(r.id, m.id) for r, m, _ in hits}


def test_substructures_in_reactions(session):
    query = smiles('c1ccccc1')
    hits = list(Molecule.get_substructures_in_reactions(query, tanimoto_limit=0.1, session=session))
    molecules = {m.id for m, _, _ in Molecule.substructures(query, session=session, tanimoto_limit=0.1)}
    expected = set().union(*(reaction_ids(session.get(Molecule, i).reactions()) for i in molecules))
    assert reaction_ids(r for r, _, _ in hits) == expected
    assert all(m.id in molecules for _, m, _ in hits)
    products = list(Molecule.get_substructures_in_reactions(query, tanimoto_limit=0.1, is_product=True,
                                                            session=session))
    assert {(r.id, m.id) for r, m, _ in products} <= {(r.id, m.id) for r, m, _ in hits}


# ---------------------------------------------------------------- reaction similarity / substructure

@pytest.mark.parametrize('name', ['esterification', 'benzoate', 'acetylation', 'oxidation', 'toluene oxidation'])
def test_reaction_similars_finds_itself(session, ids, name):
    stored_rxn = session.get(Reaction, ids.reactions[name])
    hits = list(Reaction.similars(stored_rxn, ordered=True))
    scores = [t for _, _, t in hits]
    assert scores == sorted(scores, reverse=True)
    own = [(mols, t) for r, mols, t in hits if r.id == stored_rxn.id]
    assert len(own) == 1
    organic = sum(validate_molecule(m) for m in stored_rxn.structure.molecules())
    assert own[0][1] >= organic                       # each organic component matches itself with t = 1
    assert len(hits) == len({r.id for r, _, _ in hits})


@pytest.mark.parametrize('name', ['esterification', 'acetylation', 'toluene oxidation'])
def test_reaction_substructures_finds_itself(session, ids, name):
    stored_rxn = session.get(Reaction, ids.reactions[name])
    hits = list(Reaction.substructures(stored_rxn.structure, ordered=True, session=session))
    assert stored_rxn.id in {r.id for r, _, _ in hits}
    scores = [t for _, _, t in hits]
    assert scores == sorted(scores, reverse=True)
    assert all(mols for _, mols, _ in hits)


def test_reaction_search_without_organic_molecule(session):
    with pytest.raises(ValueError):
        Reaction.similars(smiles('[Na+].[Cl-]>>[Na+].[Cl-]'), session=session)

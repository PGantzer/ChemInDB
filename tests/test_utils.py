"""chemindb.utils: no database needed."""
from hashlib import sha512

import pytest
from chython import smiles

from chemindb.utils import (check_tanimoto_limit, get_canonic_signature, get_fingerprint, implicit_hydrogens_query,
                            validate_molecule)

FP = {'min_radius': 1, 'max_radius': 6, 'length': 2048, 'number_active_bits': 2, 'number_bit_pairs': 4}


def canonical(smi):
    mol = smiles(smi)
    mol.canonicalize()
    return mol


@pytest.mark.parametrize('value, expected', [(0.7, 0.7), (1, 1.0), (1.0, 1.0), (0.01, 0.01)])
def test_tanimoto_limit_valid(value, expected):
    assert check_tanimoto_limit(value) == expected
    assert isinstance(check_tanimoto_limit(value), float)


@pytest.mark.parametrize('value', [0, 0.0, -0.1, 1.01, 2, True, False, '0.7', None, [0.7]])
def test_tanimoto_limit_invalid(value):
    with pytest.raises(ValueError):
        check_tanimoto_limit(value)


@pytest.mark.parametrize('smi, organic', [
    ('CCO', True), ('c1ccccc1Br', True), ('O', True), ('CS(=O)(=O)Cl', True), ('C[Si](C)(C)O', True),
    ('[Na+]', False), ('[Cl-]', False), ('[Fe]', False), ('C[Sn](C)(C)C', False),
    # hydrogen atoms: isotopes and H2 are organic, a plain explicit H on another atom is not (not canonicalized)
    ('ClC(Cl)(Cl)[2H]', True), ('[2H]O[2H]', True), ('[3H]C', True), ('[H][H]', True), ('[2H][2H]', True),
    ('[H]c1ccccc1', False), ('[H]O[H]', False), ('[H-]', False), ('[H+]', False),
])
def test_validate_molecule(smi, organic):
    assert validate_molecule(smiles(smi)) is organic


@pytest.mark.parametrize('smi, canonic', [('[H]c1ccccc1', 'c1ccccc1'), ('[H]O[H]', 'O')])
def test_explicit_hydrogens_organic_once_canonicalized(smi, canonic):
    mol = smiles(smi)
    mol.canonicalize()
    assert validate_molecule(mol) and str(mol) == canonic


def test_signature_is_sha512_of_smiles():
    mol = smiles('CCO')
    assert get_canonic_signature(mol) == sha512(str(mol).encode()).hexdigest()
    assert get_canonic_signature('CCO') == get_canonic_signature(mol)   # SMILES accepted too


@pytest.mark.parametrize('a, b', [('CCO', 'OCC'), ('Cc1ccccc1', 'c1ccccc1C'), ('OC(=O)c1ccccc1', 'c1cccc(c1)C(O)=O')])
def test_signature_independent_of_atom_order(a, b):
    assert get_canonic_signature(smiles(a)) == get_canonic_signature(smiles(b))


@pytest.mark.parametrize('a, b', [('CCO', 'COC'), ('Cc1ccccc1', 'c1ccccc1'), ('CC(=O)O', 'CC(=O)[O-]')])
def test_signature_differs_between_molecules(a, b):
    assert get_canonic_signature(smiles(a)) != get_canonic_signature(smiles(b))


@pytest.mark.parametrize('labeled, plain', [
    ('ClC(Cl)(Cl)[2H]', 'ClC(Cl)Cl'), ('[2H]O[2H]', 'O'), ('[2H]C([2H])([2H])O[2H]', 'CO'), ('[H][2H]', '[H][H]'),
    ('[2H][2H]', '[H][H]'), ('[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]', 'c1ccccc1'), ('[2H]c1ccc2ccccc2c1', 'c1ccc2ccccc2c1'),
    ('[2H]n1ccc2ccccc12', 'c1ccc2[nH]ccc2c1'), ('[2H]C([2H])([2H])c1ccccc1', 'Cc1ccccc1'), ('[13CH4]', 'C'),
    ('[18OH2]', 'O'), ('[3H]C', 'C'),
])
def test_fingerprint_ignores_isotopes(labeled, plain):
    """A labeled compound has the fingerprint of the unlabeled one; the molecule itself is not modified."""
    mol = canonical(labeled)
    before = str(mol)
    assert sorted(get_fingerprint(mol, FP)) == sorted(canonical(plain).linear_bit_set(**FP))
    assert str(mol) == before
    assert get_canonic_signature(mol) != get_canonic_signature(canonical(plain))   # exact search keeps isotopes


@pytest.mark.parametrize('smi', ['CCO', 'c1ccccc1', '[H][H]', 'CC(=O)[O-].[NH4+]', 'C[C@H](N)C(=O)O'])
def test_fingerprint_without_isotopes_unchanged(smi):
    mol = canonical(smi)
    assert get_fingerprint(mol, FP) == mol.linear_bit_set(**FP)


@pytest.mark.parametrize('with_h, plain', [
    ('[H]C(Cl)(Cl)Cl', 'ClC(Cl)Cl'), ('[H]c1ccccc1', 'c1ccccc1'), ('[H]O[H]', 'O'), ('[H][C@@](C)(N)C(=O)O', 'CC(N)C(=O)O'),
    ('[H]C1=CC=CC=C1', 'C1=CC=CC=C1'), ('[2H]C1=CC=CC=C1', 'C1=CC=CC=C1'), ('[1H]C(Cl)(Cl)Cl', 'ClC(Cl)Cl'),
])
def test_fingerprint_ignores_explicit_hydrogens(with_h, plain):
    """Hydrogens written as atoms are left out, the molecule itself is not modified; no aromaticity change."""
    mol = smiles(with_h)
    before = str(mol)
    assert sorted(get_fingerprint(mol, FP)) == sorted(smiles(plain).linear_bit_set(**FP))
    assert str(mol) == before


@pytest.mark.parametrize('smi', ['[H][H]', '[H][2H]', '[2H][2H]', '[3H][3H]'])
def test_fingerprint_of_hydrogen_molecule(smi):
    fp = get_fingerprint(canonical(smi), FP)
    assert fp and fp == canonical('[H][H]').linear_bit_set(**FP)


def test_fingerprint_of_lone_hydrogen():
    assert get_fingerprint(canonical('[2H]'), FP) == get_fingerprint(canonical('[H]'), FP) != set()


def test_fingerprint_of_invalid_aromatic_labeled_query():
    """No aromaticity perception: a raw query chython cannot kekulize still gets a fingerprint."""
    assert get_fingerprint(smiles('[2H]c1cccc1'), FP) == smiles('c1cccc1').linear_bit_set(**FP)


@pytest.mark.parametrize('query, searched', [('[H]C(Cl)(Cl)Cl', 'ClC(Cl)Cl'), ('[1H]C(Cl)(Cl)Cl', 'ClC(Cl)Cl'),
                                             ('[H]C1=CC=CC=C1', 'c1ccccc1'), ('[H]c1ccccc1[2H]', '[2H]c1ccccc1'),
                                             ('[H][H]', '[H][H]'), ('ClC(Cl)(Cl)[2H]', 'ClC(Cl)(Cl)[2H]')])
def test_implicit_hydrogens_query(query, searched):
    mol = smiles(query)
    before = str(mol)
    assert implicit_hydrogens_query(mol) == canonical(searched)
    assert str(mol) == before

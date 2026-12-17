"""chemindb.utils: no database needed."""
from hashlib import sha512

import pytest
from chython import smiles

from chemindb.utils import check_tanimoto_limit, get_canonic_signature, validate_molecule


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

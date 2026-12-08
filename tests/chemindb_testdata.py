"""Data set and helpers shared by the tests (imported by conftest.py and the test modules)."""
import contextlib
import io

from chython import smiles


# ---------------------------------------------------------------- data set (hand-written, ~30 molecules)

def canon(s):
    """Molecule or reaction from SMILES, canonicalized (aromatic rings, canonical tautomer)."""
    m = smiles(s)
    m.canonicalize()
    return m


MOLECULES = {
    'methanol': 'CO', 'ethanol': 'CCO', 'propanol': 'CCCO', 'butanol': 'CCCCO', 'water': 'O',
    'acetic acid': 'CC(=O)O', 'ethyl acetate': 'CCOC(C)=O',
    'cyclohexane': 'C1CCCCC1', 'cyclohexanol': 'OC1CCCCC1', 'cyclohexanone': 'O=C1CCCCC1',
    'benzene': 'c1ccccc1', 'toluene': 'Cc1ccccc1', 'ethylbenzene': 'CCc1ccccc1', 'phenol': 'Oc1ccccc1',
    'anisole': 'COc1ccccc1', 'benzoic acid': 'OC(=O)c1ccccc1', 'methyl benzoate': 'COC(=O)c1ccccc1',
    'p-toluic acid': 'Cc1ccc(cc1)C(=O)O', 'bromobenzene': 'Brc1ccccc1', 'iodobenzene': 'Ic1ccccc1',
    'aniline': 'Nc1ccccc1', 'acetanilide': 'CC(=O)Nc1ccccc1', 'naphthalene': 'c1ccc2ccccc2c1',
    'pyridine': 'c1ccncc1', '2-pyridone': 'O=c1cccc[nH]1', '2-pyridyl acetate': 'CC(=O)Oc1ccccn1',
}

# reactions only use molecules above, plus sodium / halide ions (stored as NonOrganic)
REACTIONS = {
    'esterification': 'CC(=O)O.OCC>>CCOC(C)=O.O',
    'benzoate': 'OC(=O)c1ccccc1.CO>>COC(=O)c1ccccc1.O',
    'acetylation': 'Nc1ccccc1.CC(=O)O>>CC(=O)Nc1ccccc1.O',
    'oxidation': 'OC1CCCCC1>>O=C1CCCCC1',
    'finkelstein': 'Brc1ccccc1.[Na+].[I-]>>Ic1ccccc1.[Na+].[Br-]',
    'toluene oxidation': 'Cc1ccccc1>>OC(=O)c1ccccc1',
    'pyridone acetylation': 'O=c1cccc[nH]1.CC(=O)O>>CC(=O)Oc1ccccn1.O',
}

ALT_MOLECULE = '2-pyridone'   # also stored with a second, non-canonical structure (2-hydroxypyridine tautomer)


def alternative_form(structure):
    """2-hydroxypyridine tautomer of the stored 2-pyridone, same atom numbers."""
    return next(t for t in structure.enumerate_tautomers()
                if str(t) != str(structure) and not int(t))   # neutral tautomer only


def quiet(f, *a, **k):
    """Call f without its prints and progress bars."""
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return f(*a, **k)

# -*- coding: utf-8 -*-
#
#  Copyright 2025-2026 Philippe Gantzer
#  Copyright 2021 Timur Gimadiev <timur.gimadiev@gmail.com>
#  Copyright 2021 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of ChemInDB, based on CGRdb.
#
#  ChemInDB is free software; you can redistribute it and/or modify
#  it under the terms of the GNU Lesser General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""Helper functions shared by the database classes: signatures, organic check, similarity limits."""

from chython import MoleculeContainer, smiles
from datasketch import MinHashLSH
from hashlib import sha512
organic_set = {'H', 'B', 'C', 'N', 'O', 'Si', 'P', 'S', 'Se', 'F', 'Cl', 'Br', 'I'}


def get_canonic_signature(mol: MoleculeContainer | str) -> str:
    """Signature of a molecule: SHA-512 hex digest of its SMILES string as written by chython.

    The signature is the key of exact search, so the same molecule must always be given in the same form
    (e.g. canonicalized with ``mol.canonicalize()``): aromatic and Kekulé forms give different signatures.

    :param mol: chython.MoleculeContainer or SMILES string.
    :return: 128-character hexadecimal string.
    """
    if isinstance(mol, str):
        mol = smiles(mol)
    return sha512(str(mol).encode()).hexdigest()


def get_fingerprint(mol: MoleculeContainer, settings: dict) -> set[int]:
    """Fingerprint of a molecule for similarity and substructure screening: chython's ``linear_bit_set`` of
    the molecule without isotopes, so that a labeled compound (CDCl3, D2O, 13CH4...) has the fingerprint of
    the unlabeled one and the two are found together by similarity search (Tanimoto 1).

    Only the fingerprint ignores isotopes: exact search (signatures) and substructure graph matching keep
    them, so CDCl3 and CHCl3 stay two molecules. Molecules without isotopes get plain ``linear_bit_set``.

    :param mol: chython.MoleculeContainer, not modified.
    :param settings: keyword arguments of ``linear_bit_set`` (``fingerprint`` setting of the Config).
    :return: set of fingerprint bits, as ``linear_bit_set`` gives them.
    """
    if any(a.isotope for _, a in mol.atoms()):
        mol = mol.copy()
        for _, a in mol.atoms():
            a.isotope = None
        mol.kekule()
        mol.implicify_hydrogens()
        mol.thiele()
    return mol.linear_bit_set(**settings)


def validate_molecule(mol):
    """Tells whether a molecule is stored as an organic :class:`~chemindb.database.Molecule`
    (neutral, with atoms of organic_set only. Has a fingerprint, is searchable by similarity and substructure)
    or as a :class:`~chemindb.database.NonOrganic`.

    Hydrogen atoms are accepted where canonicalization keeps them explicit: isotopes (deuterium, tritium, as in
    CDCl3 or D2O) and H2. A plain explicit H on another atom (e.g. [H]c1ccccc1, not canonicalized) is refused: it
    would make a second molecule beside its implicit-H form (benzene); canonicalize() makes such hydrogens implicit.

    :param mol: chython.MoleculeContainer.
    :return: True if the molecule has no net charge and only contains B, C, N, O, Si, P, S, Se, F, Cl, Br, I
        (hydrogens are implicit), False otherwise.
    """
    if int(mol):
        return False
    for n, a in mol.atoms():
        if a.atomic_symbol not in organic_set:
            return False
        if a.atomic_symbol == 'H' and a.isotope in (None, 1) and any(mol.atom(m).atomic_symbol != 'H' for m in mol._bonds[n]):
            return False
    return True


def check_tanimoto_limit(limit):
    """Validates a Tanimoto limit.

    :param limit: number in ]0, 1] (bool is refused).
    :return: the limit as float.
    :raises ValueError: if the limit is not a number in ]0, 1].
    """
    if isinstance(limit, bool) or not isinstance(limit, (int, float)) or not 0. < limit <= 1.:
        raise ValueError(f"tanimoto_limit must be a number in (0, 1], got {limit!r} ({type(limit).__name__})")
    return float(limit)


class MinHashLSH(MinHashLSH):
    """datasketch.MinHashLSH whose band keys are integers instead of bytes, so that they can be stored
    in the BigInteger ``key`` column of :class:`~chemindb.database.MoleculeSimilarityIndex`.
    """

    def _byteswap(self, hs):
        return int.from_bytes(hs.byteswap().data, 'big')

    def _hashed_byteswap(self, hs):
        return self.hashfunc(int.from_bytes(hs.byteswap().data, 'big'))


__all__ = ['validate_molecule', 'MinHashLSH', 'get_canonic_signature']

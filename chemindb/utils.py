# -*- coding: utf-8 -*-
#
#  Copyright 2025 Philippe Gantzer <p.gantzer@icredd.hokudai.ac.jp>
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
from chython import MoleculeContainer, smiles
from datasketch import MinHashLSH
from hashlib import sha512
organic_set = {'B', 'C', 'N', 'O', 'Si', 'P', 'S', 'Se', 'F', 'Cl', 'Br', 'I'}


def get_canonic_signature(mol: MoleculeContainer | str) -> str:
    if isinstance(mol, str):
        mol = smiles(mol)
    return sha512(str(mol).encode()).hexdigest()


def validate_molecule(mol):
    if int(mol):
        return False
    for n, a in mol.atoms():
        if a.atomic_symbol not in organic_set:
            return False
    return True


def check_tanimoto_limit(limit):
    if isinstance(limit, bool) or not isinstance(limit, (int, float)) or not 0. < limit <= 1.:
        raise ValueError(f"tanimoto_limit must be a number in (0, 1], got {limit!r} ({type(limit).__name__})")
    return float(limit)


class MinHashLSH(MinHashLSH):

    def _byteswap(self, hs):
        return int.from_bytes(hs.byteswap().data, 'big')

    def _hashed_byteswap(self, hs):
        return self.hashfunc(int.from_bytes(hs.byteswap().data, 'big'))


__all__ = ['validate_molecule', 'MinHashLSH', 'get_canonic_signature']

# -*- coding: utf-8 -*-
#
#  Copyright 2021 Timur Gimadiev <timur.gimadiev@gmail.com>
#  Copyright 2021 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of CGRdb.
#
#  CGRdb is free software; you can redistribute it and/or modify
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

from .config import Base
from . import molecule
from ..utils import validate_molecule

from collections.abc import Iterable as abcIterable
from functools import cached_property, reduce
from operator import or_
from typing import Tuple, Iterable, Union, Dict, List, Optional, Required
from chython import MoleculeContainer, smiles as smiles_chython

from sqlalchemy.types import ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, relationship, Session
from sqlalchemy.sql.schema import ForeignKey
from sqlalchemy import select
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .molecule import Molecule, NonOrganic
    from .reaction import ReactionSubstance



class Substance(Base):
    __tablename__ = 'substance'

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str | None]

    reactions: Mapped[list['ReactionSubstance']] = relationship(back_populates='substance', cascade="save-update")
    components: Mapped[list['SubstanceStructure']] = relationship(back_populates='substance', cascade="save-update")

    def __init__(self, substance: Iterable[Tuple[MoleculeContainer, Optional[float]]], session: Session, name=None):
        """
        :param substance:
        """
        args_init = {'name':name} if name else {}
        components = []

        if not isinstance(substance, abcIterable):
            raise ValueError("Iterable type consisted of tuples should be provided")
        for mol, frac in list(substance):
            subst = SubstanceStructure(mol, self, session, molar_fraction=frac)
            session.add(subst)
            components.append(subst)
            session.flush()
        args_init['components'] = components
        super().__init__(**args_init)


    @cached_property
    def structure(self) -> MoleculeContainer:
        return reduce(or_, (x.structure for x in self.components))


class SubstanceStructure(Base):
    __tablename__ = 'substance_structure'

    id: Mapped[int] = mapped_column(primary_key=True)
    molar_fraction: Mapped[float | None]
    _mapping: Mapped[Dict[int, int] | None] = mapped_column(ARRAY(Integer))
    substance_id: Mapped[int] = mapped_column(ForeignKey("substance.id"))
    substance: Mapped['Substance'] = relationship(back_populates='components')
    molecule_id: Mapped[int | None] = mapped_column(ForeignKey("molecule.id"), nullable=True)
    molecule: Mapped['Molecule | None'] = relationship(back_populates='substances')
    non_organic_id: Mapped[int | None] = mapped_column(ForeignKey("non_organic.id"), nullable=True)
    non_organic: Mapped['NonOrganic | None'] = relationship(back_populates='substances')

    def __init__(self, structure: MoleculeContainer, substance: Substance, session: Session, /, *,
                 molar_fraction: Optional[float] = None,):
        if not isinstance(structure, MoleculeContainer):
            raise ValueError('First element of tuple should be CGRtools.MoleculeContainer')
        if molar_fraction is not None and not isinstance(molar_fraction, float):
            raise TypeError('molar_fraction should be of float type')

        sao = structure.smiles_atoms_order
        signature = bytes(smiles_chython(str(structure)))

        if validate_molecule(structure):
            if (ms := session.scalar(select(molecule.MoleculeStructure).where(molecule.MoleculeStructure.signature == signature))
            ) is None:
                struct = molecule.Molecule(structure)
                session.add(struct)
                session.flush()
                mapping = None
            else:
                struct = ms.molecule
                mapping = dict(zip(ms._fast_mapping, sao))
            mol = struct
            non_organic = None
        else:
            if (struct := session.scalar(select(molecule.NonOrganic).where(molecule.NonOrganic.signature == signature))) is None:
                struct = molecule.NonOrganic(structure)
                session.add(struct)
                session.flush()
                mapping = None
            else:
                mapping = dict(zip(struct._fast_mapping, sao))
            mol = None
            non_organic = struct
        mapping = list(mapping.items()) if mapping else None

        super().__init__(molar_fraction=molar_fraction, molecule=mol, _mapping=mapping,
                         non_organic=non_organic, substance=substance)

    @cached_property
    def structure(self):
        if not self.molecule and not self.non_organic:
            return
        st = self.molecule.canonic_structure.structure if self.molecule else self.non_organic.structure
        if self.mapping:
            st = st.copy()
            st.remap(self.mapping)
        return st

    @cached_property
    def mapping(self):
        return dict(self._mapping) if self._mapping else {}


__all__ = ['SubstanceStructure', 'Substance']

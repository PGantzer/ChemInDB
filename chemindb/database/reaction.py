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
from functools import cached_property
from typing import Union, List, Dict, Tuple, Optional

from chython.containers import ReactionContainer
from chython import smiles

from sqlalchemy.types import ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, relationship, Session, object_session
from sqlalchemy.sql.schema import ForeignKey
from sqlalchemy.sql import select, union_all, func, intersect

from .config import Base, return_stmt_result_or_err, Config
from . import substance, molecule
from ..utils import validate_molecule


class Reaction(Base):
    __tablename__ = "reaction"

    id: Mapped[int] = mapped_column(primary_key=True)
    substances: Mapped[list['ReactionSubstance']] = relationship(back_populates='reaction', cascade="save-update")
    reaction_center: Mapped[str | None]

    def __init__(self, reaction: ReactionContainer, session: Session, *, config: Optional[Config] = None):
        if not session or not isinstance(session, Session):
            raise ValueError("session not provided, or not of type SQLAlchemy.Session, for Reaction initialization")
        rs = []
        if isinstance(reaction, str):
            reaction = smiles(reaction)
        if reaction is None or not isinstance(reaction, ReactionContainer) or (not reaction.reactants and not reaction.products):
            raise ValueError(f"A reaction with at least one molecule is needed, got {type(reaction)}")
        if any(x.connected_components_count > 1 for x in reaction.molecules()):
            raise ValueError('Each chython.MoleculeContainer should contain only one sole graph(molecule)')
        for x in reaction.reactants:
            s = ReactionSubstance(substance.Substance(((x, None),), session, config=config), False, self)
            session.add(s)
            rs.append(s)
        for x in reaction.products:
            s = ReactionSubstance(substance.Substance(((x, None),), session, config=config), True, self)
            session.add(s)
            rs.append(s)
        session.flush()
        super().__init__(substances=rs)

    @cached_property
    def structure(self) -> ReactionContainer:
        reactants = []
        products = []
        for i in self.substances:
            if i.is_product:
                products.append(i.structure)
            else:
                reactants.append(i.structure)
        return ReactionContainer(reactants=reactants, products=products)

    # @classmethod
    # def __postprocess_list_reactions(cls, result):
    #     reaction, mols, score = result
    #     return session.get(Reaction, reaction), [session.get(molecule.Molecule, x) for x in mols], score

    @classmethod
    def get(cls, reaction: ReactionContainer|str, fix_roles: bool = True, request_only: bool = False,
            session: Optional[Session] = None):
        if isinstance(reaction, str):
            reaction = smiles(reaction)
        if not isinstance(reaction, ReactionContainer):
            raise TypeError('chython.ReactionContainer or reaction SMILES expected as input')
        reactants = []
        for mol in reaction.reactants:
            args = {'m_structure': mol, 'request_only': True, 'is_product': False if fix_roles else None}
            reactants.append(molecule.Molecule.get_reactions_with(**args) if validate_molecule(mol)
                             else molecule.NonOrganic.get_reactions_with(**args))
        for mol in reaction.products:
            args = {'m_structure': mol, 'request_only': True, 'is_product': True if fix_roles else None}
            reactants.append(molecule.Molecule.get_reactions_with(**args) if validate_molecule(mol)
                             else molecule.NonOrganic.get_reactions_with(**args))
        if not reactants:
            raise ValueError('The searched reaction does not contain molecules')
        return return_stmt_result_or_err(select(Reaction).from_statement(intersect(*reactants)),
                                         request_only, session, True)


    def similars(self: Union[ReactionContainer, "Reaction"], ordered: bool = False,
                 fix_roles: bool = True, request_only = False, session: Session = None):
        if isinstance(self, ReactionContainer):
            reaction = self
            self = Reaction
        elif isinstance(self, Reaction):
            reaction = self.structure
            session = object_session(self) if session is None else session
        else:
            raise TypeError("chython.ReactionContainer or CGRdb.Reaction expected as input")
        all_selects = []
        for mol in reaction.reactants:
            if validate_molecule(mol):
                all_selects.append(
                    molecule.Molecule.get_similars_in_reactions(mol, ordered=ordered,
                                                                is_product=False if fix_roles else None,
                                                                request_only=True,
                                                                session=session))
        for mol in reaction.products:
            if validate_molecule(mol):
                all_selects.append(
                    molecule.Molecule.get_similars_in_reactions(mol, ordered=ordered,
                                                                is_product=True if fix_roles else None,
                                                                request_only=True,
                                                                session=session))
        if not all_selects:
            raise ValueError("This reaction consist only from molecules with Non_organic atoms or ions,"
                             " similarity search is not available for them")
        request_core = union_all(*all_selects).subquery("request_core")

        grouped_subq = (select(request_core.c.reaction_id,
                               func.array_agg(request_core.c.m).label("x"),
                               func.sum(request_core.c.t).label("t"))
                        .group_by(request_core.c.reaction_id)
                        .subquery("s"))

        request = (select(Reaction,
                          grouped_subq.c.x,
                          grouped_subq.c.t)
                   # func.array_length(grouped_subq.c.x, 1).label("l")
                   .join(Reaction, Reaction.id == grouped_subq.c.reaction_id))
        if ordered:
            request = request.order_by(grouped_subq.c.t.desc())

        return return_stmt_result_or_err(request, request_only, session,
                                         postprocess=self.__postprocess_substructures)


    def substructures(self: Union[ReactionContainer, "Reaction"], ordered: bool = False,
                      fix_roles: bool = True, request_only = False, session: Session = None):
        if isinstance(self, ReactionContainer):
            reaction = self
            self = Reaction
        elif isinstance(self, Reaction):
            reaction = self.structure
            session = object_session(self) if session is None else session
        else:
            raise TypeError("chython.ReactionContainer or CGRdb.Reaction expected as input")
        all_selects = []
        for mol in reaction.reactants:
            if validate_molecule(mol):
                all_selects.append(
                    molecule.Molecule.get_substructures_in_reactions(mol,
                                                                     ordered=ordered,
                                                                     is_product=False if fix_roles else None,
                                                                     request_only=True,
                                                                     session=session))
        for mol in reaction.products:
            if validate_molecule(mol):
                all_selects.append(
                    molecule.Molecule.get_substructures_in_reactions(mol,
                                                                     ordered=ordered,
                                                                     is_product=True if fix_roles else None,
                                                                     request_only=True,
                                                                     session=session))
        if not all_selects:
            raise ValueError("This reaction consist only from molecules with Non_organic atoms or ions,"
                             " substructure search is not available for them")
        request_core = union_all(*all_selects).subquery("request_core")

        grouped_subq = (select(request_core.c.reaction_id,
                               func.array_agg(request_core.c.m).label("x"),
                               func.sum(request_core.c.t).label("t"))
                        .group_by(request_core.c.reaction_id)
                        .subquery("s"))

        request = (select(Reaction,
                          grouped_subq.c.x,
                          grouped_subq.c.t)
                          # func.array_length(grouped_subq.c.x, 1).label("l")
                   .join(Reaction, Reaction.id == grouped_subq.c.reaction_id))
        if ordered:
            request = request.order_by(grouped_subq.c.t.desc())

        return return_stmt_result_or_err(request, request_only, session,
                                         postprocess=self.__postprocess_substructures)


    @staticmethod
    def __postprocess_substructures(result, session: Session):
        rows = list(result)
        ids = {i for _, mol_ids, _ in rows for i in mol_ids if i is not None}
        mols = {m.id: m for m in session.scalars(select(molecule.Molecule).where(molecule.Molecule.id.in_(ids)))}
        return iter([(r, [mols[i] for i in mol_ids if i is not None], t) for r, mol_ids, t in rows])


class ReactionSubstance(Base):
    __tablename__ = "reaction_substance"
    id: Mapped[int] = mapped_column(primary_key=True)
    is_product: Mapped[bool]
    reaction_id: Mapped[int] = mapped_column(ForeignKey("reaction.id"))
    reaction: Mapped['Reaction'] = relationship(back_populates='substances')
    substance_id: Mapped[int] = mapped_column(ForeignKey("substance.id"))
    substance: Mapped['substance.Substance'] = relationship(back_populates='reactions', cascade="save-update")
    _mapping: Mapped[tuple | None] = mapped_column(ARRAY(Integer))

    def __init__(self, subst: 'substance.Substance', is_product: bool, reaction: Reaction, *,
                 mapping: Union[Dict[int, int], List[Tuple[int, int]], None] = None):
        if isinstance(mapping, dict):
            if not all(isinstance(x, int) for x in mapping.items() for x in x):
                raise TypeError('Mapping is dict that contains following structure: '
                                '{int (atom of substance) : int (atom of Substance)}')
            mapping = list(mapping.items())
        elif isinstance(mapping, (tuple, list)):
            if not all(isinstance(x, (tuple, list)) and len(x) == 2 and all(isinstance(y, int) for y in x)
                       for x in mapping):
                raise TypeError('For the tuple pairs of integers following constructions should be applied: '
                                '[(int (atom of substance), int (atom of Substance)),...]')
        elif mapping is not None:
            raise TypeError('Mapping of Reaction to Substance expected')
        super().__init__(reaction=reaction, substance=subst, is_product=is_product, _mapping=mapping)

    @cached_property
    def structure(self):
        if self.mapping:
            st = self.substance.structure.copy()
            st.remap(self.mapping)
            return st
        return self.substance.structure

    @cached_property
    def mapping(self):
        return dict(self._mapping) if self._mapping else {}


__all__ = ['Reaction', 'ReactionSubstance']

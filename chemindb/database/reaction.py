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
"""Reactions and their searches."""

from functools import cached_property
from typing import Union, List, Dict, Tuple, Optional, TYPE_CHECKING

from chython.containers import ReactionContainer
from chython import smiles

from sqlalchemy.types import ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, relationship, Session, object_session
from sqlalchemy.sql.schema import ForeignKey
from sqlalchemy.sql import select, union_all, func, intersect

from .config import Base, return_stmt_result_or_err, Config
from . import substance, molecule
from ..utils import validate_molecule

if TYPE_CHECKING:
    from .substance import Substance


class Reaction(Base):
    """A reaction: reactant and product substances (:class:`ReactionSubstance`), one per molecule of the
    reaction. Molecules and non-organic species are shared with the rest of the database.
    """
    __tablename__ = "reaction"

    id: Mapped[int] = mapped_column(primary_key=True)
    substances: Mapped[list['ReactionSubstance']] = relationship(back_populates='reaction', cascade='save-update', order_by='ReactionSubstance.id')

    def __init__(self, reaction: ReactionContainer, session: Session, *, config: Optional[Config] = None):
        """New reaction. Each reactant and product becomes a one-component Substance; known molecules are reused.
        Add it to the session and commit to store it.

        :param reaction: chython.ReactionContainer or reaction SMILES.
        :param session: session.
        :param config: Config to read the fingerprint settings from (a new one by default).
        :raises TypeError: if session is not a SQLAlchemy Session.
        :raises ValueError: if the reaction has no molecule, or a molecule with several components.
        """
        if not session or not isinstance(session, Session):
            raise TypeError("session not provided, or not of type SQLAlchemy.Session, for Reaction initialization")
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
        """The reaction as a chython.ReactionContainer."""
        reactants = []
        products = []
        for i in self.substances:
            if i.is_product:
                products.append(i.structure)
            else:
                reactants.append(i.structure)
        return ReactionContainer(reactants=reactants, products=products)

    @classmethod
    def get(cls, reaction: ReactionContainer|str, fix_roles: bool = True, session: Optional[Session] = None):
        """Exact search: reactions containing every molecule of the query (canonical or alternative structures).

        Stored reactions with additional molecules are also returned.

        :param reaction: chython.ReactionContainer or reaction SMILES.
        :param fix_roles: molecules must have the same role (reactant/product) as in the query.
        :param session: session.
        :return: iterable of Reaction.
        :raises TypeError: if reaction is not a reaction.
        :raises ValueError: if the reaction contains no molecule.
        """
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
                                         False, session, True)


    def similars(self: Union[ReactionContainer, "Reaction"], ordered: bool = False,
                 fix_roles: bool = True, session: Optional[Session] = None):
        """Reactions whose molecules are similar to those of the query, see :meth:`Molecule.similars
        <chemindb.database.Molecule.similars>`. Non-organic species of the query are ignored.

        Call as ``reaction.similars()`` on a stored Reaction, or ``Reaction.similars(rxn, session=session)``.

        :param ordered: sort by score, highest first.
        :param fix_roles: compare reactants with reactants and products with products only.
        :param session: session (not needed for a stored Reaction).
        :return: iterator of (Reaction, list of matched Molecules, score), where score is the sum of the
            similarities of the matches; reactions matching more query molecules score higher.
        :raises TypeError: if the query is not a Reaction or chython.ReactionContainer.
        :raises ValueError: if the query contains no organic molecule.
        """
        if isinstance(self, ReactionContainer):
            reaction = self
        elif isinstance(self, Reaction):
            reaction = self.structure
            session = object_session(self) if session is None else session
        else:
            raise TypeError("chython.ReactionContainer or chemindb.Reaction expected as input")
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
                   .join(Reaction, Reaction.id == grouped_subq.c.reaction_id))
        if ordered:
            request = request.order_by(grouped_subq.c.t.desc())

        return return_stmt_result_or_err(request, False, session,
                                         postprocess=Reaction.__postprocess_substructures)


    def substructures(self: Union[ReactionContainer, "Reaction"], ordered: bool = False,
                      fix_roles: bool = True, session: Optional[Session] = None):
        """Reactions whose molecules contain those of the query as substructures, see :meth:`Molecule.substructures
        <chemindb.database.Molecule.substructures>` (default limit ``lsh_threshold``).
        Non-organic species of the query are ignored.

        :param ordered: sort by score, highest first.
        :param fix_roles: compare reactants with reactants and products with products only.
        :param session: session (not needed for a stored Reaction).
        :return: iterator of (Reaction, list of matched Molecules, score), score being the sum of the t values.
        :raises TypeError: if the query is not a Reaction or chython.ReactionContainer.
        :raises ValueError: if the query contains no organic molecule.
        """
        if isinstance(self, ReactionContainer):
            reaction = self
        elif isinstance(self, Reaction):
            reaction = self.structure
            session = object_session(self) if session is None else session
        else:
            raise TypeError("chython.ReactionContainer or chemindb.Reaction expected as input")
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
                   .join(Reaction, Reaction.id == grouped_subq.c.reaction_id))
        if ordered:
            request = request.order_by(grouped_subq.c.t.desc())

        return return_stmt_result_or_err(request, False, session,
                                         postprocess=Reaction.__postprocess_substructures)


    @staticmethod
    def __postprocess_substructures(result, session: Session):
        """Replaces molecule ids by Molecule objects in reaction search rows."""
        rows = list(result)
        ids = {i for _, mol_ids, _ in rows for i in mol_ids if i is not None}
        mols = {m.id: m for m in session.scalars(select(molecule.Molecule).where(molecule.Molecule.id.in_(ids)))}
        return iter([(r, [mols[i] for i in mol_ids if i is not None], t) for r, mol_ids, t in rows])


class ReactionSubstance(Base):
    """A substance taking part in a reaction, as reactant or product, with an optional atom mapping
    from the substance's atom numbers to the reaction's.
    """
    __tablename__ = "reaction_substance"
    id: Mapped[int] = mapped_column(primary_key=True)
    is_product: Mapped[bool]
    reaction_id: Mapped[int] = mapped_column(ForeignKey("reaction.id"), index=True)
    reaction: Mapped['Reaction'] = relationship(back_populates='substances')
    substance_id: Mapped[int] = mapped_column(ForeignKey("substance.id"), index=True)
    substance: Mapped['Substance'] = relationship(back_populates='reactions', cascade="save-update")
    _mapping: Mapped[list[list[int]] | None] = mapped_column(ARRAY(Integer))

    def __init__(self, subst: 'substance.Substance', is_product: bool, reaction: Reaction, *,
                 mapping: Union[Dict[int, int], List[Tuple[int, int]], None] = None):
        """:param subst: the Substance.
        :param is_product: True for a product, False for a reactant.
        :param reaction: the Reaction.
        :param mapping: atom mapping, as a dict {substance atom: reaction atom} or a list of pairs.
        :raises TypeError: for a malformed mapping.
        """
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
        """The substance structure with the reaction's atom numbers."""
        if self.mapping:
            st = self.substance.structure.copy()
            st.remap(self.mapping)
            return st
        return self.substance.structure

    @cached_property
    def mapping(self):
        """Atom mapping as a dict (empty when the numbers are the same)."""
        return dict(self._mapping) if self._mapping else {}


__all__ = ['Reaction', 'ReactionSubstance']

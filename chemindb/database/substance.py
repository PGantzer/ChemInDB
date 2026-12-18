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

"""Substances: one or several components (molecules or non-organic species) with optional molar fractions."""

from .config import Base, Config
from . import molecule
from ..utils import validate_molecule, get_canonic_signature

from collections.abc import Iterable as abcIterable
from functools import cached_property, reduce
from operator import or_
from typing import Tuple, Iterable, Dict, Optional
from chython import MoleculeContainer, smiles

from sqlalchemy.types import ARRAY, Integer, Enum
from sqlalchemy.orm import mapped_column, Mapped, relationship, Session
from sqlalchemy.sql import select
from sqlalchemy.sql.schema import ForeignKey, Column, Index
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .molecule import Molecule, NonOrganic
    from .reaction import ReactionSubstance


class Substance(Base):
    """A substance: a pure compound, a mixture or a salt, made of components (:class:`SubstanceStructure`),
    each one a stored Molecule or NonOrganic.
    """
    __tablename__ = 'substance'

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str | None]

    reactions: Mapped[list['ReactionSubstance']] = relationship(back_populates='substance', cascade='save-update')
    components: Mapped[list['SubstanceStructure']] = relationship(back_populates='substance', cascade='save-update', order_by='SubstanceStructure.id')

    def __init__(self, substance: str | MoleculeContainer | Iterable[str | MoleculeContainer | Tuple[str | MoleculeContainer, Optional[float | int]]],
                 session: Session, name: Optional[str] = None, *, config: Optional[Config] = None):
        """New substance. Known molecules and species are reused, new ones are created.
        Add it to the session and commit to store it.

        Accepted forms:

        - ``'CCO'`` or a chython.MoleculeContainer: one component;
        - ``'CCO.O'``: one component per molecule of the SMILES (``'CCO.CCO'`` gives the same molecule twice);
        - ``['CCO', 'O']``: a list of molecules (SMILES or containers);
        - ``[('CCO', 0.6), ('O', 0.4)]``: (molecule, molar fraction or None) pairs.

        :param substance: one of the forms above.
        :param session: session.
        :param name: optional name.
        :param config: Config to read the fingerprint settings from (a new one by default).
        :raises TypeError: for another input type, a malformed component or a non-numeric molar fraction.
        :raises ValueError: for an empty substance or a molar fraction outside ]0, 1].
        """
        if not isinstance(session, Session):
            raise TypeError('Expected SQLAlchemy session object, not {}'.format(type(session)))
        if isinstance(substance, (str, MoleculeContainer)):
            substance = [substance]
        if not isinstance(substance, abcIterable):
            raise TypeError("a molecule (SMILES or chython.MoleculeContainer), an iterable of molecules"
                            f" or of (molecule, molar fraction) tuples should be provided, got {type(substance).__name__}")
        pairs = []
        for item in substance:
            if isinstance(item, (str, MoleculeContainer)):
                mol, frac = item, None
            elif isinstance(item, (tuple, list)) and len(item) == 2:
                mol, frac = item
            else:
                raise TypeError("each component should be a molecule (SMILES or chython.MoleculeContainer)"
                                f" or a (molecule, molar fraction) tuple, got {item!r}")
            if isinstance(mol, str):
                mol = smiles(mol)
            if frac is None and isinstance(mol, MoleculeContainer) and mol.connected_components_count > 1:
                pairs.extend((x, None) for x in mol.split())  # ensures one component per Molecule
            else:
                pairs.append((mol, frac))
        if not pairs:
            raise ValueError('A substance needs at least one component')
        if config is None:
            config = Config()

        args_init = {'name': name} if name else {}
        components = []

        for mol, frac in pairs:
            subst = SubstanceStructure(mol, self, session, molar_fraction=frac, config=config)
            session.add(subst)
            components.append(subst)
            session.flush()
        args_init['components'] = components
        super().__init__(**args_init)


    @cached_property
    def structure(self) -> MoleculeContainer:
        """All components in one chython.MoleculeContainer."""
        return reduce(or_, (x.structure for x in self.components))


class SubstanceStructure(Base):
    """One component of a Substance: a reference to a Molecule or a NonOrganic (``component_type`` and
    ``component_id``), its molar fraction, and the atom mapping between the stored structure and the
    structure given when the substance was created.
    """
    __tablename__ = 'substance_structure'

    id: Mapped[int] = mapped_column(primary_key=True)
    molar_fraction: Mapped[float | None]
    _mapping: Mapped[Dict[int, int] | None] = mapped_column(ARRAY(Integer))
    substance_id: Mapped[int] = mapped_column(ForeignKey("substance.id"), index=True)
    substance: Mapped['Substance'] = relationship(back_populates='components')
    component_id: Mapped[int] = Column(Integer)
    component_type: Mapped[str | None] = Column(Enum("molecule", "non_organic", name='component_types', validate_strings=True))

    molecule: Mapped["Molecule | None"] = relationship('Molecule', uselist=False,
                                          primaryjoin="and_(SubstanceStructure.component_type == 'molecule', \
                                                       foreign(SubstanceStructure.component_id) == Molecule.id)",)
    non_organic: Mapped["NonOrganic | None"] = relationship('NonOrganic', uselist=False, overlaps="molecule",
                                               primaryjoin="and_(SubstanceStructure.component_type == 'non_organic', \
                                                            foreign(SubstanceStructure.component_id) == NonOrganic.id)",)

    __table_args__ = (Index("ix_substance_structure_component", "component_type", "component_id"),)


    def __init__(self, structure: MoleculeContainer, substance: Substance, session: Session, /, *,
                 molar_fraction: Optional[float | int] = None, config: Optional[Config] = None):
        """Finds the stored Molecule or NonOrganic with the same signature, or creates it.

        :param structure: chython.MoleculeContainer of a single component.
        :param substance: the Substance.
        :param session: session.
        :param molar_fraction: number in ]0, 1], or None.
        :param config: Config to read the fingerprint settings from (a new one by default).
        :raises TypeError: if structure is not a chython.MoleculeContainer or molar_fraction is not a number.
        :raises ValueError: if molar_fraction is outside ]0, 1].
        """
        if not isinstance(structure, MoleculeContainer):
            raise TypeError("a molecule (SMILES or chython.MoleculeContainer) is expected,"
                            f" got {type(structure).__name__}: {structure}")
        if molar_fraction is not None:
            if isinstance(molar_fraction, bool) or not isinstance(molar_fraction, (int, float)):
                raise TypeError(f'molar_fraction should be a number/float in ]0;1], got {molar_fraction!r}')
            molar_fraction = float(molar_fraction)
            if not 0 < molar_fraction <= 1:
                raise ValueError(f'molar_fraction should be a number/float in ]0;1], got {molar_fraction!r}')

        if config is None or not isinstance(config, Config):
            config = Config()

        sao = structure.smiles_atoms_order
        signature = get_canonic_signature(structure)

        is_organic = validate_molecule(structure)
        if is_organic:
            if ms := session.scalar(select(molecule.MoleculeStructure).where(molecule.MoleculeStructure.signature == signature)):
                component = ms.molecule
                mapping = dict(zip(ms._fast_mapping, sao))
            else:
                component = molecule.Molecule(structure, session=session, config=config)
                session.add(component)
                session.flush()
                mapping = None
        else:
            if component := session.scalar(select(molecule.NonOrganic).where(molecule.NonOrganic.signature == signature)):
                mapping = dict(zip(component._fast_mapping, sao))
            else:
                component = molecule.NonOrganic(structure)
                session.add(component)
                session.flush()
                mapping = None
        mapping = list(mapping.items()) if mapping and any(k != v for k, v in mapping.items()) else None

        super().__init__(molar_fraction=molar_fraction, _mapping=mapping, substance=substance,
                         component_id=component.id, component_type='molecule' if is_organic else 'non_organic')


    @cached_property
    def structure(self):
        """The component structure, with the atom numbers given when the substance was created."""
        if not self.molecule and not self.non_organic:
            return
        st = self.molecule.canonic_structure.structure if self.molecule else self.non_organic.structure
        if self.mapping:
            st = st.copy()
            st.remap(self.mapping)
        return st

    @cached_property
    def mapping(self):
        """Atom mapping as a dict (empty when the numbers are the same)."""
        return dict(self._mapping) if self._mapping else {}


__all__ = ['SubstanceStructure', 'Substance']

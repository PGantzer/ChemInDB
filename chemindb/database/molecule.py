# -*- coding: utf-8 -*-
#
#  Copyright 2025-2026 Philippe Gantzer <p.gantzer@icredd.hokudai.ac.jp>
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

from .config import Config, Base, return_stmt_result_or_err
from . import reaction
from .indexes import MoleculeSimilarityIndex, lsh_band_keys, check_similarity_index
from ..utils import get_canonic_signature, check_tanimoto_limit

from functools import cached_property, partial
from typing import Union, Optional, List
from chython.containers import MoleculeContainer
from chython import smiles as chython_smiles

from sqlalchemy.types import ARRAY, Integer, Float
from sqlalchemy.orm import mapped_column, Mapped, relationship, object_session, Session, joinedload
from sqlalchemy.sql.schema import ForeignKey, Index
from sqlalchemy.sql import text
from sqlalchemy.dialects.postgresql import ARRAY as PG_ARRAY
from sqlalchemy import select, func, cast, and_, or_, ColumnElement, Select, bindparam


class Molecule(Base):
    __tablename__ = 'molecule'

    id: Mapped[int] = mapped_column(primary_key=True)
    structures: Mapped[list['MoleculeStructure']] = relationship(back_populates="molecule", cascade="save-update")
    substances = relationship('SubstanceStructure',
        primaryjoin="and_(SubstanceStructure.component_type=='molecule', foreign(SubstanceStructure.component_id)==Molecule.id)",
        lazy="dynamic", viewonly=True
    )

    def __init__(self, mol: Union[MoleculeContainer, str], session: Session, *, config: Optional[Config] = None):
        if isinstance(mol, str):
            mol = chython_smiles(mol)
        if not isinstance(mol, MoleculeContainer):
            raise TypeError("chython.MoleculeContainer or SMILES is expected as input mol")
        if not isinstance(session, Session):
            raise TypeError("SQLAlchemy.Session is expected as input session")
        if config is None:
            config = Config()
        super().__init__(structures=[MoleculeStructure(mol, self, session=session, config=config)])


    @cached_property
    def canonic_structure(self) -> 'MoleculeStructure':
        se = object_session(self)
        return se.scalar(select(MoleculeStructure)
                         .where(MoleculeStructure.molecule_id == self.id)
                         .where(MoleculeStructure.is_canonic == True))


    @staticmethod
    def __role_filter(stmt, is_product: Optional[bool] = None):  # True for products, False - reactants as in DB
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            else:
                stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt


    @classmethod
    def __reactions_from_molecules(cls, request_core, ordered: bool = True, is_product: Optional[bool] = None, request_only: bool = False):
        from .substance import SubstanceStructure

        molecules_cte = request_core.cte()
        substances_cte = (select(SubstanceStructure.substance_id,
                                 molecules_cte.c.molecule_id.label("m"),
                                 molecules_cte.c.t.label("t"))
                          .join(molecules_cte, and_(SubstanceStructure.component_id == molecules_cte.c.molecule_id,
                                                    SubstanceStructure.component_type == 'molecule'))
                          .cte())
        request = (
            select(*( (reaction.ReactionSubstance.reaction_id, substances_cte.c.m, substances_cte.c.t)
                      if request_only else (reaction.Reaction, Molecule, substances_cte.c.t) ))
            .select_from(reaction.ReactionSubstance)
            .join(reaction.Reaction, reaction.Reaction.id == reaction.ReactionSubstance.reaction_id)
            .join(substances_cte, reaction.ReactionSubstance.substance_id == substances_cte.c.substance_id)
            .join(Molecule, Molecule.id == substances_cte.c.m)
        )
        request = cls.__role_filter(request, is_product).distinct()
        if ordered:
            request = request.order_by(substances_cte.c.t.desc())
        return request


#   exact search block

    @staticmethod
    def get(session: Session, mol: MoleculeContainer):
        if not isinstance(mol, MoleculeContainer):
            raise TypeError("chython.MoleculeContainer should be provided")
        ms = MoleculeStructure.get(session, signature=get_canonic_signature(mol), eager_load_mol=True)
        return ms.molecule if ms else None

    def reactions(self, is_product: Optional[bool] = None, request_only: bool = False):
        from .substance import SubstanceStructure
        stmt = (select(reaction.Reaction)
                .join(reaction.ReactionSubstance, reaction.ReactionSubstance.reaction_id == reaction.Reaction.id)
                .join(SubstanceStructure, SubstanceStructure.substance_id == reaction.ReactionSubstance.substance_id)
                .where(SubstanceStructure.component_type == 'molecule', SubstanceStructure.component_id == self.id)
                .distinct())
        stmt = self.__role_filter(stmt, is_product)

        return return_stmt_result_or_err(stmt, request_only, object_session(self), scalars=True)

    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None,
                           request_only: bool=False, session: Optional[Session] = None):
        from .substance import SubstanceStructure, Substance
        from .reaction import ReactionSubstance, Reaction

        signature = get_canonic_signature(m_structure)
        stmt = (select(Reaction)
                .join(Reaction.substances).join(ReactionSubstance.substance).join(Substance.components)
                .join(SubstanceStructure.molecule).join(Molecule.structures)
                .where(MoleculeStructure.is_canonic == True)
                .where(MoleculeStructure.signature == signature)
                .distinct())
        stmt = cls.__role_filter(stmt, is_product)

        return return_stmt_result_or_err(stmt, request_only, session, scalars=True)


# similarity search block

    @classmethod
    def __similarity_filtering(cls, fingerprint: list, config: Config) -> ColumnElement:
        # uses the settings the index was BUILT with, so searches keep working after a settings
        # change until the next update_similarity_index() rebuilds it
        built = config.lsh_index_settings
        keys = lsh_band_keys(fingerprint, built['lsh_num_permute'], config.hashranges)

        return or_(*(and_(MoleculeSimilarityIndex.band == n, MoleculeSimilarityIndex.key == k)
                     for n, k in keys))


    @classmethod
    def _similarity(cls, fingerprint: list, config: Config, tanimoto_limit: Optional[float], ordered: bool = True) -> Select:
        fp = sorted({int(x) for x in fingerprint})
        candidates = (select(func.distinct(func.unnest(MoleculeSimilarityIndex.records)).label("m"))
                      .where(cls.__similarity_filtering(fp, config)).subquery())
        shared = func.icount(MoleculeStructure.fingerprint.op('&')(bindparam('fp', fp, type_=PG_ARRAY(Integer), unique=True)))
        t = (cast(shared, Float) / (len(fp) + MoleculeStructure.fingerprint_len - shared)).label("t")
        request = (select(Molecule, MoleculeStructure, t).join(Molecule.structures)
                   .where(MoleculeStructure.id.in_(select(candidates.c.m))))
        if tanimoto_limit:
            request = request.where(t >= check_tanimoto_limit(tanimoto_limit))
        return request.order_by(t.desc()) if ordered else request


    def similars(self: Union[MoleculeContainer, "Molecule"], ordered: bool = True, request_only: bool = False,
                 tanimoto_limit: Optional[float | int] = None, session: Optional[Session] = None, config: Optional[Config] = None):
        s = object_session(self) if isinstance(self, Molecule) and (session is None or not isinstance(session, Session)) else session
        if s is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(s)
        check_similarity_index(config, s)

        if tanimoto_limit is None:
            tanimoto_limit = config.lsh_threshold
        tanimoto_limit = check_tanimoto_limit(tanimoto_limit)
        if isinstance(self, Molecule):
            fingerprint = self.canonic_structure.fingerprint
        elif isinstance(self, MoleculeContainer):
            fingerprint = self.linear_bit_set(**config.fingerprint)
        else:
            raise TypeError("Only chython.MoleculeContainer or chemindb.Molecule")
        request_pack = Molecule._similarity(fingerprint, config, tanimoto_limit=tanimoto_limit, ordered=ordered)

        return return_stmt_result_or_err(request_pack, request_only, s, False)


    def similars_in_reactions(self, ordered:bool = True, is_product: Optional[bool] = None, request_only:bool = False,
                              tanimoto_limit: Optional[float | int] = None):
        s = object_session(self)
        return self.get_similars_in_reactions(self.canonic_structure.structure, s, tanimoto_limit, ordered,
                                              is_product, request_only)

    @classmethod
    def get_similars_in_reactions(cls, structure: MoleculeContainer, session: Optional[Session], tanimoto_limit: Optional[float | int] = None,
                                  ordered:bool = True, is_product: Optional[bool] = None, request_only:bool = False, config: Optional[Config] = None):
        if not isinstance(structure, MoleculeContainer):
            raise TypeError("Only chython.MoleculeContainer can be used")
        if session is None or not isinstance(session, Session):
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(session)

        request_pack = cls.__reactions_from_molecules(
            request_core=cls.similars(structure, ordered=ordered, request_only=True, session=session, tanimoto_limit=tanimoto_limit, config=config),
            is_product=is_product, ordered=ordered, request_only=request_only)

        return return_stmt_result_or_err(request_pack, request_only, session)


# substructure search block

    @classmethod
    def _substructure_all(cls, fingerprint: list[int], prefilter: bool = True,
                          tanimoto_limit: Optional[float] = None, ordered = True):
        len_fp = len(fingerprint)
        t_expr = (len_fp / cast(MoleculeStructure.fingerprint_len, Float)).label("t")

        where_clauses = []
        if prefilter:
            where_clauses.append(MoleculeStructure.fingerprint_len.between(len_fp, int(len_fp // 0.1) + 5))
        where_clauses.append(
            MoleculeStructure.fingerprint.op("@>")(bindparam('fp_sub', sorted({int(x) for x in fingerprint}),
                                                             type_=PG_ARRAY(Integer), unique=True)))
        if tanimoto_limit:
            tanimoto_limit = check_tanimoto_limit(tanimoto_limit)
            where_clauses.append(t_expr >= tanimoto_limit)

        if not ordered:
            stmt = (select(Molecule, MoleculeStructure, t_expr)
                    .join(Molecule, MoleculeStructure.molecule_id == Molecule.id)
                    .where(and_(*where_clauses)))

        else:
            subq = (select(MoleculeStructure.id.label("structure_id"),
                           Molecule.id.label("molecule_id"),
                           t_expr)
                    .join(Molecule, MoleculeStructure.molecule_id == Molecule.id)
                    .where(and_(*where_clauses))
                    .distinct(Molecule.id)
                    .order_by(Molecule.id)
                    .subquery())
            stmt = (select(Molecule, MoleculeStructure, subq.c.t)
                    .select_from(subq
                        .join(MoleculeStructure, subq.c.structure_id == MoleculeStructure.id)
                        .join(Molecule, subq.c.molecule_id == Molecule.id))
                    .order_by(subq.c.t.desc()))

        return stmt


    @staticmethod
    def _verified_substructures(query: MoleculeContainer, result, _: Session):
        for m, ms, t in result:
            if query.is_substructure(ms.structure):
                yield m, ms, t


    def substructures(self: Union[MoleculeContainer, "Molecule"], ordered=True, request_only=False,
                      tanimoto_limit: Optional[float | int] = None, session: Optional[Session] = None, config: Optional[Config] = None):
        """
        :param ordered: Return substructures ordered by similarity (also similarity limit will be used)
        :param request_only: Option is for internal usage or debugging to see actual sql request
        :param tanimoto_limit: takes tanimoto limit from config table of DB, can be overridden, to go for
        lower similarities, that we do not recommend. This could lead to erroneous interpretation that request
        will give ALL other molecules from DB, but in fact it will give only rest of the molecules from the buckets
        of LSH algorithm. So in order to go for lower similarities reconfigure DB and re-index it
        with new similarity limit
        :return: generator like CursorHolder object
        """
        s = object_session(self) if isinstance(self, Molecule) and (session is None or not isinstance(session, Session)) else session
        if s is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(s)

        if isinstance(self, Molecule):
            fingerprint = self.canonic_structure.fingerprint
            query = self.canonic_structure.structure
        elif isinstance(self, MoleculeContainer):
            fingerprint = self.linear_bit_set(**config.fingerprint)
            query = self
        else:
            raise TypeError("Expected chython.MoleculeContainer or cheminDB.Molecule")

        if tanimoto_limit is None:
            tanimoto_limit = config.lsh_threshold
        tanimoto_limit = check_tanimoto_limit(tanimoto_limit)

        request_pack = Molecule._substructure_all(fingerprint, tanimoto_limit=tanimoto_limit, ordered=ordered)
        return return_stmt_result_or_err(request_pack, request_only, s, False,
                                         postprocess=partial(Molecule._verified_substructures, query))


    def substructures_in_reactions(self, ordered: bool = True, tanimoto_limit: Optional[float | int] = None,
                                   is_product: Optional[bool] = None, request_only: bool = False, config: Optional[Config] = None):
        session = object_session(self)
        if session is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(session)
        return self.get_substructures_in_reactions(self.canonic_structure.structure, ordered, tanimoto_limit,
                                                   is_product, request_only, session, config=config)

    @classmethod
    def get_substructures_in_reactions(cls, structure: MoleculeContainer, ordered:bool=True, tanimoto_limit: Optional[float | int] = None,
                                       is_product: Optional[bool] = None, request_only:bool=False, session: Optional[Session] = None,
                                       config: Optional[Config] = None):
        if not isinstance(structure, MoleculeContainer):
            raise TypeError("Only chython.MoleculeContainer can be used")
        if session is None or not isinstance(session, Session):
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(session)

        verified = {}
        for m, _, t in cls.substructures(structure, ordered=ordered, tanimoto_limit=tanimoto_limit, session=session, config=config):
            verified[m.id] = max(float(t), verified.get(m.id, 0.))

        request_pack = cls.__reactions_from_molecules(
            request_core=select(func.unnest(bindparam('verified_ids', list(verified), type_=PG_ARRAY(Integer), unique=True))
                                .label('molecule_id'),
                                func.unnest(bindparam('verified_t', list(verified.values()), type_=PG_ARRAY(Float), unique=True))
                                .label('t')),
            is_product=is_product, request_only=request_only, ordered=ordered)

        return return_stmt_result_or_err(request_pack, request_only, session)


class MoleculeStructure(Base):
    __tablename__ = 'molecule_structure'
    __table_args__ = (Index('uniq_canonic', 'molecule_id', unique=True,
                            postgresql_where=text('is_canonic')),
                      Index('ix_molecule_structure_fingerprint_gist', 'fingerprint',
                            postgresql_using='gist',
                            postgresql_ops={'fingerprint': 'gist__intbig_ops(siglen=256)'}),  # 256 bytes = 2048 bits
    )

    id: Mapped[int] = mapped_column(primary_key=True)
    molecule_id: Mapped[int] = mapped_column(ForeignKey("molecule.id"))
    molecule: Mapped['Molecule'] = relationship(back_populates="structures")
    signature: Mapped[str] = mapped_column(unique=True)
    smiles: Mapped[str]
    fingerprint: Mapped[list[int]] = mapped_column(ARRAY(Integer), deferred=True)
    fingerprint_len: Mapped[int] = mapped_column(index=True)
    is_canonic: Mapped[bool]
    structure_type: Mapped[str | None] #to define tautomers etc
    _structure: Mapped[bytes]
    _fast_mapping: Mapped[list[int]] = mapped_column(ARRAY(Integer))

    def __init__(self, mol: Union[bytes, MoleculeContainer], molecule: Molecule, is_canonic: bool = True, *,
                 fingerprint: Optional[List[int]] = None, signature: Optional[bytes] = None, smiles: Optional[str] = None,
                 fast_mapping: Optional[List[int]] = None, session: Optional[Session] = None, config: Optional[Config] = None):
        if isinstance(mol, bytes):  # low-level. errors not controlled
            if signature is None or fingerprint is None or smiles is None or fast_mapping is None:
                raise ValueError('for dumps signature, fingerprint, smiles and fast_mapping is required')
        elif not isinstance(mol, MoleculeContainer):
            raise TypeError('chython.MoleculeContainer container or pickle dumped chython.MoleculeContainer expected')
        else:
            if molecule is None or molecule.id is None:
                # This was done in optimistic expectation that new Molecule obj has no id before commit
                if not is_canonic:
                    # potential problem:
                    # more than one MoleculeStructure objects creation for single Molecule in same session
                    raise ValueError('first structure should be canonic')
            elif is_canonic:
                raise ValueError('only one structure should be canonic')
            elif {(n, a.atomic_number, a.isotope) for n, a in molecule.canonic_structure.structure.atoms()} != \
                    {(n, a.atomic_number, a.isotope) for n, a in mol.atoms()}:
                raise ValueError('atoms order in chython.MoleculeContainer of new structure '
                                 'not corresponds to canonic structure')
            if smiles is None or fast_mapping is None:
                fast_mapping = mol.smiles_atoms_order
                smiles = str(mol)
            if signature is None:
                signature = get_canonic_signature(mol)
            if fingerprint is None:
                if config is None:
                    config = Config()
                fingerprint = mol.linear_bit_set(**config.get('fingerprint', session))
            mol = mol.pack()
        super().__init__(_structure=mol, fingerprint=fingerprint, fingerprint_len=len(fingerprint), molecule=molecule,
                         signature=signature, is_canonic=is_canonic, smiles=smiles, _fast_mapping=fast_mapping)

    @cached_property
    def structure(self) -> MoleculeContainer:
        return MoleculeContainer.unpack(self._structure)

    @staticmethod
    def get(session: Session, signature: Optional[str] = None,
            mol: Optional[Union[str, MoleculeContainer]] = None, eager_load_mol: bool = False,):
        if ((not mol or (not isinstance(mol, str) and not isinstance(mol, MoleculeContainer)))
                and (not signature or not isinstance(signature, str))):
            raise TypeError('Signature or chython.MoleculeContainer container or SMILES string expected')
        if not signature:
            signature = get_canonic_signature(mol)
        stmt = select(MoleculeStructure).where(MoleculeStructure.signature == signature)
        return session.scalar(stmt) if not eager_load_mol else session.scalar(stmt.options(joinedload(MoleculeStructure.molecule)))


class NonOrganic(Base):
    __tablename__ = 'non_organic'

    id: Mapped[int] = mapped_column(primary_key=True)
    signature: Mapped[str] = mapped_column(unique=True)
    smiles: Mapped[str] = mapped_column(nullable=False)
    _structure: Mapped[bytes] = mapped_column(nullable=False)
    _fast_mapping: Mapped[list[int]] = mapped_column(ARRAY(Integer))
    substances = relationship('SubstanceStructure',
                              primaryjoin="and_(SubstanceStructure.component_type=='non_organic', foreign(SubstanceStructure.component_id)==NonOrganic.id)",
                              lazy="dynamic", viewonly=True
                              )

    def __init__(self, mol: Union[bytes, MoleculeContainer], /, *, signature: Optional[bytes] = None,
                 smiles: Optional[str] = None, fast_mapping: Optional[List[int]] = None):
        if isinstance(mol, bytes):
            if signature is None or smiles is None or fast_mapping is None:
                raise ValueError('for dumps signature is required')
        elif not isinstance(mol, MoleculeContainer):
            raise TypeError('chython.MoleculeContainer container or pickle dumped chython.MoleculeContainer expected')
        else:
            if smiles is None or fast_mapping is None:
                fast_mapping = mol.smiles_atoms_order
                smiles = str(mol)
            if signature is None:
                signature = get_canonic_signature(mol)
            mol = mol.pack()
        super().__init__(_structure=mol, signature=signature, smiles=smiles, _fast_mapping=fast_mapping)

    @cached_property
    def structure(self) -> MoleculeContainer:
        return MoleculeContainer.unpack(self._structure)


    @classmethod
    def get(cls, session: Session, signature: Optional[str] = None, mol: Optional[Union[str, MoleculeContainer]] = None):
        if ((not mol or (not isinstance(mol, str) and not isinstance(mol, MoleculeContainer)))
                and (not signature or not isinstance(signature, str))):
            raise TypeError('Signature or chython.MoleculeContainer container or SMILES string expected')
        if not signature:
            if isinstance(mol, str):
                mol = chython_smiles(mol)
            signature = get_canonic_signature(mol)
        return session.scalar(select(cls).where(cls.signature == signature))


    @staticmethod
    def __role_filter(stmt, is_product: Optional[bool] = None):  # True for products, False - reactants as in DB
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt

    def reactions(self, is_product: Optional[bool] = None, request_only: bool = False):
        from .substance import SubstanceStructure
        stmt = (select(reaction.Reaction)
                .join(reaction.ReactionSubstance, reaction.ReactionSubstance.reaction_id == reaction.Reaction.id)
                .join(SubstanceStructure, SubstanceStructure.substance_id == reaction.ReactionSubstance.substance_id)
                .where(SubstanceStructure.component_type == 'non_organic', SubstanceStructure.component_id == self.id)
                .distinct())
        stmt = self.__role_filter(stmt, is_product)
        return return_stmt_result_or_err(stmt, request_only, object_session(self), scalars=True)

    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None,
                           request_only: bool = False, session: Optional[Session] = None):
        from .substance import SubstanceStructure, Substance
        from .reaction import ReactionSubstance, Reaction

        signature = get_canonic_signature(m_structure)

        stmt = (select(Reaction)
                .join(Reaction.substances).join(ReactionSubstance.substance).join(Substance.components)
                .join(SubstanceStructure.non_organic)
                .where(cls.signature == signature)
                .distinct())
        stmt = cls.__role_filter(stmt, is_product)

        return return_stmt_result_or_err(stmt, request_only, session, scalars=True)


__all__ = ['Molecule', 'MoleculeStructure', 'NonOrganic']

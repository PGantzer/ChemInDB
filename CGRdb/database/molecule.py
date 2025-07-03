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

from .config import Config, Engine, Base, session
from . import reaction
from .indexes import CursorHolder, RequestPack, MoleculeSimilarityIndex

from functools import cached_property, partial
from pickle import dumps, loads
from typing import Union, Optional, List
from chython.containers import MoleculeContainer
from chython import smiles as chython_smiles
from datasketch import MinHash
import json

from sqlalchemy.types import INTEGER, CHAR, VARCHAR, DATETIME, JSON, ARRAY, Integer, Float
from sqlalchemy.orm import mapped_column, Mapped, relationship, aliased, object_session, Session
from sqlalchemy.sql.schema import ForeignKey, UniqueConstraint
from sqlalchemy.sql import literal, text, distinct
from sqlalchemy.dialects.postgresql import JSONB, array
from sqlalchemy import select, func, cast, and_, or_, literal_column, TextClause, ColumnElement

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .substance import SubstanceStructure


class Molecule(Base):
    __tablename__ = 'molecule'

    id: Mapped[int] = mapped_column(primary_key=True)
    structures: Mapped[list['MoleculeStructure']] = relationship(back_populates="molecule", cascade="save-update")
    substances: Mapped[list['SubstanceStructure']] = relationship(back_populates="molecule")

    def __init__(self, mol: Union[MoleculeContainer, str]):
        if isinstance(mol, str):
            mol = chython_smiles(mol)
        if not isinstance(mol, MoleculeContainer):
            raise ValueError("chython.MoleculeContainer should be provided")
        super().__init__(structures=[MoleculeStructure(mol, self)])

    @cached_property
    def canonic_structure(self) -> 'MoleculeStructure':
        se = object_session(self)
        return se.scalar(select(MoleculeStructure)
                         .where(MoleculeStructure.molecule_id == self.id)
                         .where(MoleculeStructure.is_canonic == True))


# request modifiers and response processors

    @staticmethod
    def __postprocess_unordered_molecules(result, *, fingerprint=None, substr=None, tanimoto_limit=None):
        mol = session.get(Molecule, result[0])
        struct = session.get(MoleculeStructure, result[1])
        fps = set(struct.fingerprint)
        tanimoto = float(len(fps.intersection(fingerprint))) / len(fps.union(fingerprint))
        # del struct.__dict__["fingerprint"]

        if substr is None:
            if tanimoto > tanimoto_limit:
                return mol, struct, tanimoto
            # else:
            #     return "stop"
        elif substr <= struct.structure and tanimoto > tanimoto_limit:
            return mol, struct, tanimoto
            # clean cache for memory keeping
            # del struct.__dict__["_structure"]
            # del struct.__dict__["structure"]


    @staticmethod
    def __postprocess_ordered_molecules(result, substr=None, tanimoto_limit=None):
        mol = session.get(Molecule, result[0])
        struct = session.get(MoleculeStructure, result[1])
        tanimoto = result[2]
        if substr is None:
            if tanimoto > tanimoto_limit:
                return mol, struct, tanimoto
            else:
                return "stop"
        elif substr <= struct.structure and tanimoto > tanimoto_limit:
            return mol, struct, tanimoto
        # clean cache for memory keeping
        # del struct.__dict__["_structure"]
        # del struct.__dict__["structure"]


    @classmethod
    def __postprocess_unordered_reaction(cls, result, *, fingerprint=None):
        if not fingerprint:
            raise ValueError("Initial molecule fingerprint is not provided")
        mol = session.get(Molecule, result[1])
        tanimoto = len(set(fingerprint).intersection(mol.canonic_structure.fingerprint)) / \
                   float(len(set(fingerprint).union(mol.canonic_structure.fingerprint)))
        return session.get(reaction.Reaction, result[0]), mol, tanimoto

    @classmethod
    def __postprocess_ordered_reaction(cls, result):
        return session.get(reaction.Reaction, result[0]), session.get(Molecule, result[1]), result[2]

    @classmethod
    def __postprocess_exact_mol(cls, result):
        return session.get(cls, result)

    @classmethod
    def __postprocess_exact_reactions(cls, result):
        return session.get(reaction.Reaction, result)

    @staticmethod
    def __role_filter(stmt, is_product: bool = None):  # True for products, False - reactants as in DB
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            if isinstance(stmt, TextClause):
                stmt = text(stmt.text + " WHERE r.is_product = " +("TRUE" if is_product else "FALSE"))
            else:
                stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt


    @classmethod
    def __reactions_from_unordered(cls, request_core, *, fingerprint=None, request_only=False, is_product:bool = None):
        from .substance import SubstanceStructure

        molecules_cte = request_core.cte()
        substances_cte = (select(SubstanceStructure.substance_id, molecules_cte.c.m.label("m"))
                          .join(molecules_cte, SubstanceStructure.molecule_id == molecules_cte.c.m)
                          .cte())
        request = (select(reaction.ReactionSubstance.reaction_id.label("reaction_id"),
                          substances_cte.c.m.label("molecule_id"))
                   .join(substances_cte, reaction.ReactionSubstance.substance_id == substances_cte.c.substance_id)
                   .distinct())
        request = cls.__role_filter(request, is_product)

        return request if request_only \
            else RequestPack(request, partial(cls.__postprocess_unordered_reaction, fingerprint=fingerprint),
                             prefetch_map=(reaction.Reaction, 0, ['structure', 'fingerprint']))


    @classmethod
    def __reactions_from_ordered(cls, request_core, request_only=False, is_product:bool = None):
        from .substance import SubstanceStructure

        molecules_cte = request_core.cte()
        substances_cte = (select(SubstanceStructure.substance_id,
                                 molecules_cte.c.m.label("m"),
                                 molecules_cte.c.t.label("t"))
                          .join(molecules_cte, SubstanceStructure.molecule_id == molecules_cte.c.m)
                          .cte())
        request = (select(reaction.ReactionSubstance.reaction_id.label("reaction_id"),
                          substances_cte.c.m.label("molecule_id"),
                          substances_cte.c.t.label("tanimoto"))
                   .join(substances_cte, reaction.ReactionSubstance.substance_id == substances_cte.c.substance_id)
                   .distinct()
                   .order_by(substances_cte.c.t.desc()))

        request = cls.__role_filter(request, is_product)
        return request if request_only \
            else RequestPack(request, cls.__postprocess_ordered_reaction, prefetch_map=(reaction.Reaction, 0, None))


#   exact search block

    @staticmethod
    def get(session: Session, mol: MoleculeContainer):
        if not isinstance(mol, MoleculeContainer):
            raise ValueError("chython.MoleculeContainer should be provided")
        return MoleculeStructure.get(session, signature=bytes(chython_smiles(str(mol)))).molecule

    def reactions(self, is_product: Optional[bool] = None, request_only=False):
        return self.get_reactions_with(self.canonic_structure.structure, is_product=is_product, request_only=request_only)

    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None, request_only=False):
        from .substance import SubstanceStructure, Substance
        from .reaction import ReactionSubstance, Reaction

        signature = bytes(chython_smiles(str(m_structure)))

        stmt = (select(Reaction.id)
                .join(Reaction.substances).join(ReactionSubstance.substance).join(Substance.components)
                .join(SubstanceStructure.molecule).join(Molecule.structures)
                .where(MoleculeStructure.is_canonic == True)
                .where(MoleculeStructure.signature == signature)
                .distinct())

        stmt = cls.__role_filter(stmt, is_product)

        rp = RequestPack(stmt, postprocess=partial(cls.__postprocess_exact_reactions), prefetch_map=(None, None, None))
        return stmt if request_only else CursorHolder(rp)


# similarity search block

    @classmethod
    def __similarity_filtering(cls, fingerprint: list, config: Config) -> ColumnElement:
        h = MinHash(num_perm=config.lsh_num_permute, hashfunc=hash)
        hashranges = json.loads(config.hashranges)
        h.update_batch(fingerprint)
        filters = []
        for n, (i, j) in enumerate(hashranges, 1):
            subhash = int.from_bytes(h.hashvalues[i:j].byteswap().data, 'big')
            key_hash = str(hash(subhash))
            filters.append(
                and_(MoleculeSimilarityIndex.band == n, MoleculeSimilarityIndex.key == key_hash)
            )

        return or_(*filters)


    @classmethod
    def _similarity_unordered(cls, fingerprint: list, config: Config, tanimoto_limit: Optional[float]) -> RequestPack:
        subq = (select(func.distinct(func.unnest(MoleculeSimilarityIndex.records)).label("m"))
                .where(cls.__similarity_filtering(fingerprint, config)).subquery())

        request = (select(MoleculeStructure.molecule_id.label("m"),
                          MoleculeStructure.id)
                   .where(MoleculeStructure.id.in_(select(subq.c.m))))

        return RequestPack(request,
                           partial(cls.__postprocess_unordered_molecules, fingerprint=fingerprint, tanimoto_limit=tanimoto_limit),
                           prefetch_map=(MoleculeStructure, 1, ['fingerprint']))


    @classmethod
    def _similarity_ordered(cls, fingerprint: list, config: Config, tanimoto_limit: Optional[float]) -> RequestPack:
        subq = (select(func.distinct(func.unnest(MoleculeSimilarityIndex.records)).label("m"))
                .where(cls.__similarity_filtering(fingerprint, config)).subquery())

        fp_array = "SELECT UNNEST(molecule_structure.fingerprint)"
        fp_pg_array = "SELECT UNNEST(ARRAY[" + ",".join(map(str, set(fingerprint))) + "])"
        similarity_expr = text(f"""
                cardinality(ARRAY( {fp_array} INTERSECT {fp_pg_array} ))::float 
                       / 
                cardinality(ARRAY( {fp_array} UNION {fp_pg_array} ))""")

        request = (select(MoleculeStructure.molecule_id.label("m"),
                          MoleculeStructure.id,
                          literal_column(similarity_expr.text).label("t"))
                   .where(MoleculeStructure.id.in_(select(subq.c.m)))
                   .order_by(literal_column("t").desc()))

        return RequestPack(request,
                           partial(cls.__postprocess_ordered_molecules, tanimoto_limit=tanimoto_limit),
                           prefetch_map=(MoleculeStructure, 1, None))


    def similars(self: Union[MoleculeContainer, "Molecule"], ordered=True, request_only=False,
                 tanimoto_limit: Optional[float] = None, session: Session = None):
        s = object_session(self) if isinstance(self, Molecule) and (session is None or not isinstance(session, Session)) else session
        if s is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        config = Config()
        config.preload(s)
        if tanimoto_limit is None:
            tanimoto_limit = config.lsh_threshold
        elif not isinstance(tanimoto_limit, float) or 1. < tanimoto_limit < 0.:
            raise f"tanimoto_limit can be float from 0 to 1, but {tanimoto_limit, type(tanimoto_limit)} was given"
        if isinstance(self, Molecule):
            cano = self.canonic_structure
            fingerprint = cano.fingerprint
        elif isinstance(self, MoleculeContainer):
            fingerprint = self.linear_bit_set(**config.fingerprint)
            self = Molecule
        else:
            raise ValueError("Only chython.MoleculeContainer or CGRdb.Molecule")
        if ordered:
            request_pack = self._similarity_ordered(fingerprint, config, tanimoto_limit=tanimoto_limit)
        else:
            request_pack = self._similarity_unordered(fingerprint, config, tanimoto_limit=tanimoto_limit)
        if request_only:
            return request_pack.request
        return CursorHolder(request_pack)


    def similars_in_reactions(self, ordered=True, is_product: Optional[bool] = None, request_only=False):
        s = object_session(self)
        return self.get_similars_in_reactions(self.canonic_structure.structure, s, ordered,
                                              self.canonic_structure.fingerprint, is_product, request_only)

    @classmethod
    def get_similars_in_reactions(cls, structure: MoleculeContainer, session: Session,
                                  ordered=True, fingerprint=None, is_product: Optional[bool] = None, request_only=False):
        if not isinstance(structure, MoleculeContainer):
            raise TypeError("Only chython.MoleculeContainer can be used")
        if session is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        config = Config()
        config.preload(session)
        request = cls.similars(structure, ordered=ordered, request_only=True, session=session)
        if ordered:
            request_pack = cls.__reactions_from_ordered(request_core=request, is_product=is_product)
        else:
            request_pack = cls.__reactions_from_unordered(
                request_core=request,
                fingerprint=structure.linear_bit_set(**config.fingerprint) if not fingerprint else fingerprint,
                is_product=is_product)
        return request_pack.request if request_only else CursorHolder(request_pack)


# substructure search block

    @classmethod
    def _substructure_ordered(cls, fingerprint: list[int], substr=None, prefilter: bool = True,
                              tanimoto_limit: Optional[float] = None) -> RequestPack:
        len_fp = len(fingerprint)

        where_clauses = []
        if prefilter:
            where_clauses.append(MoleculeStructure.fingerprint_len.between(len_fp, int(len_fp // 0.1) + 5))
        where_clauses.append(MoleculeStructure.fingerprint.op("@>")(array(fingerprint)))

        table_1 = select(MoleculeStructure.molecule_id.label("m"),
                         MoleculeStructure.fingerprint,
                         MoleculeStructure.id.label("s"),
                         MoleculeStructure.fingerprint_len,
                         (len_fp / cast(MoleculeStructure.fingerprint_len, Float)).label("t")
                        ).where(and_(*where_clauses)).cte()

        table_2 = select(table_1.c.m, table_1.c.s, table_1.c.t).distinct(table_1.c.m).cte()

        stmt = (select(table_2.c.m, table_2.c.s, table_2.c.t)
                .join(MoleculeStructure, table_2.c.s == MoleculeStructure.id)
                .order_by(table_2.c.t.desc()))

        return RequestPack(stmt,
                           partial(cls.__postprocess_ordered_molecules, substr=substr, tanimoto_limit=tanimoto_limit),
                           prefetch_map=(MoleculeStructure, 1, ['structure']))


    @classmethod
    def _substructure_unordered(cls, fingerprint: list[int], substr=None,
                                tanimoto_limit: Optional[float] = None, prefilter: bool = True,):
        len_fp = len(fingerprint)

        where_clauses = []
        if prefilter:
            where_clauses.append(MoleculeStructure.fingerprint_len.between(len_fp, int(len_fp // 0.1) + 5))
        where_clauses.append(MoleculeStructure.fingerprint.op("@>")(array(fingerprint)))

        table_1 = select(MoleculeStructure.molecule_id.label("m"),  # use FK column
                         MoleculeStructure.id.label("s")
                        ).where(and_(*where_clauses)).cte()

        stmt = (select(table_1.c.m, table_1.c.s)
                .select_from(table_1.join(MoleculeStructure, table_1.c.s == MoleculeStructure.id)))

        return RequestPack(stmt,
                           partial(cls.__postprocess_unordered_molecules, fingerprint=fingerprint,
                                   substr=substr, tanimoto_limit=tanimoto_limit),
                           prefetch_map=(MoleculeStructure, 1, ['fingerprint', 'structure']))


    def substructures(self: Union[MoleculeContainer, "Molecule"], ordered=True, request_only=False,
                     tanimoto_limit: Optional[float] = None, session: Session = None):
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
        session = object_session(self) if isinstance(self, Molecule) and (session is None or not isinstance(session, Session)) else session
        if session is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        config = Config()
        config.preload(session)
        if isinstance(self, Molecule):
            fingerprint = self.canonic_structure.fingerprint
            mol = self.canonic_structure.structure

        elif isinstance(self, MoleculeContainer):
            fingerprint = self.linear_bit_set(**config.fingerprint)
            mol = self
            self = Molecule
        else:
            raise ValueError("Only chython.MoleculeContainer or CGRdb.Molecule")

        if tanimoto_limit is None:
            tanimoto_limit = config.lsh_threshold
        elif not isinstance(tanimoto_limit, float) or 1. < tanimoto_limit < 0.:
            raise f"tanimoto_limit can be float from 0 to 1, but {tanimoto_limit, type(tanimoto_limit)} was given"
        if ordered:
            request_pack = self._substructure_ordered(fingerprint, substr=mol, tanimoto_limit=tanimoto_limit)
        else:
            request_pack = self._substructure_unordered(fingerprint, substr=mol, tanimoto_limit=tanimoto_limit)
        if request_only:
            return request_pack.request
        return CursorHolder(request_pack)

    def substructures_in_reactions(self, ordered=True, is_product: Optional[bool] = None, request_only=False):
        session = object_session(self)
        return self.get_substructures_in_reactions(self.canonic_structure.structure, ordered,
                                                   self.canonic_structure.fingerprint, is_product, request_only, session)

    @classmethod
    def get_substructures_in_reactions(cls, structure: MoleculeContainer, ordered=True, fingerprint=None,
                                       is_product: Optional[bool] = None, request_only=False, session: Session = None):
        if not isinstance(structure, MoleculeContainer):
            raise TypeError("Only chython.MoleculeContainer can be used")
        if session is None or not isinstance(session, Session):
            raise RuntimeError("Object is not bound to a session and no session provided.")
        config = Config()
        config.preload(session)
        request = cls.substructures(structure, ordered=ordered, request_only=True, session=session)
        if ordered:
            request_pack = cls.__reactions_from_ordered(request_core=request, is_product=is_product)
        else:
            request_pack = cls.__reactions_from_unordered(
                request_core=request,
                fingerprint=structure.linear_bit_set(**config.fingerprint) if not fingerprint else fingerprint,
                is_product=is_product)

        return request_pack.request if request_only else CursorHolder(request_pack)


class MoleculeStructure(Base):
    __tablename__ = 'molecule_structure'
    __table_args__ = (UniqueConstraint('is_canonic', 'molecule_id'),)

    id: Mapped[int] = mapped_column(primary_key=True)
    molecule_id: Mapped[int] = mapped_column(ForeignKey("molecule.id"))
    molecule: Mapped['Molecule'] = relationship(back_populates="structures")
    signature: Mapped[bytes] = mapped_column(unique=True)
    smiles: Mapped[str]
    fingerprint: Mapped[list[int]] = mapped_column(ARRAY(Integer))
    fingerprint_len: Mapped[int]
    is_canonic: Mapped[bool]
    structure_type: Mapped[str | None] #to define tautomers etc
    _structure: Mapped[bytes]
    _fast_mapping: Mapped[tuple[int]] = mapped_column(ARRAY(Integer))

    def __init__(self, mol: Union[bytes, MoleculeContainer], molecule: Molecule, is_canonic: bool = True, *,
                 fingerprint: Optional[List[int]] = None, signature: Optional[bytes] = None,
                 smiles: Optional[str] = None, fast_mapping: Optional[List[int]] = None, session: Session = None):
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
                signature = bytes(chython_smiles(str(mol)))
            if fingerprint is None:
                config = Config()
                fingerprint = mol.linear_bit_set(**config.get('fingerprint', session))
            mol = mol.pack()
        super().__init__(_structure=mol, fingerprint=fingerprint, fingerprint_len=len(fingerprint), molecule=molecule,
                         signature=signature, is_canonic=is_canonic, smiles=smiles, _fast_mapping=fast_mapping)

    @cached_property
    def structure(self) -> MoleculeContainer:
        return MoleculeContainer.unpack(self._structure)

    @staticmethod
    def get(session: Session, signature: bytes = None, mol: Optional[Union[str, MoleculeContainer]] = None):
        if ((not mol or (not isinstance(mol, str) and not isinstance(mol, MoleculeContainer)))
                and (not signature or not isinstance(signature, bytes))):
            raise TypeError('Signature or chython.MoleculeContainer container or SMILES string expected')
        if not signature:
            if isinstance(mol, str):
                mol = chython_smiles(mol)
            signature = bytes(mol)
        return session.scalar(select(MoleculeStructure).where(MoleculeStructure.signature == signature))

    def unload(self):
        # self._vals_.pop(MoleculeStructure._structure, None)
        # self._vals_.pop(MoleculeStructure.fingerprint, None)
        # self._vals_.pop(MoleculeStructure.smiles, None)
        # self.__dict__.pop('structure', None)
        return None


class NonOrganic(Base):
    __tablename__ = 'non_organic'

    id: Mapped[int] = mapped_column(primary_key=True)
    signature: Mapped[bytes] = mapped_column(unique=True)
    smiles: Mapped[str] = mapped_column(nullable=False)
    _structure: Mapped[bytes] = mapped_column(nullable=False)
    _fast_mapping: Mapped[tuple[int]] = mapped_column(ARRAY(Integer))
    substances: Mapped[list['SubstanceStructure']] = relationship(back_populates="non_organic")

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
                signature = bytes(chython_smiles(str(mol)))
            mol = dumps(mol)
        super().__init__(_structure=mol, signature=signature, smiles=smiles, _fast_mapping=fast_mapping)

    @cached_property
    def structure(self) -> MoleculeContainer:
        return loads(self._structure)

    @classmethod
    def __postprocess_exact_non_org(cls, result):
        return session.get(cls, result)

    @classmethod
    def __postprocess_exact_reactions(cls, result):
        return session.get(reaction.Reaction, result)

    @classmethod
    def get(cls, session: Session, signature: bytes = None, mol: Optional[Union[str, MoleculeContainer]] = None):
        if ((not mol or (not isinstance(mol, str) and not isinstance(mol, MoleculeContainer)))
                and (not signature or not isinstance(signature, bytes))):
            raise TypeError('Signature or chython.MoleculeContainer container or SMILES string expected')
        if not signature:
            if isinstance(mol, str):
                mol = chython_smiles(mol)
            signature = bytes(mol)
        return session.scalar(select(cls).where(cls.signature == signature))


    @staticmethod
    def __role_filter(stmt, is_product: bool = None):  # True for products, False - reactants as in DB
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt


    def reactions(self, is_product: Optional[bool] = None, request_only=False):
        return self.get_reactions_with(self.structure, is_product=is_product, request_only=request_only)


    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None, request_only=False):
        from .substance import SubstanceStructure, Substance
        from .reaction import ReactionSubstance, Reaction

        signature = bytes(chython_smiles(str(m_structure)))

        stmt = (select(Reaction.id)
                .join(Reaction.substances).join(ReactionSubstance.substance).join(Substance.components)
                .join(SubstanceStructure.non_organic)
                .where(cls.signature == signature)
                .distinct())
        stmt = cls.__role_filter(stmt, is_product)

        rp = RequestPack(stmt, postprocess=partial(cls.__postprocess_exact_reactions), prefetch_map=(None, None, None))
        return rp.request if request_only else CursorHolder(rp)


__all__ = ['Molecule', 'MoleculeStructure', 'NonOrganic']

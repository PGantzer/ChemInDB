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

"""Organic molecules, their structures and non-organic species, with exact, similarity and substructure searches."""

from .config import Config, Base, return_stmt_result_or_err
from . import reaction
from .indexes import MoleculeSimilarityIndex, lsh_band_keys, check_similarity_index
from ..utils import get_canonic_signature, check_tanimoto_limit, get_fingerprint, implicit_hydrogens_query

from functools import cached_property, partial
from typing import Union, Optional, List
from chython.containers import MoleculeContainer
from chython import smiles as chython_smiles

from sqlalchemy.types import ARRAY, Integer, Float
from sqlalchemy.orm import mapped_column, Mapped, relationship, object_session, Session, joinedload
from sqlalchemy.sql.schema import ForeignKey, Index
from sqlalchemy.sql import text
from sqlalchemy.dialects.postgresql import ARRAY as PG_ARRAY
from sqlalchemy.dialects.postgresql import distinct_on
from sqlalchemy import select, func, cast, and_, or_, ColumnElement, Select, bindparam


class Molecule(Base):
    """An organic molecule (neutral, only organic elements, see :func:`~chemindb.utils.validate_molecule`).

    A molecule has one canonical structure and optionally alternative structures (tautomers, other
    representations) with the same atom numbers; all of them are found by exact search.

    Search methods work both on a stored molecule (``mol.similars()``) and on a chython structure
    (``Molecule.similars(structure, session=session)``).
    """
    __tablename__ = 'molecule'

    id: Mapped[int] = mapped_column(primary_key=True)
    structures: Mapped[list['MoleculeStructure']] = relationship(back_populates="molecule", cascade="save-update")
    substances = relationship('SubstanceStructure',
        primaryjoin="and_(SubstanceStructure.component_type=='molecule', foreign(SubstanceStructure.component_id)==Molecule.id)",
        lazy="dynamic", viewonly=True
    )

    def __init__(self, mol: Union[MoleculeContainer, str], session: Session, *, config: Optional[Config] = None):
        """New molecule with its canonical structure. Add it to the session and commit to store it.

        Structures are stored as given: canonicalize them first (``mol.canonicalize()``) so that the same
        molecule always gets the same signature. The structure is not checked with
        :func:`~chemindb.utils.validate_molecule`: a form with explicit hydrogens ([H]C(Cl)(Cl)Cl) is stored
        as a Molecule of its own, beside the implicit-H one (ClC(Cl)Cl), with the same fingerprint.

        :param mol: chython.MoleculeContainer or SMILES of a single molecule.
        :param session: session.
        :param config: Config to read the fingerprint settings from (a new one by default).
        :raises TypeError: for another input type.
        :raises ValueError: if the structure has several components.
        """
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
        """The canonical :class:`MoleculeStructure` of this molecule."""
        se = object_session(self)
        return se.scalar(select(MoleculeStructure)
                         .where(MoleculeStructure.molecule_id == self.id)
                         .where(MoleculeStructure.is_canonic == True))


    @staticmethod
    def __role_filter(stmt, is_product: Optional[bool] = None):  # True for products, False - reactants as in DB
        """Restricts to products (True), reactants (False) or both (None)."""
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            else:
                stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt


    @classmethod
    def __reactions_from_molecules(cls, request_core, ordered: bool = True, is_product: Optional[bool] = None, request_only: bool = False):
        """Reactions that contain molecules of ``request_core`` (a select of ``molecule_id`` and ``t``).
        Rows are (Reaction, Molecule, t), or (reaction_id, molecule_id, t) with request_only.
        """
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
        """Exact search.

        :param session: session.
        :param mol: chython.MoleculeContainer; matches the canonical structure or an alternative one.
        :return: the stored Molecule, or None.
        :raises TypeError: if mol is not a chython.MoleculeContainer.
        """
        if not isinstance(mol, MoleculeContainer):
            raise TypeError("chython.MoleculeContainer should be provided")
        ms = MoleculeStructure.get(session, signature=get_canonic_signature(mol), eager_load_mol=True)
        return ms.molecule if ms else None

    def reactions(self, is_product: Optional[bool] = None):
        """Reactions in which this molecule takes part.

        :param is_product: True for reactions producing it, False for reactions consuming it, None for both.
        :return: iterable of Reaction.
        """
        from .substance import SubstanceStructure
        stmt = (select(reaction.Reaction)
                .join(reaction.ReactionSubstance, reaction.ReactionSubstance.reaction_id == reaction.Reaction.id)
                .join(SubstanceStructure, SubstanceStructure.substance_id == reaction.ReactionSubstance.substance_id)
                .where(SubstanceStructure.component_type == 'molecule', SubstanceStructure.component_id == self.id)
                .distinct())
        stmt = self.__role_filter(stmt, is_product)

        return return_stmt_result_or_err(stmt, False, object_session(self), scalars=True)

    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None,
                           request_only: bool = False, session: Optional[Session] = None):
        """Reactions containing a molecule given by its structure (canonical or alternative structure).

        :param m_structure: chython.MoleculeContainer.
        :param is_product: True for products only, False for reactants only, None for both.
        :param request_only: return the SQLAlchemy statement instead of executing it.
        :param session: session (not needed with request_only).
        :return: iterable of Reaction, or a Select with request_only.
        """
        from .substance import SubstanceStructure, Substance
        from .reaction import ReactionSubstance, Reaction

        signature = get_canonic_signature(m_structure)
        stmt = (select(Reaction)
                .join(Reaction.substances).join(ReactionSubstance.substance).join(Substance.components)
                .join(SubstanceStructure.molecule).join(Molecule.structures)
                .where(MoleculeStructure.signature == signature)
                .distinct())
        stmt = cls.__role_filter(stmt, is_product)

        return return_stmt_result_or_err(stmt, request_only, session, scalars=True)


# similarity search block

    @classmethod
    def __similarity_filtering(cls, fingerprint: list, config: Config) -> ColumnElement:
        """SQL condition selecting the LSH buckets of a fingerprint, with the settings the index was built with."""
        # uses the settings the index was BUILT with, so searches keep working after a settings
        # change until the next update_similarity_index() rebuilds it
        built = config.lsh_index_settings
        keys = lsh_band_keys(fingerprint, built['lsh_num_permute'], config.hashranges)

        return or_(*(and_(MoleculeSimilarityIndex.band == n, MoleculeSimilarityIndex.key == k)
                     for n, k in keys))


    @classmethod
    def _similarity(cls, fingerprint: list, config: Config, tanimoto_limit: Optional[float], ordered: bool = True) -> Select:
        """Similarity search statement: rows (Molecule, MoleculeStructure, t), one per molecule with its most
        similar structure (canonical first on ties), t >= tanimoto_limit, ordered by t descending if ordered.
        """
        fp = sorted({int(x) for x in fingerprint})
        candidates = (select(func.distinct(func.unnest(MoleculeSimilarityIndex.records)).label("m"))
                      .where(cls.__similarity_filtering(fp, config)).subquery())
        shared = func.icount(MoleculeStructure.fingerprint.op('&')(bindparam('fp', fp, type_=PG_ARRAY(Integer), unique=True)))
        t = (cast(shared, Float) / (len(fp) + MoleculeStructure.fingerprint_len - shared)).label("t")
        best = select(MoleculeStructure.id.label("structure_id"), t).where(MoleculeStructure.id.in_(select(candidates.c.m)))
        if tanimoto_limit:
            best = best.where(t >= check_tanimoto_limit(tanimoto_limit))
        best = (best.ext(distinct_on(MoleculeStructure.molecule_id))
                .order_by(MoleculeStructure.molecule_id, t.desc(), MoleculeStructure.is_canonic.desc())
                .subquery())
        request = (select(Molecule, MoleculeStructure, best.c.t)
                   .select_from(best)
                   .join(MoleculeStructure, MoleculeStructure.id == best.c.structure_id)
                   .join(Molecule, Molecule.id == MoleculeStructure.molecule_id))
        return request.order_by(best.c.t.desc()) if ordered else request


    def similars(self: Union[MoleculeContainer, "Molecule"], ordered: bool = True, request_only: bool = False,
                 tanimoto_limit: Optional[float | int] = None, session: Optional[Session] = None, config: Optional[Config] = None):
        """Molecules similar to a query (Tanimoto similarity of fingerprints).

        Candidates come from the LSH similarity index, so the search is fast but approximate: some similar
        molecules can be missed, mostly close to the limit. Scores are exact Tanimoto values.
        Fingerprints leave out hydrogens and isotopes: CHCl3, [H]C(Cl)(Cl)Cl and CDCl3 have t = 1.

        Call as ``mol.similars()`` on a stored Molecule, or ``Molecule.similars(structure, session=session)``.

        :param ordered: sort by similarity, most similar first.
        :param request_only: return the SQLAlchemy statement instead of executing it.
        :param tanimoto_limit: minimal similarity in ]0, 1]; ``lsh_threshold`` from the settings by default.
            Limits far below ``lsh_threshold`` find few molecules: the index is built for that threshold.
        :param session: session (not needed for a stored Molecule).
        :param config: Config to read settings from (a new one by default).
        :return: rows (Molecule, MoleculeStructure, t), one per molecule, with its most similar structure.
        :raises RuntimeError: if the similarity index was never built, or no session is available.
        :raises TypeError: if the query is not a Molecule or chython.MoleculeContainer.
        :raises ValueError: for an invalid tanimoto_limit.
        :warns UserWarning: if some structures are not indexed yet, or the settings changed since the last build.
        """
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
            fingerprint = get_fingerprint(self, config.fingerprint)
        else:
            raise TypeError("Only chython.MoleculeContainer or chemindb.Molecule")
        request_pack = Molecule._similarity(fingerprint, config, tanimoto_limit=tanimoto_limit, ordered=ordered)

        return return_stmt_result_or_err(request_pack, request_only, s, False)


    def similars_in_reactions(self, ordered:bool = True, is_product: Optional[bool] = None, tanimoto_limit: Optional[float | int] = None):
        """Reactions containing molecules similar to this one; see :meth:`get_similars_in_reactions`."""
        return self.get_similars_in_reactions(self.canonic_structure.structure, object_session(self), tanimoto_limit, ordered, is_product, False)

    @classmethod
    def get_similars_in_reactions(cls, structure: MoleculeContainer, session: Optional[Session], tanimoto_limit: Optional[float | int] = None,
                                  ordered: bool = True, is_product: Optional[bool] = None, request_only: bool = False, config: Optional[Config] = None):
        """Reactions containing molecules similar to a query structure.

        :param structure: chython.MoleculeContainer.
        :param session: session.
        :param tanimoto_limit: minimal similarity of the molecules; ``lsh_threshold`` by default.
        :param ordered: sort by similarity, most similar first.
        :param is_product: True for products only, False for reactants only, None for both.
        :param request_only: return the SQLAlchemy statement instead of executing it.
        :param config: Config to read settings from (a new one by default).
        :return: rows (Reaction, Molecule, t), one per reaction and matching molecule;
            with request_only, a Select of (reaction_id, molecule_id, t).
        """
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
    def _substructure_all(cls, fingerprint: list[int], prefilter: bool = True, tanimoto_limit: Optional[float] = None, ordered = True):
        """Substructure screening statement: structures whose fingerprint contains the query fingerprint.
        Rows are (Molecule, MoleculeStructure, t) with t = query fingerprint size / structure fingerprint size
        (equal to the Tanimoto similarity, since one fingerprint contains the other). Not verified:
        see :meth:`_verified_substructures`.

        :param prefilter: only structures whose fingerprint is at most about 10 times larger than the query's.
        """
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

        stmt = (select(Molecule, MoleculeStructure, t_expr)
                .join(Molecule, MoleculeStructure.molecule_id == Molecule.id)
                .where(and_(*where_clauses)))

        # ordered: the most similar one, canonical first
        return stmt.order_by(t_expr.desc(), MoleculeStructure.is_canonic.desc()) if ordered else stmt


    @staticmethod
    def _verified_substructures(query: MoleculeContainer, result, _: Session):
        """Keeps the true substructure matches (graph check), one row per molecule."""
        seen = set()
        for m, ms, t in result:
            if m.id not in seen and query.is_substructure(ms.structure):
                seen.add(m.id)
                yield m, ms, t


    def substructures(self: Union[MoleculeContainer, "Molecule"], ordered: bool = True, tanimoto_limit: Optional[float | int] = None,
                      session: Optional[Session] = None, config: Optional[Config] = None):
        """Molecules containing the query as a substructure.

        Candidates are screened with fingerprints, then each one is checked by graph matching, so every
        result is a real match. Each molecule is returned once.
        Isotopes: an unlabeled query also finds the labeled molecules (ClC(Cl)Cl finds CDCl3), a labeled
        query finds only labeled ones (CDCl3 does not find CHCl3). Plain explicit hydrogens of a query are
        made implicit ([H]C(Cl)(Cl)Cl searches as ClC(Cl)Cl).

        Call as ``mol.substructures()`` on a stored Molecule, or ``Molecule.substructures(query, session=session)``.

        :param ordered: sort by t, largest first (molecules closest in size to the query first).
        :param tanimoto_limit: minimal t in ]0, 1], where t = query fingerprint size / molecule fingerprint size;
            ``lsh_threshold`` from the settings by default, which only finds molecules close in size to the query.
            Use a low value (e.g. 0.1) to find the query in larger molecules.
        :param session: session (not needed for a stored Molecule).
        :param config: Config to read settings from (a new one by default).
        :return: iterator of (Molecule, MoleculeStructure, t).
        :raises RuntimeError: if no session is available.
        :raises TypeError: if the query is not a Molecule or chython.MoleculeContainer.
        :raises ValueError: for an invalid tanimoto_limit.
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
            query = implicit_hydrogens_query(self)
            fingerprint = get_fingerprint(query, config.fingerprint)
        else:
            raise TypeError("Expected chython.MoleculeContainer or cheminDB.Molecule")

        if tanimoto_limit is None:
            tanimoto_limit = config.lsh_threshold
        tanimoto_limit = check_tanimoto_limit(tanimoto_limit)

        request_pack = Molecule._substructure_all(fingerprint, tanimoto_limit=tanimoto_limit, ordered=ordered)
        return return_stmt_result_or_err(request_pack, False, s, False,
                                         postprocess=partial(Molecule._verified_substructures, query))


    def substructures_in_reactions(self, ordered: bool = True, tanimoto_limit: Optional[float | int] = None,
                                   is_product: Optional[bool] = None, config: Optional[Config] = None):
        """Reactions containing molecules that contain this one as a substructure;
        see :meth:`get_substructures_in_reactions`.
        """
        session = object_session(self)
        if session is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        if config is None:
            config = Config()
            config.preload(session)
        return self.get_substructures_in_reactions(self.canonic_structure.structure, ordered, tanimoto_limit,
                                                   is_product, False, session, config=config)

    @classmethod
    def get_substructures_in_reactions(cls, structure: MoleculeContainer, ordered: bool = True, tanimoto_limit: Optional[float | int] = None,
                                       is_product: Optional[bool] = None, request_only: bool = False, session: Optional[Session] = None,
                                       config: Optional[Config] = None):
        """Reactions containing molecules that contain the query as a substructure (verified matches only).

        :param structure: chython.MoleculeContainer.
        :param ordered: sort by t, largest first.
        :param tanimoto_limit: minimal t, see :meth:`substructures`; ``lsh_threshold`` by default.
        :param is_product: True for products only, False for reactants only, None for both.
        :param request_only: return the SQLAlchemy statement instead of executing it (the substructure
            search itself still runs, to collect the verified molecules).
        :param session: session.
        :param config: Config to read settings from (a new one by default).
        :return: rows (Reaction, Molecule, t); with request_only, a Select of (reaction_id, molecule_id, t).
        """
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
    """One structure of a :class:`Molecule`: the canonical one, or an alternative one (tautomer, other
    representation) with the same atom numbers.

    Stores the packed chython structure, its SMILES, signature (exact search) and fingerprint
    (similarity and substructure search). New structures are queued for the similarity index.
    """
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
        """:param mol: chython.MoleculeContainer of a single molecule, or a packed structure (then signature,
            fingerprint, smiles and fast_mapping are required and not checked).
        :param molecule: the Molecule this structure belongs to.
        :param is_canonic: True for the first structure of a new molecule, False for alternative structures.
        :param fingerprint: precomputed fingerprint (computed by default).
        :param signature: precomputed signature (computed by default).
        :param smiles: precomputed SMILES (computed by default).
        :param fast_mapping: atom order of the SMILES (computed by default).
        :param session: session used to read the fingerprint settings.
        :param config: Config to read the fingerprint settings from (a new one by default).
        :raises ValueError: if the structure has several components, if a new molecule's first structure is
            not canonical, if a second canonical structure is added, or if an alternative structure does not
            have the same atom numbers, elements and isotopes as the canonical one.
        """
        if isinstance(mol, bytes):  # low-level. errors not controlled
            if signature is None or fingerprint is None or smiles is None or fast_mapping is None:
                raise ValueError('for dumps signature, fingerprint, smiles and fast_mapping is required')
        elif not isinstance(mol, MoleculeContainer):
            raise TypeError('chython.MoleculeContainer container or pickle dumped chython.MoleculeContainer expected')
        else:
            if mol.connected_components_count > 1:
                raise ValueError(f'one single molecule expected, got {mol.connected_components_count} components ({mol}). '
                                 'For mixtures and salts, use Substance with one component per molecule')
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
                fingerprint = get_fingerprint(mol, config.get('fingerprint', session))
            mol = mol.pack()
        super().__init__(_structure=mol, fingerprint=fingerprint, fingerprint_len=len(fingerprint), molecule=molecule,
                         signature=signature, is_canonic=is_canonic, smiles=smiles, _fast_mapping=fast_mapping)

    @cached_property
    def structure(self) -> MoleculeContainer:
        """The chython.MoleculeContainer of this structure."""
        return MoleculeContainer.unpack(self._structure)

    @staticmethod
    def get(session: Session, signature: Optional[str] = None,
            mol: Optional[Union[str, MoleculeContainer]] = None, eager_load_mol: bool = False,):
        """Exact search of a structure.

        :param session: session.
        :param signature: signature (see :func:`~chemindb.utils.get_canonic_signature`), or
        :param mol: chython.MoleculeContainer or SMILES.
        :param eager_load_mol: also load its Molecule in the same query.
        :return: the MoleculeStructure, or None.
        :raises TypeError: if neither a signature nor a molecule is given.
        """
        if ((not mol or (not isinstance(mol, str) and not isinstance(mol, MoleculeContainer)))
                and (not signature or not isinstance(signature, str))):
            raise TypeError('Signature or chython.MoleculeContainer container or SMILES string expected')
        if not signature:
            signature = get_canonic_signature(mol)
        stmt = select(MoleculeStructure).where(MoleculeStructure.signature == signature)
        return session.scalar(stmt) if not eager_load_mol else session.scalar(stmt.options(joinedload(MoleculeStructure.molecule)))


class NonOrganic(Base):
    """A species that is not an organic molecule in the sense of :func:`~chemindb.utils.validate_molecule`:
    ions, charged species, metals and other elements, and structures given to a Substance with plain explicit
    hydrogens that were not canonicalized ([H]C(Cl)(Cl)Cl; ``canonicalize()`` makes them implicit). Stored and
    found by exact search only (no fingerprint, no similarity or substructure search).
    """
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
        """:param mol: chython.MoleculeContainer, or a packed structure (then signature, smiles and fast_mapping
            are required).
        :param signature: precomputed signature (computed by default).
        :param smiles: precomputed SMILES (computed by default).
        :param fast_mapping: atom order of the SMILES (computed by default).
        """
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
        """The chython.MoleculeContainer of this species."""
        return MoleculeContainer.unpack(self._structure)


    @classmethod
    def get(cls, session: Session, signature: Optional[str] = None, mol: Optional[Union[str, MoleculeContainer]] = None):
        """Exact search.

        :param session: session.
        :param signature: signature (see :func:`~chemindb.utils.get_canonic_signature`), or
        :param mol: chython.MoleculeContainer or SMILES.
        :return: the stored NonOrganic, or None.
        :raises TypeError: if neither a signature nor a molecule is given.
        """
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
        """Restricts to products (True), reactants (False) or both (None)."""
        if is_product is not None:
            if not isinstance(is_product, bool):
                raise ValueError("is_product should be boolean (True for product, False for reactant) or None")
            stmt = stmt.where(reaction.ReactionSubstance.is_product == is_product)
        return stmt

    def reactions(self, is_product: Optional[bool] = None):
        """Reactions in which this species takes part.

        :param is_product: True for reactions producing it, False for reactions consuming it, None for both.
        :return: iterable of Reaction.
        """
        from .substance import SubstanceStructure
        stmt = (select(reaction.Reaction)
                .join(reaction.ReactionSubstance, reaction.ReactionSubstance.reaction_id == reaction.Reaction.id)
                .join(SubstanceStructure, SubstanceStructure.substance_id == reaction.ReactionSubstance.substance_id)
                .where(SubstanceStructure.component_type == 'non_organic', SubstanceStructure.component_id == self.id)
                .distinct())
        stmt = self.__role_filter(stmt, is_product)
        return return_stmt_result_or_err(stmt, False, object_session(self), scalars=True)

    @classmethod
    def get_reactions_with(cls, m_structure: MoleculeContainer, is_product: Optional[bool] = None,
                           request_only: bool = False, session: Optional[Session] = None):
        """Reactions containing a species given by its structure.

        :param m_structure: chython.MoleculeContainer.
        :param is_product: True for products only, False for reactants only, None for both.
        :param request_only: return the SQLAlchemy statement instead of executing it.
        :param session: session (not needed with request_only).
        :return: iterable of Reaction, or a Select with request_only.
        """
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

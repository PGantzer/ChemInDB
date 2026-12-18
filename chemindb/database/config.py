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

"""Declarative base, configuration table and settings management (:func:`set_config`)."""

from sqlalchemy.orm import object_session, mapped_column, registry, DeclarativeBase, Mapped, Session
from sqlalchemy.types import JSON
from sqlalchemy.sql import select

from typing import Optional, Any
from chython import MoleculeContainer, smiles

from ..utils import check_tanimoto_limit

## HINT: session and Engine are not available here anymore, please define them in your own script
## For instance:
# from sqlalchemy import create_engine
# from sqlalchemy.orm import scoped_session, sessionmaker
# Engine = create_engine("postgresql+psycopg://postgres:test@localhost:5432/postgres", echo=False)
# session = scoped_session(sessionmaker(autoflush=False, bind=Engine))

mapper_registry = registry()

_MISSING = object()

class Base(DeclarativeBase):
    """Declarative base of all ChemInDB tables."""
    __abstract__ = True
    registry = mapper_registry
    metadata = mapper_registry.metadata

    __init__ = mapper_registry.constructor


class Config(Base):
    """Key/value settings stored in the ``config`` table.

    Keys written by the migrations and by the library:

    - ``fingerprint``: keyword arguments of chython's ``linear_bit_set`` used for every structure
      (computed without hydrogens and isotopes, see :func:`~chemindb.utils.get_fingerprint`).
    - ``lsh_num_permute``: number of MinHash permutations of the similarity index.
    - ``lsh_threshold``: Tanimoto threshold the similarity index is built for, also the default limit of searches.
    - ``lsh_index_settings`` and ``hashranges``: written by the index build, describe the current index.

    Change the first three with :func:`set_config`, not by editing the table.

    A ``Config()`` instance reads values on demand and caches them: ``config.get('lsh_threshold', session)``,
    or ``config.lsh_threshold`` once bound to a session with :meth:`preload`. The cache is never refreshed,
    so create a new instance after a settings change.
    """
    __tablename__ = 'config'
    key: Mapped[str] = mapped_column(primary_key=True, nullable=False)
    value: Mapped[Any] = mapped_column(JSON, nullable=False)

    def __init__(self, *args, **kwargs):
        super().__init__(**kwargs)

    def _session(self, session):
        s = session if isinstance(session, Session) else (
            self.__dict__.get('_bound_session') or object_session(self))
        if s is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        return s

    def get(self, key, session: Optional[Session] = None, default=_MISSING):
        """Value of a setting, read from the database on first access and then cached in this instance.

        :param key: setting name.
        :param session: session used for the first read; optional if the instance is bound with :meth:`preload`.
        :param default: returned when the key does not exist; without it a missing key raises KeyError.
        :raises KeyError: if the key does not exist and no default is given.
        :raises RuntimeError: if no session is given and the instance is not bound to one.
        """
        cache = self.__dict__.setdefault('_cache', {})  # also works for rows loaded from DB
        if key in cache:
            return cache[key]
        result = self._session(session).scalar(select(Config).where(Config.key == key))
        if result is None:
            if default is _MISSING:
                raise KeyError(f"Config key '{key}' not found in DB")
            return default
        cache[key] = result.value
        return result.value

    def preload(self, session: Optional[Session] = None) -> None:
        """Reads all settings at once into the cache and binds this instance to the session, so that settings
        can then be read as attributes (``config.lsh_threshold``).

        :param session: session to read from; optional if the instance is already bound.
        """
        s = self._session(session)
        self.__dict__['_bound_session'] = s
        cache = self.__dict__.setdefault('_cache', {})
        for r in s.scalars(select(Config)):
            cache[r.key] = r.value

    def __getattr__(self, key):
        """Attribute access to settings: ``config.key`` is ``config.get('key')``."""
        if key.startswith('_'):  # dunders, _repr_html_, _sa_*, ...
            raise AttributeError(key)
        try:
            return self.get(key)
        except KeyError as e:
            raise AttributeError(key) from e


def return_stmt_result_or_err(stmt, request_only:bool = False, session: Optional[Session] = None,
                              scalars: bool = False, postprocess = None):
    """Common ending of the search methods: return the statement itself or execute it.

    :param stmt: SQLAlchemy statement.
    :param request_only: if True, return ``stmt`` without executing it.
    :param session: session used to execute the statement.
    :param scalars: return ``session.scalars(stmt)`` (first column only) instead of ``session.execute(stmt)``.
    :param postprocess: optional function ``f(result, session)`` applied to the result.
    :raises RuntimeError: if the statement must be executed and no session is given.
    """
    if request_only:
        return stmt
    elif isinstance(session, Session):
        if not postprocess:
            return session.scalars(stmt) if scalars else session.execute(stmt)
        else:
            return postprocess(session.scalars(stmt) if scalars else session.execute(stmt), session)
    else:
        raise RuntimeError("Object is not bound to a session and no session provided.")


def set_config(session: Session, **values) -> None:
    """Changes search settings, then recomputes what depends on them, in one transaction.

    Changing ``fingerprint`` recomputes the fingerprints of all stored structures. Any change rebuilds
    the similarity index. Values equal to the stored ones are ignored. Everything is committed at the end;
    on any error (including KeyboardInterrupt) the session is rolled back and nothing is changed.
    Can take minutes on a large database.

    Example: ``set_config(session, lsh_threshold=0.8)``

    :param session: session; any pending work in it is committed (or rolled back) together with the change.
    :param fingerprint: dict of keyword arguments for chython's ``linear_bit_set``
        (``min_radius``, ``max_radius``, ``length``, ``number_active_bits``, ``number_bit_pairs``).
    :param lsh_num_permute: integer >= 2, number of MinHash permutations.
    :param lsh_threshold: number in ]0, 1], threshold of the similarity index and default search limit.
    :raises KeyError: for an unknown setting name.
    :raises ValueError: for an invalid value.
    """
    from .molecule import MoleculeStructure
    from .indexes import recompute_fingerprints, molecule_similarity_idx_create
    params_names = {"fingerprint", "lsh_num_permute", "lsh_threshold"}
    recompute = False

    if unknown := set(values) - params_names:
        raise KeyError(f"Unknown setting(s): {', '.join(sorted(unknown))}")
    if 'lsh_threshold' in values:
        values['lsh_threshold'] = check_tanimoto_limit(values['lsh_threshold'])
    if 'lsh_num_permute' in values:
        n = values['lsh_num_permute']
        if isinstance(n, bool) or not isinstance(n, int) or n < 2:
            raise ValueError(f"lsh_num_permute must be an integer >= 2, got {n!r}")

    if 'fingerprint' in values:
        try:
            MoleculeContainer.linear_bit_set(smiles('CCO'), **values['fingerprint'])
        except Exception as e:
            raise ValueError(f"invalid fingerprint settings: {e}")
        if values['fingerprint'] == session.scalar(select(Config.value).where(Config.key == 'fingerprint')):
            del values['fingerprint']  # unchanged: nothing to save or recompute
        elif session.scalar(select(MoleculeStructure.id).limit(1)):
            recompute = True
    try:
        for key, value in values.items():
            session.merge(Config(key=key, value=value))
        session.flush()

        if recompute:
            print("Fingerprint settings changed, recomputing fingerprints...")
            n = recompute_fingerprints(session, commit=False)
            print(f"... {n} fingerprints recomputed.")

        if values:
            print("Rebuilding the similarity index...")
            molecule_similarity_idx_create(session, commit=False)
        session.commit()

    except BaseException:
        session.rollback()
        raise

    print("Settings saved and similarity index rebuilt." if values else "Settings unchanged, nothing to do.")


__all__ = ['Config', 'Base', 'return_stmt_result_or_err', 'set_config']

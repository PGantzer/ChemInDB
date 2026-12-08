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
    __abstract__ = True
    registry = mapper_registry
    metadata = mapper_registry.metadata

    __init__ = mapper_registry.constructor


class Config(Base):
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
        s = self._session(session)
        self.__dict__['_bound_session'] = s
        cache = self.__dict__.setdefault('_cache', {})
        for r in s.scalars(select(Config)):
            cache[r.key] = r.value

    def __getattr__(self, key):
        if key.startswith('_'):  # dunders, _repr_html_, _sa_*, ...
            raise AttributeError(key)
        try:
            return self.get(key)
        except KeyError as e:
            raise AttributeError(key) from e


def return_stmt_result_or_err(stmt, request_only:bool = False, session: Optional[Session] = None,
                              scalars: bool = False, postprocess = None):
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

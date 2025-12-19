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

from sqlalchemy.orm import object_session, mapped_column, registry, DeclarativeBase, Mapped, Session
from sqlalchemy.types import JSON
from sqlalchemy.sql import select

## HINT: session and Engine are not available here anymore, please define them in your own script
## For instance:
# from sqlalchemy import create_engine
# from sqlalchemy.orm import scoped_session, sessionmaker
# Engine = create_engine("postgresql+psycopg2://postgres:test@localhost:5454/postgres", echo=False)
# session = scoped_session(sessionmaker(autocommit=False, autoflush=False,
#                                       bind=Engine, info={"in_transaction": False}))

mapper_registry = registry()

config = {}

class Base(DeclarativeBase):
    __abstract__ = True
    registry = mapper_registry
    metadata = mapper_registry.metadata

    __init__ = mapper_registry.constructor


class Config(Base):
    __tablename__ = 'config'
    key: Mapped[str] = mapped_column(primary_key=True, nullable=False)
    value: Mapped[any] = mapped_column(JSON, nullable=False)

    def __init__(self, *args, **kwargs):
        super().__init__(**kwargs)
        self._cache = {}

    def get(self, key, session: Session = None):
        if key in ('__path__','_sa_instance_state', '_cache'):
            raise AttributeError
        elif key in self._cache:
            return self._cache[key]
        else:
            s = object_session(self) if session is None or not isinstance(session, Session) \
                else session
            if s is None:
                raise RuntimeError("Object is not bound to a session and no session provided.")
            result = s.scalar(select(Config).where(Config.key == key))
            self._cache[key] = result.value
            return result.value

    def preload(self, session: Session = None) -> None:
        s = object_session(self) if session is None or not isinstance(session, Session) \
            else session
        if s is None:
            raise RuntimeError("Object is not bound to a session and no session provided.")
        results = s.scalars(select(Config))
        for r in results:
            self._cache[r.key] = r.value

    def __getattr__(self, key):
        return self.get(key)

def return_stmt_result_or_err(stmt, request_only:bool = False, session: Session = None,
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


__all__ = ['Config', 'Base', 'return_stmt_result_or_err']

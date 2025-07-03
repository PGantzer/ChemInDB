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
import json
from types import MethodType
from typing import Iterator, Any
from datasketch import MinHash
from datasketch.lsh import _optimal_param
from tqdm import tqdm

from .config import Config, Base, session
from ..utils import MinHashLSH
from uuid import uuid4
from collections import namedtuple

from sqlalchemy.types import BigInteger, ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, selectinload, Session
from sqlalchemy.sql.schema import PrimaryKeyConstraint
from sqlalchemy import select, text, delete
from sqlalchemy.inspection import inspect

RequestPack = namedtuple('RequestPack', ['request', 'postprocess', 'prefetch_map'])


class MoleculeSimilarityIndex(Base):
    __tablename__ = "molecule_similarity_index"
    __table_args__ = (PrimaryKeyConstraint("band", "key"),)

    band: Mapped[int]
    key: Mapped[int] = mapped_column(BigInteger)
    records: Mapped[list[int]] = mapped_column(ARRAY(Integer), nullable=False)


def fingerprint_idx_create(session: Session):
    print("creation of index for fingerprints")
    session.execute(text("DROP INDEX if exists idx_molecule_structure;"))
    session.commit()
    session.execute(text("CREATE INDEX idx_molecule_structure ON molecule_structure USING GIN(fingerprint);"))
    session.commit()

    print("creation of index for fingerprint length")
    session.execute(text("DROP INDEX if exists idx_fingerprint_len;"))
    session.commit()
    session.execute(text("CREATE INDEX idx_fingerprint_len ON molecule_structure(fingerprint_len);"))
    session.commit()


def molecule_similarity_idx_create(session: Session):
    from .molecule import MoleculeStructure
    config = Config()
    config.preload(session)
    num_permute = config.lsh_num_permute or 64
    threshold = config.lsh_threshold or 0.7
    lsh = MinHashLSH(threshold=threshold, num_perm=num_permute, hashfunc=hash)
    b, r = _optimal_param(threshold, num_permute, 0.5, 0.5)
    hashranges = [(i * r, (i + 1) * r) for i in range(b)]

    session.execute(delete(MoleculeSimilarityIndex))
    session.execute(delete(Config).where(Config.key == 'hashranges'))
    session.commit()
    session.add(Config(key='hashranges', value=json.dumps(hashranges)))
    session.commit()

    print("Creating LSH index...")
    stmt = select(MoleculeStructure.id, MoleculeStructure.fingerprint)
    for idx, fingerprint in tqdm(session.execute(stmt)):
        h = MinHash(num_perm=num_permute, hashfunc=hash)
        h.update_batch(fingerprint)
        lsh.insert(idx, h, check_duplication=False)

    print("Uploading LSH tables into DB")
    for n, ht in tqdm(enumerate(lsh.hashtables, 1)):
        for key, value in ht._dict.items():
            session.add(MoleculeSimilarityIndex(band=n, key=key, records=list(value)))
        session.commit()


class CursorHolder:
    __slots__ = ('function', 'session', 'buffer', 'prefetch_class', 'prefetch_position', 'prefetch_fields')

    def __init__(self, request_pack):
        self.session = session()
        self.function = request_pack.postprocess
        self.prefetch_class, self.prefetch_position, self.prefetch_fields = request_pack.prefetch_map
        self.buffer = self.loader(request_pack.request)


    def loader(self, request) -> Iterator[Any]:
        result = self.session.execute(request.execution_options(yield_per=10))
        c = 10
        while True:
            if res := result.fetchmany(c):
                if self.prefetch_fields:
                    ids_to_prefetch = [row[self.prefetch_position] for row in res]
                    self.session.execute(
                        select(self.prefetch_class)
                        .where(self.prefetch_class.id.in_(ids_to_prefetch))
                        .options(*[
                            selectinload(getattr(self.prefetch_class, f))
                            for f in self.prefetch_fields
                            if f in inspect(self.prefetch_class).relationships
                        ])
                    )
                yield from res
                if c < 1000:
                    c *= 10
            else:
                return

    def __iter__(self):
        return self

    def __next__(self):
        while True:
            if result := self.function(next(self.buffer)):
                if result == "stop":
                    raise StopIteration("Similarity limit reached")
                return result

    #def __del__(self):
    #    if not self.cursor.closed:
    #        self.cursor.close()

# def unbind(self):
#     self.provider = self.schema = None

# db.create_sim_index = MethodType(molecule_similarity_idx_create, db)
# db.create_fing_index = MethodType(fingerprint_idx_create, db)
# db.unbind = MethodType(unbind, db)


__all__ = ['MoleculeSimilarityIndex', 'molecule_similarity_idx_create', 'fingerprint_idx_create',
           'RequestPack', 'CursorHolder']

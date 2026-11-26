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
import json
from datasketch import MinHash
from datasketch.lsh import _optimal_param
from tqdm import tqdm

from .config import Config, Base
from ..utils import MinHashLSH

from sqlalchemy.types import BigInteger, ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, Session
from sqlalchemy.sql.schema import PrimaryKeyConstraint
from sqlalchemy import select, delete


class MoleculeSimilarityIndex(Base):
    __tablename__ = "molecule_similarity_index"
    __table_args__ = (PrimaryKeyConstraint("band", "key"),)

    band: Mapped[int]
    key: Mapped[int] = mapped_column(BigInteger)
    records: Mapped[list[int]] = mapped_column(ARRAY(Integer), nullable=False)


def fingerprint_idx_create(session: Session):
    # Deprecated - indexes are updated automatically now.
    # future suggestion:
    # with engine.connect().execution_options(isolation_level="AUTOCOMMIT") as conn:
    #               conn.execute(text("VACUUM ANALYZE molecule_structure"))
    return True


def molecule_similarity_idx_create(session: Session):
    from .molecule import MoleculeStructure
    config = Config()
    config.preload(session)
    num_permute = config.get('lsh_num_permute', session, default=64)
    threshold = config.get('lsh_threshold', session, default=0.7)
    lsh = MinHashLSH(threshold=threshold, num_perm=num_permute, hashfunc=hash)
    b, r = _optimal_param(threshold, num_permute, 0.5, 0.5)
    hashranges = [(i * r, (i + 1) * r) for i in range(b)]

    session.execute(delete(MoleculeSimilarityIndex))
    session.execute(delete(Config).where(Config.key == 'hashranges'))
    session.commit()
    session.add(Config(key='hashranges', value=json.dumps(hashranges)))
    session.commit()

    print("Creating LSH index...")
    stmt = select(MoleculeStructure.id, MoleculeStructure.fingerprint).execution_options(yield_per=1000)
    for idx, fingerprint in tqdm(session.execute(stmt)):
        h = MinHash(num_perm=num_permute, hashfunc=hash)
        h.update_batch(fingerprint)
        lsh.insert(idx, h, check_duplication=False)

    print("Uploading LSH tables into DB")
    for n, ht in tqdm(enumerate(lsh.hashtables, 1)):
        for key, value in ht._dict.items():
            session.add(MoleculeSimilarityIndex(band=n, key=key, records=list(value)))
        session.commit()

__all__ = ['MoleculeSimilarityIndex', 'molecule_similarity_idx_create', 'fingerprint_idx_create',]

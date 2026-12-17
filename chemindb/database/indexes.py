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
"""Similarity index (MinHash LSH stored in the database) and its maintenance.

After adding molecules, call :func:`update_similarity_index` so that they can be found by similarity search.
"""

import warnings
from datasketch import MinHash
from datasketch.lsh import _optimal_param
from tqdm import tqdm
from chython import MoleculeContainer

from .config import Config, Base
from ..utils import MinHashLSH, get_fingerprint

from sqlalchemy.types import BigInteger, ARRAY, Integer
from sqlalchemy.orm import mapped_column, Mapped, Session
from sqlalchemy.sql.schema import PrimaryKeyConstraint, ForeignKey
from sqlalchemy import select, delete, func, update
from sqlalchemy.dialects.postgresql import insert

LSH_LOCK = 734_501


class MoleculeSimilarityIndex(Base):
    """One LSH bucket: the structures (``MoleculeStructure.id``) whose MinHash gives ``key`` in band ``band``.
    Similarity candidates of a query are the union of its buckets in all bands.
    """
    __tablename__ = "molecule_similarity_index"
    __table_args__ = (PrimaryKeyConstraint("band", "key"),)

    band: Mapped[int]
    key: Mapped[int] = mapped_column(BigInteger)
    records: Mapped[list[int]] = mapped_column(ARRAY(Integer), nullable=False)


class SimilarityIndexPending(Base):
    """Structures not yet in the similarity index; filled by a database trigger when a structure is inserted
    and emptied by :func:`update_similarity_index`.
    """
    __tablename__ = "similarity_index_pending"
    structure_id: Mapped[int] = mapped_column(ForeignKey("molecule_structure.id", ondelete="CASCADE"), primary_key=True)


def lsh_band_keys(fingerprint, num_perm: int, hashranges) -> list[tuple[int, int]]:
    """(band, key) pairs of one fingerprint. Used both to build and to search the index, so that both
    always compute keys the same way.

    :param fingerprint: list of fingerprint bits.
    :param num_perm: number of MinHash permutations the index was built with.
    :param hashranges: band boundaries stored by the index build (``Config`` key ``hashranges``).
    :return: list of (band number starting at 1, integer key).
    """
    h = MinHash(num_perm=num_perm, hashfunc=hash)
    h.update_batch(fingerprint)
    return [(n, hash(int.from_bytes(h.hashvalues[i:j].byteswap().data, 'big')))
            for n, (i, j) in enumerate(hashranges, 1)]


def _lsh_settings(config: Config, session: Session) -> dict:
    """Current LSH settings as stored in ``lsh_index_settings`` after a build."""
    return {'lsh_num_permute': config.get('lsh_num_permute', session),
            'lsh_threshold': config.get('lsh_threshold', session)}


def check_similarity_index(config: Config, session: Session) -> None:
    """Checks that similarity search can run; called by the similarity searches.

    :raises TypeError: if session is not a SQLAlchemy Session.
    :raises RuntimeError: if the index was never built.
    :warns UserWarning: if the LSH settings changed since the index was built, or if structures are not
        indexed yet (they cannot be found until :func:`update_similarity_index` runs).
    """
    if not isinstance(session, Session):
        raise TypeError("session must be an instance of SQLAlchemy.Session")

    built = config.get('lsh_index_settings', session, default=None)
    if built is None:
        raise RuntimeError("No similarity index yet: run update_similarity_index(session) first.")
    current = _lsh_settings(config, session)
    if built != current:
        warnings.warn(f"LSH settings changed since the similarity index was built (index: {built}, current: {current}). "
                      f"Searches still use the index's settings, run update_similarity_index(session) to rebuild it.")

    pending = session.scalar(select(func.count()).select_from(SimilarityIndexPending))
    if pending:
        warnings.warn(f"{pending} structure(s) are not in the similarity index yet and cannot be found "
                      "by similarity search: run update_similarity_index(session).")


def molecule_similarity_idx_create(session: Session, commit: bool = True) -> None:
    """Builds the whole similarity index from scratch with the current settings.

    Usually not called directly: :func:`update_similarity_index` and :func:`~chemindb.database.set_config`
    call it when needed. Takes an advisory lock, so concurrent builds and updates wait for each other.

    :param session: session.
    :param commit: commit at the end (and roll back on error). With False the caller commits or rolls back.
    """
    if not isinstance(session, Session):
        raise TypeError("session must be an instance of SQLAlchemy.Session")

    from .molecule import MoleculeStructure
    try:
        session.execute(select(func.pg_advisory_xact_lock(LSH_LOCK)))
        config = Config()
        config.preload(session)
        settings = _lsh_settings(config, session)
        num_permute, threshold = settings['lsh_num_permute'], settings['lsh_threshold']
        lsh = MinHashLSH(threshold=threshold, num_perm=num_permute, hashfunc=hash)
        b, r = _optimal_param(threshold, num_permute, 0.5, 0.5)
        hashranges = [[i * r, (i + 1) * r] for i in range(b)]

        ids = []
        stmt = select(MoleculeStructure.id, MoleculeStructure.fingerprint).execution_options(yield_per=1000)
        for idx, fingerprint in tqdm(session.execute(stmt), desc="Creating LSH index..."):
            h = MinHash(num_perm=num_permute, hashfunc=hash)
            h.update_batch(fingerprint)
            lsh.insert(idx, h, check_duplication=False)
            ids.append(idx)

        session.execute(delete(MoleculeSimilarityIndex))
        for n, ht in tqdm(enumerate(lsh.hashtables, 1), total=b, desc="Uploading LSH tables into DB"):
            rows = [dict(band=n, key=key, records=list(value)) for key, value in ht._dict.items()]
            if rows:
                session.execute(insert(MoleculeSimilarityIndex), rows)
        for start in range(0, len(ids), 10_000): #to avoid passing too many arguments to the DB at once
            session.execute(delete(SimilarityIndexPending)
                            .where(SimilarityIndexPending.structure_id.in_(ids[start:start + 10_000])))
        session.merge(Config(key='hashranges', value=hashranges))
        session.merge(Config(key='lsh_index_settings', value=settings))
        if commit:
            session.commit()

    except BaseException:
        if commit:
            session.rollback()
        raise


def update_similarity_index(session: Session, batch_size: int = 1000, rebuild_fraction: float = 0.7) -> None:
    """Updates the similarity index after adding molecules. Call it after each batch of insertions.

    Full rebuild when there is no index yet, when the LSH settings changed, or when more than
    ``rebuild_fraction`` of the structures are not indexed; otherwise only the new structures are
    added, in batches. Commits.

    :param session: session; pending work in it is committed.
    :param batch_size: number of structures added per batch in the incremental update.
    :param rebuild_fraction: fraction of not-indexed structures above which a full rebuild is done instead.
    """
    from .molecule import MoleculeStructure
    if not isinstance(session, Session):
        raise TypeError("session must be an instance of SQLAlchemy.Session")

    config = Config()
    config.preload(session)
    settings = _lsh_settings(config, session)

    if config.get('lsh_index_settings', session, default=None) != settings:
        molecule_similarity_idx_create(session)
        return

    session.execute(select(func.pg_advisory_xact_lock(LSH_LOCK)))
    pending = session.scalar(select(func.count()).select_from(SimilarityIndexPending))
    if not pending:
        session.commit()
        return

    total = session.scalar(select(func.count()).select_from(MoleculeStructure))
    if pending > rebuild_fraction * total:
        session.commit()
        molecule_similarity_idx_create(session)
        return

    hashranges = config.get('hashranges', session)
    rows = session.execute(select(MoleculeStructure.id, MoleculeStructure.fingerprint)
                           .join(SimilarityIndexPending, SimilarityIndexPending.structure_id == MoleculeStructure.id)
                           .order_by(MoleculeStructure.id)).all()
    for start in tqdm(range(0, len(rows), batch_size), desc="Indexing new structures"):
        batch = rows[start:start + batch_size]
        acc = {}
        for idx, fingerprint in batch:
            for band_key in lsh_band_keys(fingerprint, settings['lsh_num_permute'], hashranges):
               acc.setdefault(band_key, []).append(idx)
        ins = insert(MoleculeSimilarityIndex)
        session.execute(ins.on_conflict_do_update(
                            index_elements=['band', 'key'],
                            set_={'records': func.array_cat(MoleculeSimilarityIndex.records, ins.excluded.records)}),
                        [dict(band=n, key=k, records=v) for (n, k), v in acc.items()])
        session.execute(delete(SimilarityIndexPending)
                        .where(SimilarityIndexPending.structure_id.in_([i for i, _ in batch])))
    session.commit()
    return


def recompute_fingerprints(session: Session, batch_size: int = 1000, commit: bool = True) -> int:
    """Recomputes the fingerprint of every stored structure with the current ``fingerprint`` setting.

    Deletes the similarity index, which must then be rebuilt (:func:`~chemindb.database.set_config` does both).

    :param session: session.
    :param batch_size: structures read and updated per batch.
    :param commit: commit at the end (and roll back on error). With False the caller commits or rolls back.
    :return: number of structures recomputed.
    """
    from .molecule import MoleculeStructure
    if not isinstance(session, Session):
        raise TypeError("session must be an instance of SQLAlchemy.Session")
    try:
        session.flush()
        session.execute(select(func.pg_advisory_xact_lock(LSH_LOCK)))     # locking possible side index update
        session.execute(delete(MoleculeSimilarityIndex))
        session.execute(delete(Config).where(Config.key.in_(['lsh_index_settings', 'hashranges'])))
        fp_config = Config().get('fingerprint', session)

        last, n = 0, 0
        while rows := session.execute(select(MoleculeStructure.id, MoleculeStructure._structure)
                                              .where(MoleculeStructure.id > last)
                                              .order_by(MoleculeStructure.id)
                                              .limit(batch_size)).all():
            values = []
            for idx, packed in tqdm(rows, desc="Recomputing fingerprints", leave=False):
                fp = get_fingerprint(MoleculeContainer.unpack(packed), fp_config)
                values.append({'id': idx, 'fingerprint': fp, 'fingerprint_len': len(fp)})
            session.execute(update(MoleculeStructure), values)
            last, n = rows[-1][0], n + len(rows)
        session.expire_all()
        if commit:
            session.commit()
    except BaseException:
        if commit:
            session.rollback()
        raise
    return n

__all__ = ['MoleculeSimilarityIndex', 'SimilarityIndexPending',
           'molecule_similarity_idx_create', 'update_similarity_index', 'lsh_band_keys', 'check_similarity_index', 'recompute_fingerprints']

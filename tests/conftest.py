"""Shared fixtures for the ChemInDB test suite.

The tests need a PostgreSQL server. Connection settings are the ones the migrations use
(DB_USER, DB_PASSWORD, DB_HOST, DB_PORT, DB_PROVIDER, from the environment or a .env file);
DB_DATABASE and DB_SCHEMA are ignored. The role needs the CREATEDB privilege: the suite connects
to the maintenance database "postgres", creates its own databases (chemindb_test_<pid>_*) and
drops them at the end. The user's own database is never opened.

Databases:
    <prefix>_empty  migrations only (alembic upgrade head), no data, no similarity index
    <prefix>_tpl    template: the small hand-written data set below, similarity index built
    <prefix>_ro     copy of the template shared by the read-only tests (each test rolls back)
    <prefix>_f<n>   one fresh copy per test that commits (fresh_maker / empty_maker fixtures)
"""
import contextlib
import itertools
import os
import sys
from types import SimpleNamespace

import pytest
from dotenv import find_dotenv, load_dotenv
from sqlalchemy import create_engine, text
from sqlalchemy.engine import URL
from sqlalchemy.exc import OperationalError
from sqlalchemy.orm import sessionmaker
from sqlalchemy.pool import NullPool


# data set and helpers: chemindb_testdata.py, made importable whatever pytest's import mode
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chemindb_testdata import ALT_MOLECULE, MOLECULES, REACTIONS, alternative_form, canon, quiet  # noqa: E402


def _populate(session):
    from chemindb.database import Config, Molecule, MoleculeStructure, Reaction, Substance, update_similarity_index

    config = Config()
    config.preload(session)
    molecules = {}
    for name, smi in MOLECULES.items():
        m = Molecule(canon(smi), session, config=config)
        session.add(m)
        session.flush()
        molecules[name] = m.id

    pyridone = session.get(Molecule, molecules[ALT_MOLECULE])
    session.add(MoleculeStructure(alternative_form(pyridone.canonic_structure.structure), pyridone,
                                  is_canonic=False, session=session, config=config))

    reactions = {}
    for name, smi in REACTIONS.items():
        r = Reaction(canon(smi), session, config=config)
        session.add(r)
        session.flush()
        reactions[name] = r.id

    salt = Substance('[Na+].[Cl-]', session, name='sodium chloride', config=config)
    session.add(salt)
    session.commit()
    quiet(update_similarity_index, session)
    return SimpleNamespace(molecules=molecules, reactions=reactions, salt=salt.id)


# ---------------------------------------------------------------- PostgreSQL databases

def _server_settings():
    load_dotenv(find_dotenv(usecwd=True))
    env = os.environ
    if env.get('DB_USER') is None or env.get('DB_PASSWORD') is None:
        return None
    return dict(drivername=env.get('DB_PROVIDER', 'postgresql+psycopg'), username=env['DB_USER'],
                password=env['DB_PASSWORD'], host=env.get('DB_HOST', 'localhost'), port=int(env.get('DB_PORT', '5432')))


class Server:
    def __init__(self, settings):
        self.settings = settings
        self.prefix = f'chemindb_test_{os.getpid()}'
        self.admin = create_engine(URL.create(database='postgres', **settings),
                                   poolclass=NullPool, isolation_level='AUTOCOMMIT')
        self.created = []
        self.counter = itertools.count()

    def url(self, name):
        return URL.create(database=name, **self.settings)

    def maker(self, name):
        # NullPool: no connection stays open, so a database can always be copied or dropped
        return sessionmaker(bind=create_engine(self.url(name), poolclass=NullPool), autoflush=False)

    def create(self, name, template=None):
        with self.admin.connect() as c:
            c.execute(text(f'DROP DATABASE IF EXISTS "{name}" WITH (FORCE)'))
            c.execute(text(f'CREATE DATABASE "{name}"' + (f' TEMPLATE "{template}"' if template else '')))
        self.created.append(name)
        return name

    def drop(self, name):
        with self.admin.connect() as c:
            c.execute(text(f'DROP DATABASE IF EXISTS "{name}" WITH (FORCE)'))

    @contextlib.contextmanager
    def copy(self, template):
        name = self.create(f'{self.prefix}_f{next(self.counter)}', template)
        yield self.maker(name)
        self.drop(name)

    def alembic(self, name, command_name, *args):
        """Runs an alembic command (upgrade, check, ...) with the package's own alembic.ini on database <name>."""
        from importlib.resources import files
        from alembic import command
        from alembic.config import Config as AlembicConfig

        saved = {k: os.environ.get(k) for k in ('DB_DATABASE', 'DB_SCHEMA')}
        os.environ['DB_DATABASE'] = name
        os.environ.pop('DB_SCHEMA', None)
        try:
            config = AlembicConfig(str(files('chemindb') / 'migrations' / 'alembic.ini'))
            return quiet(getattr(command, command_name), config, *args)
        finally:
            for k, v in saved.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v


@pytest.fixture(scope='session')
def server():
    settings = _server_settings()
    if settings is None:
        pytest.skip('DB_USER / DB_PASSWORD not set (environment or .env): database tests skipped')
    srv = Server(settings)
    try:
        srv.admin.connect().close()
    except OperationalError as e:
        pytest.skip(f'PostgreSQL not reachable: {str(e).splitlines()[0]}')
    yield srv
    for name in reversed(srv.created):
        srv.drop(name)
    srv.admin.dispose()


@pytest.fixture(scope='session')
def empty_db(server):
    """Name of the database with the schema only."""
    name = server.create(f'{server.prefix}_empty')
    server.alembic(name, 'upgrade', 'head')
    return name


@pytest.fixture(scope='session')
def template_db(server, empty_db):
    """(name, ids) of the populated template database."""
    name = server.create(f'{server.prefix}_tpl', empty_db)
    with server.maker(name)() as s:
        ids = _populate(s)
    return name, ids


@pytest.fixture(scope='session')
def ids(template_db):
    """Ids of the stored data: ids.molecules[name], ids.reactions[name], ids.salt."""
    return template_db[1]


@pytest.fixture(scope='session')
def ro_maker(server, template_db):
    return server.maker(server.create(f'{server.prefix}_ro', template_db[0]))


@pytest.fixture
def session(ro_maker):
    """Session on the shared populated database; everything is rolled back after the test."""
    s = ro_maker()
    yield s
    s.rollback()
    s.close()


@pytest.fixture
def fresh_maker(server, template_db):
    """sessionmaker on a private copy of the populated database (for tests that commit)."""
    with server.copy(template_db[0]) as maker:
        yield maker


@pytest.fixture
def empty_maker(server, empty_db):
    """sessionmaker on a private copy of the empty database."""
    with server.copy(empty_db) as maker:
        yield maker

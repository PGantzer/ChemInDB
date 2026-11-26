import os
from logging.config import fileConfig

from dotenv import load_dotenv, find_dotenv
from sqlalchemy import engine_from_config, pool
from sqlalchemy.engine import URL
from alembic import context

load_dotenv(find_dotenv(usecwd=True))   # .env in the current folder or a parent; real env vars win

def _env(name, default=None):
    value = os.environ.get(name, default)
    if value is None:
        raise RuntimeError(f"{name} is not set: define it in .env or as an environment variable")
    return value

url = URL.create(_env('DB_PROVIDER', 'postgresql+psycopg'), username=_env('DB_USER'),
                 password=_env('DB_PASSWORD'), host=_env('DB_HOST', 'localhost'),
                 port=int(_env('DB_PORT', '5432')), database=_env('DB_DATABASE'))

config = context.config
config.set_main_option('sqlalchemy.url', url.render_as_string(hide_password=False).replace('%', '%%'))

schema = os.environ.get('DB_SCHEMA')
connect_args = {"options": f"-c search_path={schema}"} if schema else {}

# Interpret the config file for Python logging.
# This line sets up loggers basically.
if config.config_file_name is not None:
    fileConfig(config.config_file_name)

# add your model's MetaData object here
# for 'autogenerate' support
# from myapp import mymodel
# target_metadata = mymodel.Base.metadata
from chemindb.database.config import Base
target_metadata = Base.metadata

# other values from the config, defined by the needs of env.py,
# can be acquired:
# my_important_option = config.get_main_option("my_important_option")
# ... etc.


def run_migrations_offline() -> None:
    """Run migrations in 'offline' mode.

    This configures the context with just a URL
    and not an Engine, though an Engine is acceptable
    here as well.  By skipping the Engine creation
    we don't even need a DBAPI to be available.

    Calls to context.execute() here emit the given string to the
    script output.

    """
    url = config.get_main_option("sqlalchemy.url")
    context.configure(
        url=url,
        target_metadata=target_metadata,
        literal_binds=True,
        dialect_opts={"paramstyle": "named"},
    )

    with context.begin_transaction():
        context.run_migrations()


def run_migrations_online() -> None:
    """Run migrations in 'online' mode.

    In this scenario we need to create an Engine
    and associate a connection with the context.

    """
    connectable = engine_from_config(
        config.get_section(config.config_ini_section, {}),
        prefix="sqlalchemy.",
        poolclass=pool.NullPool,
        connect_args=connect_args,
    )

    with connectable.connect() as connection:
        context.configure(
            connection=connection, target_metadata=target_metadata
        )

        with context.begin_transaction():
            context.run_migrations()


if context.is_offline_mode():
    run_migrations_offline()
else:
    run_migrations_online()

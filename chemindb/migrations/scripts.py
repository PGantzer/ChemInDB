from alembic.config import Config
from alembic import command
from importlib.resources import files


def run_alembic_upgrade(config_path: str | None = None):
    """Creates or updates the database schema: runs ``alembic upgrade head`` with the migrations shipped
    in the package.

    The database is given by the DB_* variables (environment or ``.env`` file), see ``example.env``.

    :param config_path: alembic.ini to use instead of the packaged one.
    """
    if config_path is None:
        config_path = str(files('chemindb') / 'migrations' / 'alembic.ini')
    print(f"Running Alembic upgrade using {config_path}...")
    alembic_cfg = Config(config_path)
    command.upgrade(alembic_cfg, "head")
    print("Alembic upgrade finished.")
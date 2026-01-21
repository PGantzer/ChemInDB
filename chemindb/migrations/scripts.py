import os
from alembic.config import Config
from alembic import command
from importlib.resources import files


def run_alembic_upgrade(config_path:str = os.path.abspath(os.path.dirname(files('chemindb'))+"/chemindb/migrations/alembic.ini")):
    """
    Runs 'alembic upgrade head' programmatically, reading from pyproject.toml.
    """
    print(f"Running Alembic upgrade using {config_path}...")
    alembic_cfg = Config(config_path)
    command.upgrade(alembic_cfg, "head")
    print("Alembic upgrade finished.")
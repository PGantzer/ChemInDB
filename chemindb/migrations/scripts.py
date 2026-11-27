import os
from alembic.config import Config
from alembic import command
from importlib.resources import files


def run_alembic_upgrade(config_path: str | None = None):
    """
    Runs 'alembic upgrade head' programmatically, reading from pyproject.toml.
    """
    if config_path is None:
        config_path = str(files('chemindb') / 'migrations' / 'alembic.ini')
    print(f"Running Alembic upgrade using {config_path}...")
    alembic_cfg = Config(config_path)
    command.upgrade(alembic_cfg, "head")
    print("Alembic upgrade finished.")
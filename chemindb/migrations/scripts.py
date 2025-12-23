import os
from alembic.config import Config
from alembic import command
from importlib.resources import files

config_path = os.path.abspath(os.path.dirname(files('chemindb'))+"/pyproject.toml")
alembic_cfg = Config(toml_file=config_path)

def run_alembic_upgrade():
    """
    Runs 'alembic upgrade head' programmatically, reading from pyproject.toml.
    """
    print(f"Running Alembic upgrade using {config_path}...")
    command.upgrade(alembic_cfg, "head")
    print("Alembic upgrade finished.")
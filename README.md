# ChemInDB
Chemical database for reactions and molecules based on [CGRdb](https://github.com/TimurGimadiev/CGRdb2). \
Compared to CGRdb, the database migrations required after modifying the library code can be performed, allowing to use ChemInDB in situations where the code evolves.
It also uses the more recent and maintained [chython](https://github.com/chython/chython) library (version 2) to process chemical structures. However, CGR structures are no longer handled.


## Installation
Installation is composed of two parts: installation of the library and installation of the database.

### Requirements
- Python 3.11 to 3.14.
- PostgreSQL 13 or later with the `intarray` extension, one of PostgreSQL's standard additional modules
  (included in the Docker image below)

### Library installation
> [!CAUTION]
> Setting up a virtual environment is strongly recommended to avoid conflicts between packages. See
> [venv](https://docs.python.org/3/library/venv.html) or 
> [conda](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html) instructions. 

ChemInDB can then be installed using PyPI or by cloning the repository from git.

#### Using PyPI
```bash
pip install chemindb
```
#### Using cloned repository
```bash
git clone https://github.com/PGantzer/ChemInDB.git
cd ChemInDB
pip install -U -e .
```
or, with [Poetry](https://python-poetry.org) and the versions of `poetry.lock`:
```bash
poetry install
```
### Database setting
A PostgreSQL database is storing ChemInDB information.<br/>
It needs to be set up at installation and migrated when the library is updated.

#### Database credentials
First, please copy the [example.env](https://github.com/PGantzer/ChemInDB/blob/master/example.env) file to the folder you will work from
and rename it to .env (no filename before the dot).
Modify its content to fit the desired database settings.
The .env file is searched in the current folder, then in its parent folders.
Environment variables with the same names (DB_USER, DB_PASSWORD...) take precedence over the .env file.

#### Install the database
An easy way to install the database is to use Docker with the provided docker-compose.yaml file. 
1. Make sure docker is installed on your machine
2. Navigate to the chemindb folder with your terminal, or copy
the [docker-compose.yaml](https://github.com/PGantzer/ChemInDB/blob/master/docker-compose.yaml) file
at your current location.
3. Make sure the .env file is within the same folder, or alternatively use `--env-file /path/to/.env`
in the next step command line.
4. Execute the following command to create the database
```bash
docker compose up -d
```
The database is then reachable at localhost on the DB_PORT of the .env file,
and an [Adminer](https://www.adminer.org) web interface at http://127.0.0.1:8080.
#### Alembic setting and database initialization
Alembic is a database migration tool allowing to modify the database architecture to fit ChemInDB updates.
It also creates the first database scheme. <br/>
Please be sure to run your alembic scripts from the folder of the .env file or from one of its subfolders.

##### ChemInDB installed through pypi
After installing ChemInDB and the database, as well as after each ChemInDB package update,
please open a python terminal in your environment and at your installation path
and type the following command to perform the pre-computed databases modifications:
```python
from chemindb.migrations.scripts import run_alembic_upgrade
run_alembic_upgrade()
```
##### ChemInDB installed through git
You can perform the migrations as above, but this installation type also allows you to have
more control on the migrations, especially to run your own migrations in the case
you are modifying the package.
- Alembic configuration file is located in
  [chemindb/migrations/alembic.ini](https://github.com/PGantzer/ChemInDB/blob/master/chemindb/migrations/alembic.ini)
- The schema is created by a single migration,
  in [chemindb/migrations/versions](https://github.com/PGantzer/ChemInDB/blob/master/chemindb/migrations/versions).
  Add your own migrations on top of it rather than modifying it.
- The common alembic commands can be performed in the terminal from the repository root, i.e.
  - To migrate, run `alembic -c chemindb/migrations/alembic.ini upgrade head`
  - To create a migration after modifying the models, run
    `alembic -c chemindb/migrations/alembic.ini revision --autogenerate -m "description"`



## Usage
Basic usage is the following, with the database settings of the .env file:
```python
import os
from dotenv import load_dotenv, find_dotenv
from sqlalchemy import create_engine
from sqlalchemy.engine import URL
from sqlalchemy.orm import sessionmaker
from chython import smiles
from chemindb.database import Molecule, Substance, update_similarity_index

load_dotenv(find_dotenv(usecwd=True))   # .env of the current folder or a parent, as alembic
url = URL.create(os.environ['DB_PROVIDER'], username=os.environ['DB_USER'], password=os.environ['DB_PASSWORD'],
                 host=os.environ['DB_HOST'], port=int(os.environ['DB_PORT']), database=os.environ['DB_DATABASE'])
session = sessionmaker(autoflush=False, bind=create_engine(url))

with session() as s:
    for smi in ('ClC(Cl)Cl', 'ClC(Cl)(Cl)[2H]', 'CCO'):
        mol = smiles(smi)
        mol.canonicalize()          # stored structures should be canonical
        Substance(mol, s)
    s.commit()
    update_similarity_index(s)      # after each batch of insertions

    query = smiles('ClC(Cl)Cl')
    query.canonicalize()
    for molecule, structure, tanimoto in Molecule.similars(query, session=s):
        print(structure.smiles, tanimoto)
```

### Tutorials
Jupyter needs to be installed in your environment to run the example notebooks,
and multiprocess to speed up the data import:
```bash
pip install --upgrade notebook "multiprocess>=0.70.19,<0.71"
```
or, in a Poetry installation, `poetry install --with notebooks`.
Then, please use Jupyter notebooks located in the [examples](https://github.com/PGantzer/ChemInDB/blob/master/examples) folder
to upload data and test functionalities. Other documentation is in progress.

```bash
cd examples
jupyter notebook
```

## Tests
From the repository root, with a .env file giving a PostgreSQL user allowed to create databases:
```bash
pip install pytest      # or: poetry install --with dev
pytest
```
The tests create their own databases (named `chemindb_test_<pid>_...`) through the `postgres` maintenance
database and drop them at the end: the database of DB_DATABASE is not used.

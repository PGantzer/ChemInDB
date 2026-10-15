# ChemInDB
Chemical database for reactions and molecules based on [CGRdb](https://github.com/TimurGimadiev/CGRdb2). \
Compared to CGRdb, the databases migrations required after modifying the library code can be performed, allowing to use ChemInDB in situations where the code evolves.
It is also using the more recent and maintained [chython](https://github.com/chython/chython) library to process chemical structures. However, CGR structures are not anymore handled.

> [!CAUTION]
> Be aware that despites this package was tested, it is still young, and new issues might be discovered.


## Installation
Installation is composed of two parts: installation of the library and installation of the database.

### Library installation
> [!CAUTION]
> Setting up a virtual environment is strongly recommended to avoid conflicts between packages. See
> [venv](https://docs.python.org/3/library/venv.html) or 
> [conda](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html) instructions. 

Then, ChemInDB can then be installed using PyPi or cloning the repository from git.

#### Using PyPi
```bash
pip install -i https://test.pypi.org/simple/ chemindb
```
#### Using cloned repository
```bash
git clone https://github.com/PGantzer/ChemInDB.git
cd ChemInDB
pip install -U -e .
```
### Database setting
Since an external database is storing ChemInDB information, it needs to be set up at installation
and migrated when the library is updated.
Currently, the workflow and the migrations are tailored for PostgresSQL database.
#### Install the database
You can install the PostgresDB by yourself or use the docker-compose.yaml to set it up.
Password, user and port can be changed in docker-compose.yaml.
Make sure docker is installed on your machine, navigate to the chemindb folder with your terminal and execute
```bash
docker-compose up -d
```
#### Alembic setting and database initialisation
Alembic is a database migration tool allowing to modify the database architecture to fit ChemInDB updates.
It also creates the first database scheme.
First, please copy [example.env](./example.env) to .env (no filename before the dot) at the path
of your installation and modify it content to fit your database settings.

Please be sure to run your alembic scripts from the same path as the .env file.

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
- The commun alembic commands can be performed in the terminal
- Alembic configuration file is located in [alembic.ini](./alembic.ini) and/or [chemindb/migrations/alembic.ini](./chemindb/migrations/alembic.ini)
- You might want to modify or remove the pre-computed migrations availble in [chemindb/migrations/versions](./chemindb/migrations/versions) to fit your installation




## Usage
Basic usage is the following, replace default database settings in `create_engine()` if needed:
```python
from sqlalchemy import create_engine
from sqlalchemy.orm import scoped_session, sessionmaker
Engine = create_engine(
    "postgresql+psycopg2://postgres:example@localhost:5459/test", echo=False)
session = scoped_session(
    sessionmaker(autocommit=False, autoflush=False,
                 bind=Engine, info={"in_transaction": False}))

with session() as s:
    # [do something...]
    pass
```

### Tutorials
Jupyter needs to be installed in your environment to run the example notebooks,
and multiprocessing to fasten the data import:
```bash
pip install --upgrade notebook multiprocessing
```
Then, please use Jupyter notebooks located in the [examples](./examples) folder
to upload data and test functionalities. Other documentation is in progress.

```bash
cd examples
jupyter notebook
```



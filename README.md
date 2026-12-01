# ChemInDB
Chemical database for reactions and molecules based on [CGRdb](https://github.com/TimurGimadiev/CGRdb2). \
Compared to CGRdb, the databases migrations required after modifying the library code can be performed, allowing to use ChemInDB in situations where the code evolves.
It is also using the more recent and maintained [chython](https://github.com/chython/chython) library to process chemical structures. However, CGR structures are not anymore handled.

> [!CAUTION]
> Be aware that despite this package was tested, it is still young, and new issues might be discovered.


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
A database is storing ChemInDB information. It needs to be set up at installation
and migrated when the library is updated.<br/>
Currently, the workflow and the migrations are tailored for PostgresSQL database.

#### Database credentials
First, please copy the [example.env](./example.env) file at the path of your installation
and rename it to .env (no filename before the dot).
Modify its content to fit to the desired database settings.

#### Install the database
An easy way to install the database is to use Docker with the provided docker-compose.yaml file. 
1. Make sure docker is installed on your machine
2. Navigate to the chemindb folder with your terminal, or copy the [docker-compose.yaml](./docker-compose.yaml) file
at your current location.
3. Make sure the .env file is within the same folder, or alternatively use `--env-file /path/to/.env`
in the next step command line.
4. Execute the following command to create the database
```bash
docker-compose up -d
```
#### Alembic setting and database initialization
Alembic is a database migration tool allowing to modify the database architecture to fit ChemInDB updates.
It also creates the first database scheme. <br/>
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
- Alembic configuration file is located in [chemindb/migrations/alembic.ini](./chemindb/migrations/alembic.ini)
- You might want to modify or remove the pre-computed migrations available in [chemindb/migrations/versions](./chemindb/migrations/versions) to fit your installation
- The common alembic commands can be performed in the terminal, i.e. 
  - To migrate, run `alembic -c chemindb/migrations/alembic.ini upgrade head`



## Usage
Basic usage is the following, replace default database settings in `create_engine()` if needed:
```python
from sqlalchemy import create_engine
from sqlalchemy.orm import scoped_session, sessionmaker
Engine = create_engine(
    "postgresql+psycopg://postgres:example@localhost:5432/test", echo=False)
session = scoped_session(
    sessionmaker(autoflush=False, bind=Engine))

with session() as s:
    # [do something...]
    pass
```

### Tutorials
Jupyter needs to be installed in your environment to run the example notebooks,
and multiprocess to fasten the data import:
```bash
pip install --upgrade notebook multiprocess
```
Then, please use Jupyter notebooks located in the [examples](./examples) folder
to upload data and test functionalities. Other documentation is in progress.

```bash
cd examples
jupyter notebook
```



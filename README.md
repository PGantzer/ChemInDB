# ChemInDB
Chemical database for reactions and molecules based on [CGRdb](https://github.com/TimurGimadiev/CGRdb2).

> [!CAUTION]
> This package is in development.


## Installation
### Install the database
We recommend using Postgres database. You can install it by yourself or use the docker-compose.yaml to set it up.
Password, user and port can be changed in docker-compose.yaml.

Make sure docker is installed on your machine, navigate to the chemindb folder with your terminal and execute

    docker-compose up -d

### Library installation
Setting up a virtual environment is strongly recommended to avoid conflicts.
ChemInDB can then be installed using PyPi or cloning the repository.

#### Using PyPi

    pip install -i https://test.pypi.org/simple/ chemindb

#### Cloning the repository

    git clone https://github.com/PGantzer/ChemInDB.git
    cd ChemInDB
    pip install -U -e .


## Usage
Please use jupyter notebooks from examples folder to upload data and test functionality, other
documentation in progress.


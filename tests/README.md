# Tests

The tests need a running PostgreSQL server; the one from `docker-compose.yaml` works as is.
Connection settings are read like the migrations do, from `.env` or the environment:
`DB_USER`, `DB_PASSWORD`, `DB_HOST`, `DB_PORT`, `DB_PROVIDER`. `DB_DATABASE` and `DB_SCHEMA` are ignored.

The role must be allowed to create databases (the docker-compose user is). The suite connects to
the `postgres` maintenance database, creates its own databases named `chemindb_test_<pid>_*`, and
drops them at the end. Your own database is never opened.

Without `DB_USER`/`DB_PASSWORD`, or when the server is unreachable, the database tests are skipped
and only `test_utils.py` runs.

## Running the tests
From the repository root, with the database from `docker-compose.yaml`:
- If the database docker container is not created yet
    ```bash
    cp example.env .env # and modify .env variables as desired, e.g. DB_PASSWORD
    docker compose up -d db
    ```
- Then install locally the project and run the tests
    ```bash
    poetry install
    poetry run pytest
    ```

## Test dataset
The dataset is written in `chemindb_testdata.py`: 26 molecules, 7 reactions and 1 salt.

## Tests coverage

| File                 | Covers                                                                          |
|----------------------|---------------------------------------------------------------------------------|
| `conftest.py`        | Creates the test database and fills it with the test dataset                    |
| `test_utils.py`      | tanimoto limit check, organic check, signatures                                 |
| `test_config.py`     | `Config` table, `set_config` validation, changes, rollback on failure           |
| `test_index.py`      | pending structures, incremental update = full rebuild, no index yet             |
| `test_molecules.py`  | molecule storage, exact search, alternative structures, `NonOrganic`            |
| `test_substances.py` | `Substance` input forms, fractions, salts, errors                               |
| `test_search.py`     | similarity and substructure searches (checked against brute force)              |
| `test_reactions.py`  | reaction storage and exact search, reactions with a molecule, reaction searches |
| `test_migrations.py` | migrations match the models (`alembic check`), trigger and extension            |

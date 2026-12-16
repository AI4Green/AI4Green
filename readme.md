# AI4Green Installation Guide
___

AI4Green is an Electronic Laboratory Notebook which combines data storage and sharing while promoting green and sustainable chemistry.

**We highly recommend using Chromium-based browsers such as Google Chrome for accessing AI4Green.**

See the [video tutorials](https://youtube.com/playlist?list=PL7u_tOd0vTynC0tgWt0cb7jLlnEoDwiO4) on how to use AI4Green.

___
## Option 1: _Via_ Our Web Application

Visit [ai4green.app](https://ai4green.app/) for more information and to register for a free account.

___

## Option 2: Build from source _via_ Conda

### Step 1 - Download Source Code

The source code can be downloaded from this repository. Place the contents in a folder named `AI4Green`.
Windows users should run from following commands from Anaconda Prompt and Mac OS/Linux users from terminal.

### Step 2 - Set up Virtual Environment

We recommend using Anaconda to set up the python environment, available at [anaconda.com](https://www.anaconda.com/).

`cd AI4Green`

`conda create --name ai4green python==3.10`

`conda activate ai4green`

`pip install poetry==1.8.3`

`poetry install`

This will install all the dependencies listed in pyproject.toml into the current conda environment.

Error with lib magic? [See here](#python-magic)

### Step 3 - App Configuration

Configuration of AI4Green is controlled by `AI4Green/Webapp/sources/config.py`, the default values are included, but can be overridden by setting environment variables.

`SQLALCHEMY_DATABASE_URI`: Postgres database connection string.

`COMPOUND_LIMIT`: Sets the limit for the number of compounds extracted from PubChem. Note that a large database can cause smaller servers to crash.

`MAIL`: Ai4Green is configured to send email alerts triggered by actions such as managing and creating Workgroups. Functionality such as password reset requires email support.
See `AI4Green/Webapp/sources/config.py` lines `55 to 64` to edit this configuration.

We use `Flask-Mail`, which can be set up by providing the email address and password. Note that you may need to configure your email account to allow messages to be sent from the application.

`MARVIN_JS_API_KEY`: API key for Marvin JS is specified here. If not provided an alternative sketcher is available.

### Step 4 - Build the Database

The AI4Green database can be built with docker. This required docker to be installed on your system. From the AI4Green directory run

`docker-compose up -d`

Next, with your conda environment activated, navigate to the Webapp directory

`cd Webapp`

Make the database migrations

`flask db upgrade`

and download the pubchem database

`flask download-pubchem`

The user is prompted to select whether to use an existing download or PubChem database or download the latest version.

Finally, the user decides whether to add PubChem Compound data to the existing database (i.e. retain User, Workgroup, Workbook and Reaction data) or create a new database.
`flask download-pubchem` can be rerun at any time to update the database.

To seed the data from the pubchem download, run

`flask seed-db`

To update your version of pubchem at any time, run

`flask update-pubchem`

#### Seed data (optional)

Seed the data in `seed_data.yaml` to include default users

`flask seed-users`

Otherwise, you can create a new user through the CLI, by running

`flask add-user`

and following the prompts.

#### Roles

AI4Green has two kinds of role:

- **Site roles**, one per user: **Site Admin** runs the whole site (the admin dashboard, approving and managing institutions, stock COSHH templates). Everyone else is **Standard**.
- **Institution roles**, one per institution a user belongs to: **Member**, **H&S Admin** (manages the institution's COSHH templates) or **Admin** (also manages its members, details and workgroup requests). Every user is a Member of the Default Institution, and can join or request other institutions from the Institutions page.

`flask add-user` asks for a role: `site admin`, `standard`, or `H&S admin`, which makes a Standard user who is an H&S Admin of the Default Institution. Other institution roles are given in the app, by an institution's Admins or a Site Admin.

### Step 5 - Run AI4Green

The flask app can now be run locally.

`conda activate ai4green`

`cd AI4Green/Webapp`

`flask run`

AI4Green can now be accessed via your browser at [127.0.0.1:80/home/](http://127.0.0.1:80/home).

### Step 6 - Deploy to Server (Optional)

It is possible to deploy an instance of AI4Green to a remote server for increased data security and privacy.

A system administrator should be able to set up a version which is available on an organisation's internal server.

There are several useful guides on how to deploy a web application with a Postgres database on cloud services For example, Microsoft Azure provide a collection of [useful guides](https://learn.microsoft.com/en-us/azure/?product=popular).
___
## Development

For developers running the application locally.

### Prerequesites

- Poetry
- Docker

### Getting Started
This is similar to the default setup, but you must also install the pre-commit hooks:
1. Install the dependencies: `poetry install`
2. Install pre-commit hooks: `pre-commit install`
3. Start the local services: `docker compose up -d` (see [Local Services](#local-services))
4. Use the CLI to update the database, follow [step 4](#step-4---build-the-database)
5. Build the React client, see [React Client](#react-client-client-app)
6. Run the app `flask run`
7. To save audit events, run `audit_log_saver`, see [Audit Logging](#audit-logging)

### Database Migrations

Database changes are handled using [Flask-Migrate](https://flask-migrate.readthedocs.io/en/latest/#) and you should read their documentation for usage.

Briefly, to create a new migration after you have made changes in `sources/models/`

```bash
flask db upgrade # ensure current database is up to date
flask db migrate -m "Migration name" # create the migration
flask db upgrade # update the database
```

### Local Services

`docker-compose.yaml` runs the services the app needs locally:

| Service | Port | Used for |
| --- | --- | --- |
| `db` | 5432 | The app database (`ai4green`) |
| `testdb` | 5433 | The test database (`ai4greentest`) |
| `audit_log` | 5434 | The audit log database (`ai4gauditlog`) |
| `azurite` | 10000–10002 | Azure Storage emulator; the audit log queues use port 10001 |
| `retrosynthesis` | 8000 | The retrosynthesis API |
| `conditions` | 9901 | The condition prediction API |

Start them with `docker compose up -d`. `flask db upgrade` creates the tables in both the app database and the audit log database.

If Azurite rejects requests with an unsupported API version error, pull a newer image: `docker compose pull azurite`.

### Audit Logging

The app records audit events (such as data access, institution and reaction editing history) by sending messages to Azure Storage Queues. Locally these are emulated by the `azurite` service. Workers in `workers/` read the queues and write the events to the audit log database:

- `audit_log_saver` reads the queues listed in `QUEUE_NAMES` and saves each message to the `AuditLogEvent` table.
- `audit_log_compressor` reads `reaction-editing-history-raw`, compresses the reaction edits, and sends them on to `reaction-editing-history`.
- `audit_log_deleter` removes old audit log entries.

The app connects to the queues with `MESSAGE_QUEUE_CONNECTION_STRING`, which defaults to local Azurite. When testing, messages are written to the Flask log instead of a queue.

To save audit events locally, run `audit_log_saver` from its own directory, which has its own Poetry environment:

```bash
cd workers/audit_log_saver
poetry install
QUEUE_NAMES=data-access-history,institution-history,integration-history,reaction-editing-history poetry run python audit_log_saver.py
```

| Variable | Default | Meaning |
| --- | --- | --- |
| `QUEUE_NAMES` | `test-queue` | Comma-separated queues to read. Each queue's name is saved as the event type. |
| `QUEUE_CONNECTION_STRING` | Local Azurite | Connection string for the queues. |
| `DB_CONNECTION_STRING` | `postgresql://postgres:postgres@localhost:5434/ai4gauditlog` | The audit log database. |
| `MAX_MESSAGES` | `32` | Messages read from each queue at a time. |

**When you add a new audit queue to the app, add it to `QUEUE_NAMES` wherever `audit_log_saver` runs**, or its messages are never saved.

### React Client (`client-app`)

Some pages are a React app in `client-app`, served by Flask under `/spa/`. Install its dependencies first:

```bash
cd client-app
npm install
```

Then either build it once, or run the Vite dev server for live reloading.

**Build:** `npm run build` writes the bundle to `Webapp/sources/static/spa/`, which Flask serves. Rebuild after each change to `client-app`. The build output is not ignored by git, so don't commit it.

**Dev server:** set `VITE_DEV_SERVER=true` (in `.env` or the environment) and run `npm run dev`. Pages then load their scripts from the dev server at `REACT_APP_URL` (default `http://localhost:8000/spa`), and render blank if it isn't running.

The Vite dev server and the `retrosynthesis` container both use port 8000. If you need both, run Vite on another port and point the app at it:

```bash
npm run dev -- --port 8001 --strictPort
```

and set `REACT_APP_URL=http://localhost:8001/spa`. Without `--strictPort`, Vite silently moves to the next free port when 8000 is taken, and the pages can't find it.

___
## Troubleshooting

### Conda SSL Module Error

- An error with Anaconda on Windows 10 has been reported, when using the `conda install` command. Details of this error and a solution can be found [here](https://github.com/conda/conda/issues/8273).


- An error has been reported using `poetry install` on Windows 10 and 11 machines. Using `poetry==1.8.3` should fix this issue.

### Error Creating Database

- It is a known issue that PubChem sometimes change the format of their data between the releases, which causes an error extracting that data.
A previous version of the PubChem compound data can be obtained by emailing [ai4green@nottingham.ac.uk](mailto:ai4green@nottingham.ac.uk).

### Marvin JS Sketcher Error

- If there is a problem with Marvin JS or you are deploying AI4Green to another url rather than running it locally, you may need a new Marvin JS API key and register the domain. You can find these at [pro.chemicalize.com/app](https://pro.chemicalize.com/app/marvin/settings). Please note you will have to register for a ChemAxon account to use this service. The Marvin JS api key can then be replaced in `AI4Green/Webapp/config.py`.


### Python Magic

- There have been reports of python magic not being installed correctly using poetry, giving this error

`ImportError: failed to find libmagic. Check your installation`

- This can often be fixed by

`pip install python-magic-bin`

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
This is a configuration module for the app
"""
import os
import secrets

from dotenv import load_dotenv
from sources.services.controlled_substances import (
    controlled_substance_inchi,
    uk_arms_embargoes,
)

load_dotenv()


class BaseConfig(object):  # class to store configuration variables
    """!!!Change the secret key when deploying the app on a server!!!"""

    """Flask and some of its extensions use the value of the secret
    key as a cryptographic key to generate signatures or tokens.
    The Flask-WTF extension uses it to protect web forms against
    Cross-Site Request Forgery."""
    SERVER_NAME = os.getenv("SERVER_NAME", None)
    SECRET_KEY = os.getenv("SECRET_KEY") or secrets.token_hex(32)
    WTF_CSRF_ENABLED = False
    LIVESERVER_TIMEOUT = 10
    MAX_CONTENT_LENGTH = 1024 * 1024 * 2
    UPLOAD_EXTENSIONS = [
        ".arw",
        "cif",
        ".cdf",
        ".cdx",
        ".csv",
        ".D",
        ".dat",
        ".DTA",
        ".dx",
        ".fid",
        ".gz",
        ".jpg",
        ".jdx",
        ".jcamp",
        ".mnova",
        ".pdf",
        ".pkl",
        ".png",
        ".pdb",
        ".pssession",
        ".qgd",
        ".raw",
        ".res",
        ".topspin",
        ".txt",
        ".vrml",
        ".xlsx",
        "xls",
        ".xyz",
        ".zip",
    ]
    UPLOAD_MIME_TYPES = [
        "image/x-sony-arw",
        "chemical/x-cif",
        "application/x-netcdf",
        "chemical/x-cdx",
        "text/csv",
        "text/plain",
        "application/octet-stream",
        "chemical/x-jcamp-dx",
        "application/gzip",
        "image/jpeg",
        "application/pdf",
        "image/png",
        "chemical/x-pdb",
        "model/vrml",
        "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        "application/vnd.ms-excel",
        "chemical/x-xyz",
        "application/zip",
    ]

    # the number of molecules to take from PubChem
    COMPOUND_LIMIT = os.getenv("COMPOUND_LIMIT", 10000)

    # Mail app - use example values in comments to help setup your own mail server if desired
    MAIL_SERVER = os.getenv("MAIL_SERVER", "None")  # 'smtp.gmail.com'
    MAIL_PORT = os.getenv("MAIL_PORT", "None")  # 465
    MAIL_USERNAME = os.getenv("MAIL_USERNAME", "None")  # mail@.com
    MAIL_PASSWORD = os.getenv("MAIL_PASSWORD", "None")
    MAIL_USE_TLS = os.getenv("MAIL_USE_TLS", False)
    MAIL_USE_SSL = os.getenv("MAIL_USE_SSL", True)
    MAIL_USE_LOCAL = os.getenv("MAIL_USE_LOCAL", "local")
    MAIL_ADMIN_SENDER = os.getenv("MAIL_ADMIN_SENDER", "admin@ai4green.app")
    MAIL_SAVE_DIR = os.getenv("MAIL_SAVE_DIR", "temp")

    # Marvin JS - Change to your own
    MARVIN_JS_API_KEY = os.getenv("MARVIN_JS_API_KEY", "")

    # reCaptcha Keys - Change to your own
    RECAPTCHA_PUBLIC_KEY = os.getenv("RECAPTCHA_PUBLIC_KEY", "")
    RECAPTCHA_PRIVATE_KEY = os.getenv("RECAPTCHA_PRIVATE_KEY", "")

    # Azurite file storage
    AZURE_STORAGE_CONNECTION_STRING = os.getenv(
        "AZURE_STORAGE_CONNECTION_STRING",
        "DefaultEndpointsProtocol=http;AccountName=devstoreaccount1;AccountKey=Eby8vdM02xNOcqFlqUwJPLlmEtlCDXJ1OUzFT50uSRZ6IFsuFq2UVErCz4I6tq/K1SZFPTOtr/KBHBeksoGMGw==;BlobEndpoint=http://127.0.0.1:10000/devstoreaccount1;",
    )
    STORAGE_CONTAINER = os.getenv("STORAGE_CONTAINER", "experiment-data")

    SQLALCHEMY_DATABASE_URI = os.getenv(
        "DATABASE_URL", "postgresql://postgres:postgres@localhost:5432/ai4green"
    )
    SQLALCHEMY_BINDS = {
        "update": "sqlite:///temp_update.sqlite",
        "audit_log": os.getenv(
            "AUDIT_LOG_DATABASE_URL",
            "postgresql://postgres:postgres@localhost:5434/ai4gauditlog",
        ),
    }

    APP_DIRECTORY = os.path.abspath(os.path.join(os.path.abspath(__file__), "..", ".."))

    # Traverse up directories to reach the project root
    PROJECT_ROOT = os.path.abspath(os.path.join(APP_DIRECTORY, ".."))

    # Construct paths relative to the project root
    PYPROJECT_PATH = os.path.join(PROJECT_ROOT, "pyproject.toml")
    HASH_FILE_PATH = os.path.join(PROJECT_ROOT, "hash.txt")

    RETROSYNTHESIS_API_URL = os.getenv(
        "RETROSYNTHESIS_API_URL", "http://127.0.0.1:8000/"
    )
    RETROSYNTHESIS_API_KEY = os.getenv("RETROSYNTHESIS_API_KEY", "retro_key")

    CONDITIONS_API_URL = os.getenv("CONDITIONS_API_URL", "http://127.0.0.1:9901")

    IPINFO_API_KEY = os.getenv("IPINFO_API_KEY", "")  # change to your own

    EXPORT_CONTROL_EMAIL_ADDRESS = os.getenv(
        "EXPORT_CONTROL_EMAIL_ADDRESS", ""
    )  # who to alert for controlled substance usage

    CONTROLLED_SUBSTANCES = controlled_substance_inchi()

    EMBARGOED_COUNTRIES = uk_arms_embargoes()

    OIDC_CLIENT_SECRETS = {
        "web": {
            "client_id": os.getenv("OIDC_CLIENT_ID", ""),
            "client_secret": os.getenv("OIDC_CLIENT_SECRET", ""),
            "auth_uri": os.getenv("OIDC_AUTH_URI", ""),
            "token_uri": os.getenv("OIDC_TOKEN_URI", ""),
            "userinfo_uri": os.getenv("OIDC_USERINFO_URI", ""),
            "issuer": os.getenv("OIDC_ISSUER", ""),
            # pass redirect uris as a comma-separated string (uri1,uri2,...)
            "redirect_uris": str.split(os.getenv("OIDC_REDIRECT_URIS", ""), ","),
        }
    }

    # connection string for local azurite
    default_conn_str = (
        "DefaultEndpointsProtocol=http;"
        "AccountName=devstoreaccount1;"
        "AccountKey=Eby8vdM02xNOcqFlqUwJPLlmEtlCDXJ1OUzFT50uSRZ6IFsuFq2UVErCz4I6tq/K1SZFPTOtr/KBHBeksoGMGw==;"
        "QueueEndpoint=http://127.0.0.1:10001/devstoreaccount1;"
    )
    MESSAGE_QUEUE_CONNECTION_STRING = os.getenv(
        "MESSAGE_QUEUE_CONNECTION_STRING", default_conn_str
    )

    # ChemInventory integration (read-only, per-workgroup API tokens).
    # The encryption key is a Fernet key that encrypts the stored tokens. In
    # Azure it comes from an App Setting referencing a Key Vault secret. Without
    # it the integration reports itself as unavailable. To rotate, put the new
    # key first followed by the old one, comma-separated ("new,old"); tokens are
    # re-encrypted with the new key as they're used, then the old key can go.
    # The API URL must be https://.
    CHEMINVENTORY_ENCRYPTION_KEY = os.getenv("CHEMINVENTORY_ENCRYPTION_KEY", "")
    CHEMINVENTORY_API_URL = os.getenv(
        "CHEMINVENTORY_API_URL", "https://app.cheminventory.net/api"
    )

    # Whether creating workbooks, reactions and COSHH forms needs Active
    # membership of the institution they belong to (docs/institutions-plan.md
    # §3.4). Turn it on only once the membership backfill has been verified in
    # production: until then someone without a membership row would be locked out.
    INSTITUTION_MEMBERSHIP_REQUIRED = (
        os.getenv("INSTITUTION_MEMBERSHIP_REQUIRED", "false").lower() == "true"
    )

    # config for vite, used for react
    VITE_DEV_SERVER = (
        os.getenv("VITE_DEV_SERVER", "false").lower() == "true"
    )  # assume in prod unless specified
    VITE_DEV_SERVER_URL = os.getenv("REACT_APP_URL", "http://localhost:8000/spa")


class TestConfig(BaseConfig):
    TESTING = True
    DEBUG = True
    LIVESERVER_PORT = 8943
    LOGIN_DISABLED = False
    # load_dotenv() lets a local .env reach this class through BaseConfig, so
    # pin the dev-only settings that would break the tests:
    # - SERVER_NAME: the e2e server runs on 127.0.0.1 at a random port, and a
    #   SERVER_NAME that does not match makes Flask return 404 for every page.
    # - VITE_DEV_SERVER: pages would load scripts from the Vite dev server, not
    #   the built bundle, and render blank when it is not running.
    SERVER_NAME = None
    VITE_DEV_SERVER = False
    # The test fixtures call db.drop_all(), which drops the tables of every bind
    # below. None of them may default to a database the app itself uses (see
    # DevConfig): each defaults to the testdb container or a test-only file.
    SQLALCHEMY_DATABASE_URI = os.getenv(
        "TEST_DATABASE_URL",
        "postgresql://postgres:postgres@localhost:5433/ai4greentest",
    )
    SQLALCHEMY_BINDS = {
        "update": "sqlite:///temp_update_test.sqlite",
        # the audit log table shares the test database, as in CI
        "audit_log": os.getenv(
            "TEST_AUDIT_LOG_DATABASE_URL",
            "postgresql://postgres:postgres@localhost:5433/ai4greentest",
        ),
    }


class DevConfig(BaseConfig):
    TESTING = False
    DEBUG = True


class DeploymentConfig(BaseConfig):
    TESTING = False
    DEBUG = False
    AZURE_BLOB_SERVICE_URL = os.getenv(
        "AZURE_BLOB_SERVICE_URL", "ai4greenreservestorage"
    )

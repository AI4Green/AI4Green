import os

from dotenv import load_dotenv

# Load environment variables from a .env file if present
load_dotenv()

# message queue config
# defaults to local Azurite
QUEUE_CONNECTION_STRING = os.getenv(
    "QUEUE_CONNECTION_STRING",
    "DefaultEndpointsProtocol=http;"
    "AccountName=devstoreaccount1;"
    "AccountKey=Eby8vdM02xNOcqFlqUwJPLlmEtlCDXJ1OUzFT50uSRZ6IFsuFq2UVErCz4I6tq/K1SZFPTOtr/KBHBeksoGMGw==;"
    "QueueEndpoint=http://127.0.0.1:10001/devstoreaccount1;",
)
CONSUME_TOPIC = os.getenv("CONSUME_TOPIC", "reaction-editing-history-raw")
PRODUCE_TOPIC = os.getenv("PRODUCE_TOPIC", "reaction-editing-history")

# Polling config
POLL_INTERVAL_MINS = int(os.getenv("POLL_INTERVAL_MINS", 60))
POLL_DURATION_SEC = int(os.getenv("POLL_DURATION_SEC", 60))

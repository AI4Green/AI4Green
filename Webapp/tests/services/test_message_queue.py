"""
Tests for the Azure Queue Storage producer: a queue that can't be reached is
logged, not raised, because callers have already saved their changes.
"""

import logging

import pytest
from flask import Flask
from pytest_mock import MockFixture

from sources.services.message_queue.producers import AzureQueueProducer


def _producer(mocker: MockFixture):
    """An AzureQueueProducer whose service client is a mock."""
    service = mocker.MagicMock()
    mocker.patch(
        "sources.services.message_queue.producers.QueueServiceClient"
    ).from_connection_string.return_value = service
    return AzureQueueProducer("connection string"), service


def test_sends_to_an_existing_queue(app: Flask, mocker: MockFixture):
    producer, service = _producer(mocker)
    service.list_queues.return_value = [{"name": "some-history"}]
    with app.app_context():
        producer.send("some-history", "message")
    client = service.get_queue_client.return_value
    client.create_queue.assert_not_called()
    client.send_message.assert_called_once_with("message")


def test_creates_a_missing_queue(app: Flask, mocker: MockFixture):
    producer, service = _producer(mocker)
    service.list_queues.return_value = []
    with app.app_context():
        producer.send("some-history", "message")
    client = service.get_queue_client.return_value
    client.create_queue.assert_called_once()
    client.send_message.assert_called_once_with("message")


@pytest.mark.parametrize("failing", ["list_queues", "create_queue", "send_message"])
def test_an_unreachable_queue_is_logged_not_raised(
    app: Flask, mocker: MockFixture, caplog: pytest.LogCaptureFixture, failing: str
):
    producer, service = _producer(mocker)
    service.list_queues.return_value = []
    client = service.get_queue_client.return_value
    target = service if failing == "list_queues" else client
    getattr(target, failing).side_effect = ConnectionError("queue unreachable")

    with app.app_context(), caplog.at_level(logging.ERROR):
        producer.send("some-history", "message")

    assert "Could not send a message to the 'some-history' queue: message" in (
        caplog.text
    )
    assert "queue unreachable" in caplog.text


@pytest.mark.parametrize("topic, msg", [(None, "message"), ("some-history", None)])
def test_a_topic_and_message_are_required(
    app: Flask, mocker: MockFixture, topic, msg
):
    producer, _ = _producer(mocker)
    with app.app_context(), pytest.raises(ValueError):
        producer.send(topic, msg)

"""Page object for the reaction method card on a reaction's page."""

import re
from contextlib import contextmanager
from typing import Iterator

from e2e.pages.base_page import BasePage
from playwright.sync_api import Locator, Page

# the method card saves 800 ms after the last change; allow time for the request
SAVE_TIMEOUT_MS = 10_000


class MethodSection(BasePage):
    """
    The React method card in the reaction page's "Reaction Notes" section:
    setup, conditions, order of addition and the procedure text.
    """

    def __init__(self, page: Page) -> None:
        """
        Args:
            page: The Playwright page to drive.
        """
        super().__init__(page)
        self.root = page.locator("#reaction-methods-list")

    def open(self) -> None:
        """Expand the collapsed "Reaction Notes" section, which holds the card."""
        self.page.get_by_role("button", name="Reaction Notes").click()
        self.root.get_by_label("Vessel", exact=True).wait_for()

    @property
    def procedure(self) -> Locator:
        """The procedure text preview."""
        return self.root.get_by_role("region", name="Procedure")

    @contextmanager
    def _saving_setup(self) -> Iterator[None]:
        """Wait for the setup autosave that the wrapped action triggers, and check it worked."""
        with self.page.expect_response(
            lambda response: re.search(r"/api/methods/.+/setup$", response.url)
            is not None
            and response.request.method == "PUT",
            timeout=SAVE_TIMEOUT_MS,
        ) as save:
            yield
        assert save.value.ok, f"Setup save failed with status {save.value.status}"

    def select_and_wait_for_save(self, label: str, option: str) -> None:
        """
        Choose an option in one of the setup or condition dropdowns and wait for
        the autosave.

        Args:
            label: The dropdown's label, e.g. "Vessel".
            option: The option to choose, e.g. "Round-bottom flask".
        """
        with self._saving_setup():
            self.root.get_by_label(label, exact=True).select_option(option)

    def fill_and_wait_for_save(self, label: str, value: str) -> None:
        """
        Type into one of the setup or condition fields and wait for the autosave.

        Args:
            label: The field's label, e.g. "Temperature".
            value: Text to enter.
        """
        with self._saving_setup():
            self.root.get_by_label(label, exact=True).fill(value)

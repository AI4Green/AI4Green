"""Page object for the create workgroup form."""

from e2e.pages.base_page import BasePage
from playwright.sync_api import Locator


class CreateWorkgroupPage(BasePage):
    """The form at /create_workgroup, where a user requests a workgroup."""

    @property
    def institution(self) -> Locator:
        """The institution dropdown: the workgroup belongs to the one chosen."""
        return self.page.locator("#institution")

    def request(self, name: str, reason: str) -> None:
        """
        Fill in and submit the form, keeping the institution already chosen.

        The inputs have no <label> elements in the template, so they are found by id.

        Args:
            name: Workgroup name, at least 4 characters.
            reason: Why the workgroup is needed.
        """
        self.page.locator("#workgroup").fill(name)
        self.page.locator("#info").fill(reason)
        self.page.get_by_role("button", name="Create Workgroup").click()

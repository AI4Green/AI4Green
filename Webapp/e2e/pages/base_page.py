"""Parts of the page that every AI4Green page shares: the navbar and flash messages."""

from playwright.sync_api import Locator, Page


class BasePage:
    """Shared navbar and flash message behaviour."""

    def __init__(self, page: Page) -> None:
        """
        Args:
            page: The Playwright page to drive.
        """
        self.page = page

    def flash_message(self, text: str) -> Locator:
        """
        Find a flashed alert containing the given text.

        Args:
            text: Text the alert should contain.

        Returns:
            Locator for the matching alert.
        """
        return self.page.get_by_role("alert").filter(has_text=text)

    def toast(self, text: str) -> Locator:
        """
        Find a React (Chakra UI) toast containing the given text.

        Chakra toasts are live regions with role "status", not alerts.

        Args:
            text: Text the toast should contain.

        Returns:
            Locator for the matching toast.
        """
        return self.page.get_by_role("status").filter(has_text=text)

    @property
    def login_link(self) -> Locator:
        """The navbar "Log in" link, shown only to logged-out users."""
        return self.page.get_by_role("link", name="Log in")

    def logout(self) -> None:
        """Open the user menu in the navbar and click Logout."""
        self.page.locator("#user-dropdown").click()
        self.page.get_by_role("link", name="Logout").click()

    def workgroup_path(self, workgroup: str) -> str:
        """
        The path of a workgroup's page, which is found by the workgroup's id.

        Reads it from the navbar's Workgroup menu on the home page, so the
        logged-in user must belong to the workgroup.

        Args:
            workgroup: Name of the workgroup.

        Returns:
            The path, e.g. "/workgroup/3".
        """
        self.page.goto("/home")
        # the menu is closed, so find the link by its text rather than its role
        link = self.page.locator("[aria-labelledby=workgroup-dropdown]").get_by_text(
            workgroup, exact=True
        )
        return link.get_attribute("href")

    def workgroup_id(self, workgroup: str) -> int:
        """
        A workgroup's id, read from its page's path (see workgroup_path).

        Args:
            workgroup: Name of the workgroup.

        Returns:
            The id.
        """
        return int(self.workgroup_path(workgroup).rsplit("/", 1)[1])

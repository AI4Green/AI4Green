"""
Page objects for institutions in the React app: the Institutions page, where
users search for institutions, ask to join one or request a new one, and an
institution's own page, where its Admins manage members and approve
workgroups, the page where Site Admins manage every institution, and a
workgroup's transfer page, where it is moved to another institution.
"""

from e2e.pages.base_page import BasePage
from playwright.sync_api import Locator


class InstitutionsPage(BasePage):
    """Join or request an institution, at /spa/institutions."""

    PATH = "/spa/institutions"

    def goto(self) -> None:
        """Open the Institutions page."""
        self.page.goto(self.PATH)

    @property
    def request_dialog(self) -> Locator:
        """The "Request an institution" modal."""
        return self.page.get_by_role("dialog", name="Request an institution")

    def request_institution(self, name: str, description: str = "") -> None:
        """
        Request a new institution through the modal.

        Args:
            name: The institution's name.
            description: What it is.
        """
        self.page.get_by_role("button", name="Request an institution").click()
        self.request_dialog.get_by_label("Institution name").fill(name)
        if description:
            self.request_dialog.get_by_label("Description").fill(description)
        self.request_dialog.get_by_role("button", name="Request").click()

    def search(self, text: str) -> None:
        """
        Filter the institutions list.

        Args:
            text: Text to search for.
        """
        self.page.get_by_placeholder("Search institutions").fill(text)

    def row(self, name: str) -> Locator:
        """
        Find an institution's row in the list.

        Args:
            name: The institution's name.

        Returns:
            Locator for the row.
        """
        return self.page.get_by_role("row").filter(has_text=name)

    def request_to_join(self, name: str) -> None:
        """
        Ask to join an institution from its row.

        Args:
            name: The institution's name.
        """
        self.page.get_by_role("button", name=f"Request to join {name}").click()

    def open(self, name: str) -> "InstitutionPage":
        """
        Open an institution's page from its row.

        Args:
            name: The institution's name.

        Returns:
            The institution's page.
        """
        self.row(name).get_by_text(name, exact=True).click()
        return InstitutionPage(self.page)


class InstitutionPage(BasePage):
    """One institution's page: details, members, workgroups and requests."""

    def heading(self, name: str) -> Locator:
        """The institution's name as the page heading."""
        return self.page.get_by_role("heading", name=name)

    @property
    def members(self) -> Locator:
        """The members table."""
        return self.page.get_by_role("table", name="Members")

    @property
    def requests(self) -> Locator:
        """The requests-to-join table, shown to Admins."""
        return self.page.get_by_role("table", name="Requests to join")

    def approve(self, fullname: str) -> None:
        """
        Approve someone's request to join.

        Args:
            fullname: Their full name.
        """
        self.page.get_by_role("button", name=f"Approve {fullname}").click()

    def role_of(self, fullname: str) -> Locator:
        """
        The role dropdown for a member, shown to Admins.

        Args:
            fullname: The member's full name.

        Returns:
            Locator for the dropdown.
        """
        return self.page.get_by_label(f"Role of {fullname}")

    @property
    def workgroup_requests(self) -> Locator:
        """The table of workgroups waiting for approval, shown to Admins."""
        return self.page.get_by_role("table", name="Workgroup requests")

    def approve_workgroup(self, name: str) -> None:
        """
        Approve a request for a new workgroup.

        Args:
            name: The workgroup's name.
        """
        self.page.get_by_role("button", name=f"Approve workgroup {name}").click()

    @property
    def workgroups(self) -> Locator:
        """The list of the institution's workgroups."""
        return self.page.get_by_role("list", name="Workgroups")

    def request_workgroup(self) -> None:
        """Follow the link to request a workgroup in this institution."""
        self.page.get_by_role("link", name="Request a workgroup").click()

    @property
    def transfers(self) -> Locator:
        """The table of workgroups waiting to move in or out, shown to Admins."""
        return self.page.get_by_role("table", name="Workgroup transfers")

    def approve_transfer(self, workgroup: str) -> None:
        """
        Approve moving a workgroup into or out of the institution.

        Args:
            workgroup: The workgroup's name.
        """
        self.transfers.get_by_role("button", name=f"Approve moving {workgroup}").click()


class ManageInstitutionsPage(BasePage):
    """Site Admins manage every institution, at /spa/institutions/manage."""

    PATH = "/spa/institutions/manage"

    def goto(self) -> None:
        """Open the page."""
        self.page.goto(self.PATH)

    def row(self, name: str) -> Locator:
        """
        Find an institution's row.

        Args:
            name: The institution's name.

        Returns:
            Locator for the row.
        """
        return self.page.get_by_role("row").filter(has_text=name)

    def act(self, name: str, action: str) -> None:
        """
        Choose an action from an institution's Actions menu.

        Args:
            name: The institution's name.
            action: The menu item, e.g. "Approve".
        """
        self.row(name).get_by_role("button", name="Actions").click()
        self.page.get_by_role("menuitem", name=action).click()


class WorkgroupTransferPage(BasePage):
    """Move a workgroup to another institution, at /spa/workgroups/<id>/transfer."""

    def heading(self, workgroup: str) -> Locator:
        """The page heading."""
        return self.page.get_by_role("heading", name=f"Move {workgroup}")

    def start(self, institution: str) -> None:
        """
        Choose the institution to move to and start the transfer.

        Args:
            institution: The target institution's name.
        """
        self.page.get_by_label("Institution", exact=True).select_option(
            label=institution
        )
        self.page.get_by_role("button", name="Start transfer").click()

    def transfer_to(self, institution: str) -> Locator:
        """A transfer to an institution, with its status and approvals."""
        return self.page.get_by_label(f"Transfer to {institution}")

    def approve(self, workgroup: str) -> None:
        """
        Approve the pending transfer.

        Args:
            workgroup: The workgroup's name.
        """
        self.page.get_by_role("button", name=f"Approve moving {workgroup}").click()

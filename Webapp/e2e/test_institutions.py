"""
Journeys: a user requests an institution, a Site Admin approves it, a colleague
asks to join and the new institution's Admin lets them in. The colleague then
requests a workgroup there, which the Admin approves before the colleague can
make a workbook and a reaction in it. Finally the colleague moves the workgroup
to the Default Institution, which the institution's Admin and a Site Admin
approve.

A Site Admin approves the institution on Manage institutions.
"""

import re
from typing import Callable

from e2e.pages.base_page import BasePage
from e2e.pages.create_workbook_page import CreateWorkbookPage
from e2e.pages.create_workgroup_page import CreateWorkgroupPage
from e2e.pages.institutions_pages import (
    InstitutionsPage,
    ManageInstitutionsPage,
    WorkgroupTransferPage,
)
from e2e.pages.reaction_constructor_page import ReactionConstructorPage
from e2e.pages.reaction_list_page import ReactionListPage
from e2e.seed_data import (
    INSTITUTION_COLLEAGUE_FULLNAME,
    INSTITUTION_COLLEAGUE_USERNAME,
    INSTITUTION_REQUESTER_FULLNAME,
    INSTITUTION_REQUESTER_USERNAME,
    ROLE_USER_PASSWORD,
    SITE_ADMIN_USERNAME,
)
from playwright.sync_api import Page, expect

INSTITUTION = "E2E University of Testing"
WORKGROUP = "E2E Testing Lab"
WORKBOOK = "E2E Testing Book"
REACTION = "E2E Testing Reaction"
DEFAULT_INSTITUTION = "Default Institution"


def _approve_as_site_admin(log_in_as: Callable[[str, str], Page], name: str) -> None:
    """A Site Admin approves the Pending institution on Manage institutions."""
    page = log_in_as(SITE_ADMIN_USERNAME, ROLE_USER_PASSWORD)
    manage = ManageInstitutionsPage(page)
    manage.goto()
    expect(manage.row(name)).to_contain_text("Pending")
    manage.act(name, "Approve")
    expect(manage.toast(f"{name} has been approved")).to_be_visible()
    expect(manage.row(name)).to_contain_text("Active")
    expect(manage.row(name)).to_contain_text(INSTITUTION_REQUESTER_FULLNAME)


def test_request_approve_and_join_an_institution(
    log_in_as: Callable[[str, str], Page],
) -> None:
    """
    The whole journey, from requesting an institution to a colleague joining it
    and making a reaction in a workgroup there.
    """
    # a user requests an institution, which waits for a Site Admin
    requester = log_in_as(INSTITUTION_REQUESTER_USERNAME, ROLE_USER_PASSWORD)
    institutions = InstitutionsPage(requester)
    institutions.goto()
    institutions.request_institution(INSTITUTION, description="Chemistry")
    expect(institutions.toast("Institution requested")).to_be_visible()
    expect(institutions.row(INSTITUTION)).to_contain_text("Awaiting approval")

    _approve_as_site_admin(log_in_as, INSTITUTION)

    # a colleague finds it and asks to join
    colleague = log_in_as(INSTITUTION_COLLEAGUE_USERNAME, ROLE_USER_PASSWORD)
    colleague_view = InstitutionsPage(colleague)
    colleague_view.goto()
    colleague_view.search("University of Testing")
    colleague_view.request_to_join(INSTITUTION)
    expect(colleague_view.toast("Request sent")).to_be_visible()
    expect(colleague_view.row(INSTITUTION)).to_contain_text("Request sent")

    # the requester, now its Admin, lets them in
    institutions.goto()
    expect(institutions.row(INSTITUTION)).to_contain_text("Admin")
    institution_page = institutions.open(INSTITUTION)
    expect(institution_page.heading(INSTITUTION)).to_be_visible()
    expect(institution_page.requests).to_contain_text(INSTITUTION_COLLEAGUE_FULLNAME)
    institution_page.approve(INSTITUTION_COLLEAGUE_FULLNAME)
    expect(institution_page.toast("has joined")).to_be_visible()
    expect(institution_page.members).to_contain_text(INSTITUTION_COLLEAGUE_FULLNAME)
    expect(institution_page.role_of(INSTITUTION_COLLEAGUE_FULLNAME)).to_have_value(
        "Member"
    )

    # the colleague is a member and sees who else is
    colleague_view.goto()
    colleague_page = colleague_view.open(INSTITUTION)
    expect(colleague_page.members).to_contain_text(INSTITUTION_REQUESTER_FULLNAME)
    expect(colleague_page.members).to_contain_text(INSTITUTION_COLLEAGUE_FULLNAME)

    # the colleague requests a workgroup in the institution
    colleague_page.request_workgroup()
    create_workgroup = CreateWorkgroupPage(colleague)
    expect(create_workgroup.institution.locator("option:checked")).to_have_text(
        INSTITUTION
    )
    create_workgroup.request(WORKGROUP, reason="Testing chemistry")
    expect(create_workgroup.flash_message(f"an Admin of {INSTITUTION}")).to_be_visible()

    # until it is approved, it can't hold workbooks
    create_workbook = CreateWorkbookPage(colleague)
    create_workbook.goto(WORKGROUP)
    expect(create_workbook.flash_message("is awaiting approval")).to_be_visible()

    # the institution's Admin approves it
    institutions.goto()
    institution_page = institutions.open(INSTITUTION)
    expect(institution_page.workgroup_requests).to_contain_text(WORKGROUP)
    institution_page.approve_workgroup(WORKGROUP)
    expect(institution_page.toast(f"{WORKGROUP} has been approved")).to_be_visible()
    expect(institution_page.workgroups).to_contain_text(WORKGROUP)
    expect(institution_page.workgroups).not_to_contain_text("Awaiting approval")

    # and the colleague makes a workbook and a reaction in it
    create_workbook.goto(WORKGROUP)
    create_workbook.create(name=WORKBOOK, abbreviation="ETB")
    expect(create_workbook.flash_message("Workbook has been created!")).to_be_visible()
    reaction_list = ReactionListPage(colleague)
    reaction_list.goto(WORKGROUP, WORKBOOK)
    reaction_list.create_reaction(REACTION)
    expect(colleague).to_have_url(re.compile(r"/sketcher/"))
    expect(ReactionConstructorPage(colleague).heading).to_contain_text(REACTION)

    # the colleague, its PI, starts moving the workgroup to the Default
    # Institution from Manage Workgroup
    colleague.goto(BasePage(colleague).workgroup_path(WORKGROUP))
    colleague.locator("#manage-workgroup").click()
    colleague.locator("#transfer-workgroup").click()
    transfer_page = WorkgroupTransferPage(colleague)
    expect(transfer_page.heading(WORKGROUP)).to_be_visible()
    transfer_page.start(DEFAULT_INSTITUTION)
    expect(transfer_page.toast(f"Transfer of {WORKGROUP} started")).to_be_visible()
    expect(transfer_page.transfer_to(DEFAULT_INSTITUTION)).to_contain_text(
        "Waiting for approval"
    )

    # the institution's Admin approves it on the institution page
    institutions.goto()
    institution_page = institutions.open(INSTITUTION)
    expect(institution_page.transfers).to_contain_text(WORKGROUP)
    institution_page.approve_transfer(WORKGROUP)
    expect(institution_page.toast(f"approved moving {WORKGROUP}")).to_be_visible()

    # a Site Admin approves for the Default Institution, which moves it
    site_admin = log_in_as(SITE_ADMIN_USERNAME, ROLE_USER_PASSWORD)
    site_admin.goto(colleague.url)
    site_admin_view = WorkgroupTransferPage(site_admin)
    site_admin_view.approve(WORKGROUP)
    expect(site_admin_view.transfer_to(DEFAULT_INSTITUTION)).to_contain_text(
        "Completed"
    )
    expect(site_admin.get_by_text(f"Belongs to {DEFAULT_INSTITUTION}")).to_be_visible()


def test_user_menu_leads_to_institutions(logged_in_page: Page) -> None:
    """The user menu's Institutions item opens the Institutions page."""
    logged_in_page.goto("/home")
    logged_in_page.locator("#user-dropdown").click()
    logged_in_page.locator("#institutions").click()
    expect(logged_in_page).to_have_url(re.compile(r"/spa/institutions$"))
    expect(
        logged_in_page.get_by_role("heading", name="Institutions", exact=True)
    ).to_be_visible()


def test_manage_account_links_to_institutions(logged_in_page: Page) -> None:
    """Manage Account offers to join or request an institution."""
    logged_in_page.goto("/manage_account")
    logged_in_page.get_by_role("link", name="Join or request an institution").click()
    expect(
        logged_in_page.get_by_role("heading", name="Institutions", exact=True)
    ).to_be_visible()

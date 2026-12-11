"""
Journeys: a user requests an institution, a Site Admin approves it, a colleague
asks to join and the new institution's Admin lets them in.

There is no Site Admin screen for institution requests yet (it comes with the
admin dashboard), so the Site Admin approves through the API from their logged
in browser session. Creating a workgroup and reaction in the institution is
added once workgroups can be requested in an institution.
"""

import re
from typing import Callable

from e2e.pages.institutions_pages import InstitutionsPage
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


def _approve_as_site_admin(log_in_as: Callable[[str, str], Page], name: str) -> None:
    """A Site Admin approves the Pending institution with this name."""
    page = log_in_as(SITE_ADMIN_USERNAME, ROLE_USER_PASSWORD)
    pending = page.request.get("/api/institutions/?status=PENDING")
    assert pending.ok, pending.text()
    (institution,) = [i for i in pending.json() if i["name"] == name]
    response = page.request.post(
        f"/api/institutions/{institution['id']}/approve", data={}
    )
    assert response.ok, response.text()


def test_request_approve_and_join_an_institution(
    log_in_as: Callable[[str, str], Page],
) -> None:
    """The whole journey, from requesting an institution to a colleague joining it."""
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

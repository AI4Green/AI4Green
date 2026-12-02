"""
Journey: a user records how a reaction is set up and run on the reaction page,
sees it written out as procedure text, and finds it as they left it when the
reaction is reopened.

A new reaction has an empty reaction table, so the order of addition isn't
covered here; the API tests (tests/services/test_reaction_method.py) cover it.
"""

from e2e.pages.method_section import MethodSection
from e2e.pages.reaction_constructor_page import ReactionConstructorPage
from e2e.pages.reaction_list_page import ReactionListPage
from e2e.seed_data import TEST_WORKBOOK, TEST_WORKGROUP
from playwright.sync_api import Page, expect


def test_user_records_setup_and_conditions(logged_in_page: Page) -> None:
    """
    A user picks a vessel, an atmosphere and a temperature. Each saves itself,
    the procedure text follows, and everything is still there after a reload.
    """
    reaction_list = ReactionListPage(logged_in_page)
    reaction_list.goto(TEST_WORKGROUP, TEST_WORKBOOK)
    reaction_list.create_reaction("E2E Reaction With Method")
    expect(ReactionConstructorPage(logged_in_page).heading).to_contain_text(
        "E2E Reaction With Method"
    )
    method = MethodSection(logged_in_page)
    method.open()
    expect(
        method.root.get_by_text("Add reactants, reagents and solvents")
    ).to_be_visible()

    method.select_and_wait_for_save("Vessel", "Round-bottom flask")
    method.select_and_wait_for_save("Atmosphere", "Nitrogen")
    method.fill_and_wait_for_save("Temperature", "0")

    expect(method.procedure).to_contain_text(
        "The reaction mixture was stirred at 0 °C."
    )

    logged_in_page.reload()
    method.open()
    expect(method.root.get_by_label("Vessel", exact=True)).to_have_value(
        "ROUND_BOTTOM_FLASK"
    )
    expect(method.root.get_by_label("Atmosphere", exact=True)).to_have_value("NITROGEN")
    expect(method.root.get_by_label("Temperature", exact=True)).to_have_value("0")

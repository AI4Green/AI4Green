"""Tests for drawing structures as SVG (services.structure_image)."""

import pytest
from sources.services.structure_image import MAX_SMILES_LENGTH, smiles_to_svg


def test_draws_a_structure():
    """A valid SMILES gives an SVG document of the requested size."""
    svg = smiles_to_svg("c1ccccc1C(=O)O", 200, 150)
    assert svg is not None
    assert svg.lstrip().startswith("<?xml") or svg.lstrip().startswith("<svg")
    assert "width='200px'" in svg and "height='150px'" in svg


@pytest.mark.parametrize(
    "smiles",
    [
        None,
        "",
        "   ",
        "thisIsDefinitelyNotASmilesString",
        "C" * (MAX_SMILES_LENGTH + 1),
    ],
)
def test_returns_none_for_structures_it_cannot_draw(smiles):
    """Missing, unparseable or overlong SMILES give None rather than an error."""
    assert smiles_to_svg(smiles) is None

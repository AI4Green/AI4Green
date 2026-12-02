"""
Draws 2D chemical structures as SVG images with RDKit.

The inventory uses these for its structure previews. The front end loads them
with an <img> tag, so even if an SVG did contain script, the browser wouldn't
run it.

This module has no database or Flask dependencies, so callers decide which
structures the user is allowed to see.
"""

from functools import lru_cache
from typing import Optional

from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

DEFAULT_WIDTH = 280
DEFAULT_HEIGHT = 200
# Longest SMILES that will be drawn. Far beyond any real molecule, and stops a
# huge string being parsed.
MAX_SMILES_LENGTH = 5000
# How many drawn structures to keep, since the same compounds are drawn often
DRAWING_CACHE_SIZE = 1024


@lru_cache(maxsize=DRAWING_CACHE_SIZE)
def smiles_to_svg(
    smiles: Optional[str], width: int = DEFAULT_WIDTH, height: int = DEFAULT_HEIGHT
) -> Optional[str]:
    """
    Draws a structure as an SVG image with a transparent background.

    Args:
        smiles: The structure's SMILES string.
        width: The image width in pixels.
        height: The image height in pixels.

    Returns:
        The SVG document, or None if the SMILES is missing, too long or can't
        be parsed.
    """
    if not smiles or not smiles.strip() or len(smiles) > MAX_SMILES_LENGTH:
        return None
    molecule = Chem.MolFromSmiles(smiles.strip())
    if molecule is None or molecule.GetNumAtoms() == 0:
        return None

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = False
    options.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, molecule)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()

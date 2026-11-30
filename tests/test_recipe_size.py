"""Fail if a Singularity recipe is too large for Wave to accept.

Wave refuses a container file over 10000 bytes:

    Wave invalid response: [400] {"message":"Container file size exceeds the
    maximum allowed size of 10000 bytes"}

A 9533-byte genesis-cg.def was refused, and 9533 base64-encodes to 12712 bytes,
so the limit is very likely applied to the ENCODED payload and the raw budget is
about 7500 bytes. That is inferred from one observation, not read out of Wave's
source, which is why the threshold here is stricter than the inference.

Kept separate from tests/test_build_containers.py on purpose: that file is a
verbatim copy of the reference implementation at fengplab/PTM, and adding a
local test to it would start a divergence that has to be re-reviewed every time
the reference changes.
"""
import base64
import glob
import os

import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RECIPES = sorted(glob.glob(os.path.join(REPO, ".singularity", "recipes", "*.def")))

# Wave's stated limit, and the margin this suite holds to. The margin exists
# because the limit is applied to something at least as large as the file, and
# a recipe that is only just inside it would be broken by one added comment.
WAVE_LIMIT = 10000
MAX_ENCODED = 9000


def test_there_are_recipes():
    """A glob that silently matches nothing would make every test below pass."""
    assert RECIPES, ".singularity/recipes/*.def matched nothing"


@pytest.mark.parametrize("path", RECIPES, ids=lambda p: os.path.basename(p))
def test_recipe_fits_waves_limit(path):
    raw = open(path, "rb").read()
    encoded = len(base64.b64encode(raw))
    assert encoded <= MAX_ENCODED, (
        "%s is %d bytes, %d base64-encoded, over the %d-byte margin for "
        "Wave's %d-byte limit. Move explanation into the companion .md beside "
        "the recipe rather than trimming anything the build needs."
        % (os.path.basename(path), len(raw), encoded, MAX_ENCODED, WAVE_LIMIT)
    )

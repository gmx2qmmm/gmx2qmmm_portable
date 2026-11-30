import numpy as np
import pytest

from gmx2qmmm.generators._helper import (
    _flatten, filter_xyzq, mask_atoms, normalized_vector,
    get_coordinates_linkatoms_angstrom,
)

LINK_SCALEFAC_DEFAULT = 0.71290813568205

# Simplistic chain-like molecule:
#
#      1 -- 2 -- 3 -- 4 -- 5
#
CHAIN_CONN = [[1, 2], [2, 3], [3, 4], [4, 5]]
CHAIN_XYZQ = np.array([[0.0, 0, 0, -0.1],
                       [1.5, 0, 0,  0.2],
                       [3.0, 0, 0, -0.3],
                       [4.5, 0, 0,  0.4],
                       [6.0, 0, 0, -0.5]])

CHAIN_XYZQ_LIST = [[0.0, 0, 0, -0.1],
                   [1.5, 0, 0,  0.2],
                   [3.0, 0, 0, -0.3],
                   [4.5, 0, 0,  0.4],
                   [6.0, 0, 0, -0.5]]


# Branched molecule:
#
#           3
#           |
#      1 -- 2 -- 4 -- 5 -- 6 -- 8 
#                          |
#                          7
BRANCHED_CONN = [[1, 2], [2, 3, 4], [4, 5], [5, 6], [6, 7, 8]]
BRANCHED_XYZQ = np.array([[-1.0,  0.0,  0.0,  0.1],
                          [ 0.0,  0.0,  0.0, -0.2],
                          [ 0.0,  1.0,  0.0,  0.3],
                          [ 1.0,  0.0,  0.0, -0.4],
                          [ 2.0,  0.0,  0.0,  0.5],
                          [ 3.0,  0.0,  0.0, -0.6],
                          [ 3.0, -1.0,  0.0,  0.7],
                          [ 4.0,  0.0,  0.0, -0.8]])


def test_flatten_nested():
    """Tests flattening nested lists."""
    assert list(_flatten([1, [2, [3, 4]], (5,)])) == [1, 2, 3, 4, 5]


def test_flatten_strings():
    """Tests flattening lists of strings."""
    assert list(_flatten(["hello", ["there"]])) == ["hello", "there"]
    assert list(_flatten([["master"], "kenobi"])) == ["master", "kenobi"]


def test_normalized_vector():
    """Tests vector normalization."""
    assert np.allclose(normalized_vector([3.0, 0.0, 4.0]), [0.6, 0.0, 0.8])
    assert np.allclose(normalized_vector([1.5, -2.2, 3.0, -0.2]), [0.37348578, -0.54777915,  0.74697157, -0.0497981])


def test_filter_xyzq_numpy():
    """Tests filtering numpy arrays."""
    assert np.allclose(filter_xyzq(CHAIN_XYZQ, [2, 4]), CHAIN_XYZQ[[1, 3]])
    assert np.allclose(filter_xyzq(CHAIN_XYZQ, [2], charges=False), [[1.5, 0, 0]])
    assert np.allclose(filter_xyzq(CHAIN_XYZQ, [2], coordinates=False), [[0.2]])


def test_filter_xyzq_list():
    """Tests filtering lists."""
    assert np.allclose(filter_xyzq(CHAIN_XYZQ_LIST, [2, 4]), [CHAIN_XYZQ_LIST[1], CHAIN_XYZQ_LIST[3]])
    assert np.allclose(filter_xyzq(CHAIN_XYZQ_LIST, [2], charges=False), [[1.5, 0, 0]])
    assert np.allclose(filter_xyzq(CHAIN_XYZQ_LIST, [2], coordinates=False), [[0.2]])


def test_mask_atoms():
    """Tests masking (setting to zero) atomic info in an array."""
    forces = np.arange(15, dtype=float).reshape(5, 3)
    masked = mask_atoms(forces, [1, 3])
    assert np.allclose(masked[[0, 2]], forces[[0, 2]])
    assert np.allclose(masked[[1, 3, 4]], 0.0)


S = LINK_SCALEFAC_DEFAULT
@pytest.mark.parametrize("xyzq, conn, qm, m1, prev, expected", [
    (CHAIN_XYZQ,    CHAIN_CONN,    [1, 2], [3],    [],                 [[1.5 + 1.5 * S, 0, 0, S]]),
    (CHAIN_XYZQ,    CHAIN_CONN,    [1, 2], [3],    [[0, 0, 0, 0.5]],   [[2.25, 0, 0, 0.5]]),
    (BRANCHED_XYZQ, BRANCHED_CONN, [4, 5], [2, 6], [],                 [[1 - S, 0, 0, S], [2 + S, 0, 0, S]]),
    (BRANCHED_XYZQ, BRANCHED_CONN, [4, 5], [2, 6], [[0, 0, 0, 0.5], [0, 0, 0, 0.25]],
                                                                       [[0.5, 0, 0, 0.5], [2.25, 0, 0, 0.25]]),
    (CHAIN_XYZQ,    CHAIN_CONN,    [4, 5], [3],    [],                 [[4.5 - 1.5 * S, 0, 0, S]]),
    (CHAIN_XYZQ,    CHAIN_CONN,    [3],    [2, 4], [],                 [[3 - 1.5 * S, 0, 0, S], [3 + 1.5 * S, 0, 0, S]]),
    (BRANCHED_XYZQ, BRANCHED_CONN, [4, 5], [6, 2], [],                 [[2 + S, 0, 0, S], [1 - S, 0, 0, S]]),
    (CHAIN_XYZQ,    CHAIN_CONN,    [1, 2], [5],    [],                 []),
], ids=["chain", "chain-prev", "branched", "branched-prev",
        "chain-qm-at-end", "chain-qm-in-middle", "branched-m1-reversed", "m1-without-qm"])
def test_get_coordinates_linkatoms_angstrom(xyzq, conn, qm, m1, prev, expected):
    """Tests link atom coordinates and scale factors for different QM/M1 setups."""
    link = get_coordinates_linkatoms_angstrom(xyzq, qm, m1, conn, prev)
    np.testing.assert_allclose(link, expected)

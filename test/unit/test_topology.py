import pytest

from gmx2qmmm.generators.topology import GenerateTopology


@pytest.mark.parametrize("excludedata, n_atoms, expected", [
    ([],                             3, []),
    ([[1, 2]],                       2, [[1, 2]]),
    ([[2, 1]],                       2, [[1, 2]]),
    ([[1, 2], [2, 1]],               2, [[1, 2]]),
    ([[1, 2, 3]],                    3, [[1, 2, 3]]),
    ([[2, 1, 3]],                    3, [[1, 2], [2, 3]]),
    ([[4, 5]],                       6, [[4, 5]]),
    ([[3, 1, 4], [1, 3], [2, 2]],    4, [[1, 3], [3, 4]]),
], ids=["empty", "pair", "reversed-pair", "duplicate", "several-partners",
        "split-by-lower-atom", "atoms-without-exclusions", "mixed"])
def test_clean_exclusions(excludedata, n_atoms, expected):
    """Tests merging exclusions into rows. Duplicates, self-pairs and empty rows are dropped."""
    top = GenerateTopology.__new__(GenerateTopology)
    assert top.clean_exclusions(excludedata, n_atoms) == expected


@pytest.mark.parametrize("excludedata, expected", [
    ([],                     []),
    ([[1]],                  []),
    ([[1, 2]],               [[1, 2]]),
    ([[1, 3, 4], [2, 5]],    [[1, 3], [1, 4], [2, 5]]),
    ([["1", "2"]],           [[1, 2]]),
], ids=["empty", "no-partners", "pair", "several-rows", "strings-to-int"])
def test_cleanagain_exclusions(excludedata, expected):
    """Tests splitting exclusion rows into atom pairs."""
    top = GenerateTopology.__new__(GenerateTopology)
    assert top.cleanagain_exclusions(excludedata) == expected

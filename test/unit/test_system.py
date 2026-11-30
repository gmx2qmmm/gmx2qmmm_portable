import pytest

from gmx2qmmm.generators.system import SystemInfo

# Simplistic chain-like molecule:
#
#      1 -- 2 -- 3 -- 4 -- 5
#
CHAIN_CONN = [[1, 2], [2, 3], [3, 4], [4, 5]]

# Branched molecule:
#
#           3
#           |
#      1 -- 2 -- 4 -- 5 -- 6 -- 8
#                          |
#                          7
BRANCHED_CONN = [[1, 2], [2, 3, 4], [4, 5], [5, 6], [6, 7, 8]]


def make_system(conn, qm):
    """Creates SystemInfo without __init__, with only the attributes needed for M1/M2 lookup."""
    my_sys = SystemInfo.__new__(SystemInfo)
    my_sys.list_connectivity_topology = conn
    my_sys.list_atoms_qm = qm
    return my_sys


@pytest.mark.parametrize("conn, atom, expected", [(CHAIN_CONN,   99, []), 
                                                  (CHAIN_CONN,    1, [2]),
                                                  (CHAIN_CONN,    3, [2, 4]),
                                                  (BRANCHED_CONN, 2, [1, 3, 4]),
                                                  (BRANCHED_CONN, 6, [5, 7, 8])])
def test_get_list_atoms_m1qm(conn, atom, expected):
    """Tests finding all bonding partners of an atom."""
    my_sys = make_system(conn, [])
    assert my_sys.get_list_atoms_m1qm(atom) == expected


@pytest.mark.parametrize("conn, qm, expected", [(CHAIN_CONN,    [99],   []),
                                                (CHAIN_CONN,    [1, 2], [3]),
                                                (CHAIN_CONN,    [3],    [2, 4]),
                                                (BRANCHED_CONN, [4, 5], [2, 6])])
def test_get_list_atoms_m1(conn, qm, expected):
    """Tests finding M1 atoms, i.e. MM atoms bonded to QM atoms."""
    my_sys = make_system(conn, qm)
    assert my_sys.get_list_atoms_m1() == expected


@pytest.mark.parametrize("conn, qm, m1, expected", [(CHAIN_CONN,    [99],   [100],   [[]]),
                                                    (CHAIN_CONN,    [1, 2], [3],    [[4]]),
                                                    (CHAIN_CONN,    [3],    [2, 4], [[1], [5]]),
                                                    (BRANCHED_CONN, [4, 5], [2, 6], [[1, 3], [7, 8]])])
def test_get_list_atoms_m2(conn, qm, m1, expected):
    """Tests finding M2 atoms, i.e. MM atoms bonded to each M1 atom."""
    my_sys = make_system(conn, qm)
    my_sys.list_atoms_m1 = m1
    assert my_sys.get_list_atoms_m2() == expected


def test_read_atoms_list(tmp_path):
    """Tests reading an index file (*.ndx)."""
    index_file = tmp_path / "qm.ndx"
    index_file.write_text("[ QM ]\n5 3\n\n1\n")
    assert SystemInfo.__new__(SystemInfo).read_atoms_list(index_file) == [1, 3, 5]


def test_get_list_connectivity(tmp_path):
    """Tests parsing bonds from *.top files."""
    top = tmp_path / "toy.top"
    top.write_text("[ moleculetype ]\n"
                   #"; name nrexcl\n"
                   "TOY 3\n"
                   "\n"
                   "[ bonds ]\n"
                   "1 2 1\n"
                   "3 2 1\n"
                   "2 4 1\n"
                   "\n")
    my_sys = SystemInfo.__new__(SystemInfo)
    assert my_sys.get_list_connectivity(0, "TOY", top) == [[1, 2], [2, 3, 4]]
    assert my_sys.get_list_connectivity(10, "TOY", top) == [[11, 12], [12, 13, 14]]

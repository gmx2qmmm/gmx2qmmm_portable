import numpy as np

from gmx2qmmm.generators.pcf import GeneratePCF
from gmx2qmmm.generators.pcf_from_top import checkformol


def test_write_disp_charges():
    """Tests placing a charge pair along M1--M2 at distances."""
    pcf = GeneratePCF.__new__(GeneratePCF)
    m1 = [0.0, 0.0, 0.0, -0.3]
    m2 = [[2.0, 0.0, 0.0, 0.1], [0.0, 3.0, 0.0, 0.2]]
    # positive dispcharge
    np.testing.assert_allclose(pcf.write_disp_charges(m1, m2, [0.5, 0.0], 1.0),
                               [[2.5, 0.0, 0.0, -0.25], [1.5, 0.0, 0.0, 0.25],
                                [0.0, 3.0, 0.0,  0.0],  [0.0, 3.0, 0.0, 0.0]])
    # negative dispcharge
    np.testing.assert_allclose(pcf.write_disp_charges(m1, m2[:1], [0.5], -1.0),
                               [[1.5, 0.0, 0.0, -0.25], [2.5, 0.0, 0.0, 0.25]])


def test_sum_pcf_tm_nofile():
    """Tests the charge-weighted sum of displacements from a point."""
    pcf = GeneratePCF.__new__(GeneratePCF)
    field = [[1.0, 0.0, 0.0, 0.5], [0.0, 2.0, 0.0, -1.0], ["QM", 0, 0, 0]]
    np.testing.assert_allclose(pcf.sum_pcf_tm_nofile(field, 0, 0, 0), [0.5, -2.0, 0.0])
    np.testing.assert_allclose(pcf.sum_pcf_tm_nofile(field, 1, 0, 0), [1.0, -2.0, 0.0])


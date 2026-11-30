from pathlib import Path
from types import SimpleNamespace

import pytest

from gmx2qmmm.jobs.qm import QM_gaussian

PARAMS = {"jobname": "job", "cores": 4, "memory": 1000, "method": "BP86",
          "basis": "STO-3G", "extra": "none", "charge": 0, "multiplicity": 1}


@pytest.mark.parametrize("step, gjf, chk, oldchk", [(0, "job.gjf",   "job.chk",   "job.chk"),
                                                    (1, "job.1.gjf", "job.1.chk", "job.chk"),
                                                    (2, "job.2.gjf", "job.2.chk", "job.1.chk")])
def test_gaussian_filenames(step, gjf, chk, oldchk):
    """Tests step-dependent names of Gaussian input and checkpoint files."""
    qm = QM_gaussian(PARAMS, SimpleNamespace(int_step_current=step), None, None, Path("/nonexistent"))
    qm.generate_filename()
    assert (qm.str_inputfile_qm.name, qm.chkfile.name, qm.oldchkfile.name) == (gjf, chk, oldchk)


def test_gaussian_header_restart_keywords():
    """Tests that %OLDCHK and guess=read appear in the header only after the first step."""
    qm = QM_gaussian(PARAMS, SimpleNamespace(int_step_current=0), None, None, Path("/nonexistent"))
    qm.generate_filename()
    qm.generate_gaussian_header()
    assert "#P BP86/STO-3G nosymm" in qm.header
    assert "%OLDCHK" not in qm.header and "guess=read" not in qm.header
    assert qm.header.endswith("\n0 1\n")

    qm.system.int_step_current = 1
    qm.generate_filename()
    qm.generate_gaussian_header()
    assert "%OLDCHK=job.chk\n" in qm.header and " guess=read" in qm.header

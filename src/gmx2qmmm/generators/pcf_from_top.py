# encoding: ISO-8859-15

# To change this license header, choose License Headers in Project Properties.
# To change this template file, choose Tools | Templates
# and open the template in the editor.

# This will take a gro and top file, and take the point charges from there.
# THIS IS NOT YET IMPLEMENTED#This list of charges and coordinates will then be trimmed by a set of point charges which then will be concatenated to a charge shift model, like in a QM/MM approach.
# THIS IS NOT YET IMPLEMENTED#The trimming is optional.
# will print output list as x y z charge in Angstrom
# THIS IS NOT YET TRUE#needs input pdb, file containing groups/atoms to trim (format: <number of groups>\n<for each group:><amount of atoms in group>\n<indices of atoms, one per line>
# needs input .gro file, input .top file, PCF output file

__author__ = "jangoetze"
__date__ = "$15-May-2018 17:02:17$"  # during a rain storm

import re
import os
import sys

from gmx2qmmm.types import StrPath


def checkformol(molname: str, inp: StrPath) -> bool:
    '''
    ------------------------------
    EFFECT: \\
    ---------------
    function checks if the molecule (molname) is listed in the topology file
    ------------------------------
    INPUT: \\
    ---------------
    molname: string, name of molecule
    inp: string, name of topology file
    ------------------------------
    RETURN: \\
    ---------------
    correct: -> bool
    ------------------------------
    '''
    with open(inp) as ifile:
        correct = False
        for line in ifile:
            match = re.search(r"^;", line, flags=re.MULTILINE)
            if match:
                continue
            match = re.search(r"^\[\s*moleculetype\s*\]", line, flags=re.MULTILINE)
            if match:
                for line in ifile:
                    match = re.search(r"^;", line, flags=re.MULTILINE)
                    if match:
                        continue
                    else:
                        matchstring = r"^\s*" + re.escape(molname)
                        match = re.search(matchstring, line, flags=re.MULTILINE)
                        if match:
                            correct = True
                        break
            if correct:
                break
    return correct

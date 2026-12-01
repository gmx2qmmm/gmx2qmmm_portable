#   // INITIAL DESCRIPTION //
"""Run Gromacs Calculations"""

#   // MEATDATA //
__author__ = 'Alina Jansen'
__date__ = '2024-09-19'

#   // IMPORTS //

#   Imports Of Existing Libraries
import re
import os
import math
import pathlib
import sqlite3
import sys
import subprocess
import numpy as np

#   Imports From Existing Libraries
from loguru import logger

#   Imports Of Custom Libraries

#   Imports From Custom Libraries
from gmx2qmmm.generators.geometry import read_gmx_structure_header, read_gmx_structure_atoms, read_gmx_box_vectors, write_g96
from gmx2qmmm.generators.pcf import GeneratePCF
from gmx2qmmm.generators.system import SystemInfo
from gmx2qmmm.generators.topology import GenerateTopology

#   // TODOS & NOTES //
#   TODO:
#   NOTE:

#   // CLASS & METHOD DEFINITIONS //
class MM():

    '''
    This Class Performs A Singlepoint Calculation
    '''

    def __init__(
        self,
        input_dict: dict,
        class_system: SystemInfo,
        class_topology: GenerateTopology,
        class_pcf: GeneratePCF,
        work_dir: pathlib.Path,
    ) -> None:
        self.input_dict = input_dict
        self.system = class_system
        self.class_topology_qmmm = class_topology
        self.PCF = class_pcf
        self.work_dir = work_dir

        #   Initialize Gromacs Input
        self.string_structure_gmx_header = read_gmx_structure_header(self.work_dir / self.input_dict['coordinatefile'])
        self.list_structure_gmx_atoms = read_gmx_structure_atoms(self.work_dir / self.input_dict['coordinatefile'])
        self.list_box_vectors_initial = read_gmx_box_vectors(self.work_dir / self.input_dict['coordinatefile'])

        #   Calculate The Maximum Eucledian Distance Between Any Two Atoms And Get New Box Vectors
        array_coordinates_all = self.system.array_xyzq_current[:,:3]
        self.float_distance_max = np.max(np.linalg.norm(array_coordinates_all[np.newaxis, :, :] - array_coordinates_all[:, np.newaxis, :], axis=-1))
        # self.list_box_vectors_large = (np.array(self.list_box_vectors_initial) + 10.0 * self.float_distance_max).tolist()
        self.list_box_vectors_large = self.list_box_vectors_initial

        #   Initialize Gromacs Filenames
        self.mdpname = self.work_dir / (self.input_dict['jobname'] + ".mdp")
        self.groname = self.work_dir / (self.input_dict['jobname'] + ".boxlarge.g96")
        self.ndxname = self.work_dir / (str(self.class_topology_qmmm.qmmm_topology) + ".ndx")
        self.tprname = self.work_dir / (self.input_dict['jobname'] + ".tpr")
        self.trrname = self.work_dir / (self.input_dict['jobname'] + ".trr")
        self.xtcname = self.work_dir / (self.input_dict['jobname'] + ".xtc")
        self.outname = self.work_dir / (self.input_dict['jobname'] + ".out.gro")
        self.gmxlogname = self.work_dir / (self.input_dict['jobname'] + ".gmx.log")
        self.edrname = self.work_dir / (self.input_dict['jobname'] + ".edr")
        self.edr_xvg_file = self.work_dir / (str(self.edrname) + ".xvg")


    def make_gmx_inp(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''

        write_g96(self.groname, self.string_structure_gmx_header, self.list_structure_gmx_atoms, self.system.array_xyzq_current, self.list_box_vectors_large)

        self.prefix =  self.input_dict['gmxpath'] + self.input_dict['gmxcmd']

        self.write_mdp()

        subprocess.call(
            [
                self.prefix,
                "grompp",
                "-p",
                str(self.class_topology_qmmm.qmmm_topology),
                "-c",
                str(self.groname),
                "-n",
                str(self.ndxname),
                "-f",
                str(self.mdpname),
                "-o",
                str(self.tprname),
                "-backup",
                "no",
            ]
        )
        subprocess.call(["rm", "mdout.mdp"])


    def write_mdp(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''

        if self.input_dict['rcoulomb'] == 0:
            self.input_dict['rcoulomb'] = self.float_distance_max
        if self.input_dict['rvdw'] == 0:
            self.input_dict['rvdw'] = self.input_dict['rcoulomb']

        with open(self.mdpname, "w") as ofile:
            ofile.write(
                "title               =  Yo\ndefine = -DFLEXIBLE\ncpp                 =  /usr/bin/cpp\nconstraints         =  none\nintegrator          =  md\ndt                  =  0.001 ; ps !\nnsteps              =  1\nnstcomm             =  0\nnstxout             =  1\nnstvout             =  1\nnstfout             =   1\nnstlog              =  1\nnstenergy           =  1\nnstlist             =  1\nns_type             =  grid\nrlist               =  "
            )
            ofile.write(str(float(self.input_dict['rcoulomb'])))
            ofile.write(
                "\ncutoff-scheme = group\ncoulombtype    =  cut-off\nrcoulomb            =  "
            )
            ofile.write(str(float(self.input_dict['rcoulomb'])))
            ofile.write("\nrvdw                =  ")
            ofile.write(str(float(self.input_dict['rvdw'])))
            if self.input_dict['useinnerouter']:
                ofile.write(
                "\nTcoupl              =  no\nfreezegrps          =  OUTER\nfreezedim           =  Y Y Y\nenergygrps          =  QM INNER OUTER\nenergygrp-excl = QM QM INNER OUTER OUTER OUTER\nPcoupl              =  no\ngen_vel             =  no\n"
                )
            else:
                ofile.write(
                "\nTcoupl              =  no\nenergygrps          =  QM\nenergygrp-excl = QM QM\nPcoupl              =  no\ngen_vel             =  no\n"
                )

    def run_gmx(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''

        # logger.info("Running GROMACS")

        subprocess.call(
        [
            self.prefix,
            "mdrun",
            "-s",
            self.tprname,
            "-o",
            self.trrname,
            "-c",
            self.outname,
            "-x",
            self.xtcname,
            "-g",
            self.gmxlogname,
            "-e",
            self.edrname,
            "-backup",
            "no",
        ]
        )
        # os.remove(self.outname)


    def read_mm_energy(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''

        self.mmenergy = 0.0
        # logger(logfile, "Extracting MM energy.\n")
        self.call_mm_energy()
        
        with open(self.edr_xvg_file) as ifile:
            for line in ifile:
                match = re.search(
                    r"^    0.000000\s*([-]*\d+.\d+)\n", line, flags=re.MULTILINE
                )
                if match:
                    self.mmenergy = float(match.group(1)) * 0.00038087988
                    break
        # logger.info(f"MM energy is {mmenergy:.4f} a.u..")

    def call_mm_energy(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''
        
        self.prefix =  self.input_dict['gmxpath'] + self.input_dict['gmxcmd']
        # logger(logfile, "Extracting MM energy.\n")
        
        p = subprocess.Popen(
            [
                self.prefix,
                "energy",
                "-f",
                self.edrname,
                "-o",
                self.edr_xvg_file,
                "-backup",
                "no",
            ],
            stdout=subprocess.PIPE,
            stdin=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        p.communicate(input=b"11\n\n")


    def read_mm_forces(self) -> None:

        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX \\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''


        self.mmforces = []
        insert = ""
        if int(self.system.int_step_current) != 0:
            insert = str("." + str(self.system.int_step_current))
        # logger.info("Reading MM forces using file: "+str(self.dict_input_userparameters['jobname'] + insert + ".trr/.tpr/.tpr")+"\n")
        self.trrname = self.work_dir / str(self.input_dict['jobname'] + insert + ".trr")
        self.tprname = self.work_dir / str(self.input_dict['jobname'] + insert + ".tpr")
        self.xvgname = self.work_dir / str(self.input_dict['jobname'] + insert + ".xvg")

        self.call_mm_forces()

        with open(self.xvgname) as ifile:
            for line in ifile:
                forcelist = re.findall(r"\S+", line)
                count = 0
                mmforceline = []
                for i in range(1, len(forcelist)):
                    mmforceline.append(float(forcelist[i]) * 2.0155295e-05)
                    count += 1
                    if count > 2:
                        count = 0
                        self.mmforces.append(mmforceline)
                        mmforceline = []
                break  # read only one line


    def call_mm_forces(self) -> None:
        prefix =  self.input_dict['gmxpath'] + self.input_dict['gmxcmd']

        p = subprocess.Popen(
            [
                prefix,
                "traj",
                "-fp",
                "-f",
                self.trrname,
                "-s",
                self.tprname,
                "-of",
                self.xvgname,
                "-xvg",
                "none",
                "-backup",
                "no",
            ],
            stdout=subprocess.PIPE,
            stdin=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        p.communicate(input=b"0\n")

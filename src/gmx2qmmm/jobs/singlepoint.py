#   // INITIAL DESCRIPTION //
"""Run Singlepoint Calculations"""

#   // MEATDATA //
__author__ = 'Alina Jansen'
__date__ = '2024-08-12'

#   // IMPORTS //

#   Imports Of Existing Libraries
import pathlib
import numpy as np

#   Imports From Existing Libraries

#   Imports Of Custom Libraries

#   Imports From Custom Libraries
from gmx2qmmm.logging_utils import Output
from gmx2qmmm.jobs import mm, qm
from gmx2qmmm.generators._helper import filter_xyzq, _flatten
from gmx2qmmm.generators.geometry import read_gmx_structure_header, read_gmx_structure_atoms, read_gmx_box_vectors, write_g96
from gmx2qmmm.generators.energies import GeneratorEnergies, GeneratorForces
from gmx2qmmm.generators.pcf import GeneratePCF
from gmx2qmmm.generators.system import SystemInfo
from gmx2qmmm.generators.topology import GenerateTopology

#   // TODOS & NOTES //
#   TODO:
#   NOTE:

#   // CLASS & METHOD DEFINITIONS //
class Singlepoint():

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
        base_dir: pathlib.Path,
    ) -> None:
        '''
        ------------------------------ \\
        EFFECT: \\
        --------------- \\
        XX\\
        ------------------------------ \\
        INPUT: \\
        --------------- \\
        input_dict: dict -> Dictionary Of The User Parameter Input \\
        class_system: class -> Class Object Of The System \\
        class_topology: class -> Class Object Of The Topology \\
        class_pcf: class -> Class Object Of The Pointchargefield \\
        str_directory_base: str -> Directory Path \\
        ------------------------------ \\
        RETURN: \\
        --------------- \\
        NONE \\
        ------------------------------ \\
        '''

        self.input_dict = input_dict
        self.system = class_system
        self.class_topology_qmmm = class_topology
        self.PCF = class_pcf
        self.work_dir = work_dir
        self.base_dir = base_dir

        #   TODO: check how to deal with nma flag later
        self.nmaflag = 0

        #   Initialize QM Class (differentiate between qm program here?)
        if self.input_dict['qmcommand'] == 'g16':
            self.class_qm_job = qm.QM_gaussian(self.input_dict, self.system, self.class_topology_qmmm, self.PCF, self.work_dir)
        elif self.input_dict['qmcommand'] == 'orca':
            pass

        #   Initialize MM Class
        self.class_mm_job = mm.MM(self.input_dict, self.system, self.class_topology_qmmm, self.PCF, self.work_dir)

        #   Initialize QMMM Energy And Forces Generator Classes
        self.class_qmmm_energy = GeneratorEnergies(self.input_dict, self.system, self.class_topology_qmmm, self.PCF, self.work_dir, self.base_dir, self.class_qm_job, self.class_mm_job)
        self.class_qmmm_forces = GeneratorForces(self.input_dict, self.system, self.class_topology_qmmm, self.PCF, self.work_dir, self.base_dir, self.class_qm_job, self.class_mm_job)


        #   Run (Initial) Singlepoint Calculation
        self.run_calculation()

        #   Generating Output Files
        self.class_output = Output(self.work_dir)
        self.class_output.oenergy_append(0, self.class_qm_job.qmenergy, self.class_mm_job.mmenergy, self.linkcorrenergy, self.total_energy)
        self.class_output.oforces_append(0, self.total_force)


    def run_calculation(self) -> None:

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

        # prepare QM input depending on software
        self.class_qm_job.generate_filename()
        self.class_qm_job.generate_gaussian_header()
        self.class_qm_job.generate_additional_input()

        self.class_qm_job.generate_qm_input()

        # run QM calculation
        self.class_qm_job.run_qm_job()

        # read output
        self.class_qm_job.read_qm_energy()  # qm_corrdata correct
        self.class_qm_job.read_qm_forces()

        # prepare MM input
        self.class_mm_job.make_gmx_inp()

        # run MM calculation
        self.class_mm_job.run_gmx()

        # read mm output
        self.class_mm_job.read_mm_energy()
        self.class_mm_job.read_mm_forces()

        #   Calculate Total Energy
        self.linkcorrenergy = self.class_qmmm_energy.get_linkcorrenergy()
        self.total_energy = self.class_qm_job.qmenergy + self.class_mm_job.mmenergy - self.linkcorrenergy

        #   Calculate Total Forces
        self.linkcorrforces = self.class_qmmm_forces.get_linkcorrforces()
        self.total_force = np.array(self.class_qm_job.qmforces) + np.array(self.class_mm_job.mmforces) - np.array(self.linkcorrforces)

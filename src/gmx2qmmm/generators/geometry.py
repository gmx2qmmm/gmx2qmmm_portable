#   // INITIAL DESCRIPTION //
"""Short Module Description; Reference To Readme"""

#   // MEATDATA //
__author__ = 'Alina Jansen'
__date__ = '2024-03-25'

#   // IMPORTS //

#   Imports Of Existing Libraries
import re
import numpy as np

#   Imports From Custom Libraries
from gmx2qmmm.generators._helper import _flatten
from gmx2qmmm.types import StrPath


#   // TODOS & NOTES //
#   TODO:
#   - change 'make_xyzq' and 'make_xyzq_io' to be one function
#   NOTE: For now I'm just randomly keeping functions regarding geometry stuff here. Sorting into a class later (AJ)

def readg96(inp: StrPath) -> list[float]:
    '''
    ------------------------------
    EFFECT: \\
    ---------------
    reads coordinates of all atoms from a g96 file
    ------------------------------
    INPUT: \\
    ---------------
    inp: string, name of g96 file
    ------------------------------
    RETURN: \\
    ---------------
    coords: list of coordinates
    ------------------------------
    '''
    coords = []
    with open(inp) as ifile:
        count = 0
        for line in ifile:
            count += 1
            if count == 4:
                break
        count = 1
        for line in ifile:
            match = re.search(
                r"^(.{5})\s(.{5})\s(.{5})\s(.{6})\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)",
                line,
                flags=re.MULTILINE,
            )
            if match:
                coords.append(float(match.group(5)) * 10.0)
                coords.append(float(match.group(6)) * 10.0)
                coords.append(float(match.group(7)) * 10.0)
            else:
                break
    return coords

def readgeo(inp: StrPath) -> list[float]:
    coords = []
    n_a = 0
    with open(inp) as ifile:
        for line in ifile:
            break
        for line in ifile:
            match = re.search(r"^\s*(\d+)", line, flags=re.MULTILINE)
            if match:
                n_a = int(match.group(1))
                break
            else:
                print(".gro is corrupt (no number of atoms found, second line). Exiting.")
                exit(1)
        count = 1
        for line in ifile:
            match = re.search(
                r"^(.{5})(.{5})(.{5})(.{5})\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)",
                line,
                flags=re.MULTILINE,
            )
            if match:
                coords.append(float(match.group(5)) * 10.0)
                coords.append(float(match.group(6)) * 10.0)
                coords.append(float(match.group(7)) * 10.0)
            else:
                print(".gro is corrupt. Exiting.")
                print("Last line:")
                print(line)
                exit(1)
            count += 1
            if count > n_a:
                break
    return coords

def make_xyzq(geo: list[float], chargevec: list[float]) -> np.ndarray:
    xyzq=np.zeros((len(chargevec),4))
    try:
        xyzq[:,0]=geo[0::3]
        xyzq[:,1]=geo[1::3]
        xyzq[:,2]=geo[2::3]
        xyzq[:,3]=chargevec
    except:
        print("Error: Can't make XYZ-charge matrix. Maybe the number of atoms is different in the structure and the topology file ?!")
    return xyzq

def make_xyzq_io(geo: list[float], chargevec: list[float], outerlist: list[int]) -> np.ndarray:
    xyzq=np.zeros((len(chargevec),4))
    try:
        xyzq[:,0]=geo[0::3]
        xyzq[:,1]=geo[1::3]
        xyzq[:,2]=geo[2::3]
        outer=np.ones(len(chargevec))
        outer[np.array(outerlist)-1]=0          #the charge of the atoms of the outerlist is set to 0
        xyzq[:,3]=np.array(chargevec)*outer
    except:
        print("Error: Can't make XYZ-charge matrix. Maybe the number of atoms is different in the structure and the topology file ?!")
    return xyzq

def propagate_dispvec(all_forces: list[np.ndarray], float_force_max: float, stepsize: float | str) -> np.ndarray:
    total_force=all_forces[-1]

    # Normalize by max force, scale so the largest component equals stepsize (Bohr), convert Bohr -> Angstrom
    dispvec = np.array(total_force)*float(stepsize)*0.52917721/abs(float(float_force_max))
    return dispvec

def read_gmx_structure_header(file: StrPath) -> str:
    with open(file, 'r') as structure_file:
        header = ''.join([next(structure_file) for _ in range(4)])

    return header

def read_gmx_structure_atoms(file: StrPath) -> list[str]:
    list_atom_information = []
    with open(file, 'r') as structure_file:
        for _ in range(4):
            next(structure_file)

        for line in structure_file:
                match = re.search(
                    r"^(.{5})\s(.{5})\s(.{5})\s(.{6})\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)\s*([-]*\d+\.*\d*)",
                    line,
                    flags=re.MULTILINE,
                )
                if match:
                    list_atom_information.append(str(str(match.group(1))
                        + " "
                        + str(match.group(2))
                        + " "
                        + str(match.group(3))
                        + " "
                        + str(match.group(4))))

    return list_atom_information

def read_gmx_box_vectors(file: StrPath) -> list[float]:
    with open(file, 'r') as structure_file:
        for line in structure_file:
            match = re.search(r"^BOX\s*\n", line, flags=re.MULTILINE)
            if match:
                for line in structure_file:
                    match = re.search(
                        r"^\s*(\d*\.\d+)\s+(\d*\.\d+)\s+(\d*\.\d+)",
                        line,
                        flags=re.MULTILINE,
                    )
                    if not match:
                        # logger.info(
                        #     "\n\nError: In "
                        #     + str(gro)
                        #     + " box vectors were expected but not found. Exiting. Line was:\n",
                        # )
                        # logger.info(line)
                        exit(1)
                    else:
                        list_vectors_box = [
                            float(match.group(1)),
                            float(match.group(2)),
                            float(match.group(3)),
                        ]
                        break
    return list_vectors_box

def write_g96(
    filename: StrPath,
    header: str,
    atom_information: list[str],
    coordinates: list[list[float]] | np.ndarray,
    box_vectors: list[float],
) -> None:
    coordinates = np.array(coordinates)/10
    with open(filename, 'w') as str_file:
        str_file.write(header)
        for int_atom_number, str_atom_information in enumerate(atom_information):
            str_file.write(
                str_atom_information
                + " {:>15.9f} {:>15.9f} {:>15.9f}\n".format(
                            coordinates[int_atom_number][0],
                            coordinates[int_atom_number][1],
                            coordinates[int_atom_number][2]
                )
            )
        str_file.write("END\nBOX\n")
        str_file.write(str(" {:>15.9f} {:>15.9f} {:>15.9f}\n".format(box_vectors[0], box_vectors[1], box_vectors[2])))
        str_file.write("END")

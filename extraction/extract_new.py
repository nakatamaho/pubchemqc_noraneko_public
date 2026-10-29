import os
import sys
import sys
sys.path.insert(0, '/home/docker/pubchemqc_noraneko/extract/cclib')
import json
import lzma
import cclib
import re
import bson
import msgpack
import numpy as np
import subprocess
import shutil
from filelock import Timeout, FileLock
from multiprocessing import Pool, Manager

from datetime import timedelta
from openbabel import pybel, openbabel
from typing import Optional, Set, Union
from msgpack import ExtType

FLOAT32_EXT_TYPE = 42
FLOAT64_EXT_TYPE = 43

############################
def process_molecule_wrapper(args):
    """Wrapper function to unpack arguments for multiprocessing."""
    compound, tmp_dir, _base_part, save_dir, shared_dict = args
    base_name = os.path.basename(os.path.join(tmp_dir, compound))
    molecules_pubchem_cid = shared_dict[int(base_name)]  # Access shared dictionary
    process_one_molecule(os.path.join(tmp_dir, compound), _base_part, save_dir, molecules_pubchem_cid)

def process_molecules(compounds, tmp_dir, save_dir, _base_part, molecules_dict):
    process_count = min(len(compounds), 64)

    print("total compounds, process count: ", len(compounds), process_count)

    if len(compounds) > 0:
        with Manager() as manager:
            shared_dict = manager.dict(molecules_dict)  # Convert to shared dictionary

            args = [(compound, tmp_dir, _base_part, save_dir, shared_dict) for compound in compounds]

            with Pool(processes=process_count) as pool:
                results = [pool.apply_async(process_molecule_wrapper, (arg,)) for arg in args]
                for result in results:
                    try:
                        result.wait()
                        print("Task completed successfully.")
                    except Exception as e:
                        print("Task failed with error:", e)
    else:
        print("No compounds to process.")
############################

def remove_key_recursively(data, key_to_remove):
    if isinstance(data, dict):
        if key_to_remove in data:
            del data[key_to_remove]
        for key, value in list(data.items()):
            remove_key_recursively(value, key_to_remove)
    elif isinstance(data, list):
        for item in data:
            remove_key_recursively(item, key_to_remove)

def makeopenbabel(
    *,
    atomcoords: Optional[np.ndarray] = None,
    atomnos: Optional[np.ndarray] = None,
    charge: int = 0,
    mult: int = 1,
) -> openbabel.OBMol:
    """Create an Open Babel molecule."""
    if atomcoords is None and atomnos is None:
        raise RuntimeError("Must pass at least one of atomcoords or atomnos")
    elif atomcoords is not None and atomnos is not None:
        assert atomcoords.shape[1] == atomnos.shape[0]
        natom = atomnos.shape[0]
    elif atomcoords is None:
        natom = atomnos.shape[0]
    else:
        natom = atomcoords.shape[1]
    obmol = openbabel.OBMol()
    for i in range(natom):
        obatom = openbabel.OBAtom()
        if atomcoords is not None:
            # Note that list(atomcoords[i]) is not equivalent!!!
            # For now, only take the last geometry.
            # TODO: option to export last geometry or all geometries?
            coords = atomcoords[-1][i].tolist()
            obatom.SetVector(*coords)
        if atomnos is not None:
            atomno = int(atomnos[i])
            obatom.SetAtomicNum(atomno)
        obmol.AddAtom(obatom)
    obmol.ConnectTheDots()
    obmol.PerceiveBondOrders()
    obmol.SetTotalSpinMultiplicity(mult)
    obmol.SetTotalCharge(int(charge))
    return obmol

def extract_and_parse(filename):
    print(f"Extracting and parsing {filename}...")
    excluded_attributes = [
        "aonames", "atombasis", "coreelectrons", "methods", "mosyms", "grads",
        "optstatus", "scftargets", "atommasses", "geovalues", "vibsyms", "geotargets",
    ]
    pattern = r".+\.gas\.opt_freq\.log\.xz$"
################################################ reading conformers, forces and total energies ################################################
    if re.match(pattern, filename):  # processing gas.opt_freq.log.xz
        try:
            with lzma.open(filename, "rt") as file:
                print("extracting conformers: ", filename)

                data_dict_conformers = {}
                content = file.read()
               
                # Check for normal termination and adjust content if found
                termination_index = content.find("Normal termination of Gaussian")
                if termination_index != -1:
                    content = content[:termination_index]

                # Split data sections using the specified header as a separator
                header = "Input orientation:"
                sections = content.split(header)

                # Filter and modify sections
                data_sections = [header + section for section in sections[1:] if "Number" in section]

                trajectory = {}
                step_count = 0
                # Save the necessary lines from each section to a file
                for index, section in enumerate(data_sections, start=1):
                    # Find the start and end points for 'Input orientation:' and 'Cartesian Forces:'
                    start_point = section.find(header)
                    end_point = section.find("Cartesian Forces:")
                    if start_point != -1 and end_point != -1:
                    # Find the end of the line containing "Cartesian Forces:"
                        end_of_line = section.find('\n', end_point)
                        if end_of_line != -1:
                            section = section[start_point:end_of_line]  # Include the line containing 'Cartesian Forces:'
                        else:
                            section = section[start_point:end_point]  # Fallback in case the newline is not found after 'Cartesian Forces:'
                    else:
                        continue  # Skip this section if the start or end point is not found

                    filtered_section = section

                    match = re.search(r"nuclear repulsion energy\s+(\d+\.\d+)\s+Hartrees", filtered_section)

                    if match:
                        nuclear_repulsion_energy = float(match.group(1))

                    # Find the index of the line after 'Distance matrix'
                    distancematrix_start = filtered_section.find('Distance matrix')
                    if distancematrix_start != -1:
                        # Find the newline before 'Distance matrix' to exclude the 'Distance matrix' line
                        newline_before_distancematrix = filtered_section.rfind('\n', 0, distancematrix_start)
                        distancematrix_end = filtered_section.find('\n', distancematrix_start)
                        scf_start = filtered_section.find('SCF Done:', distancematrix_end)
          
                        if distancematrix_end != -1 and scf_start != -1:
                            # Extract everything before 'Distance matrix' and after 'SCF Done:'
                            part_before_distancematrix = filtered_section[:newline_before_distancematrix + 1]
                            part_after_scf = filtered_section[scf_start:]  # start from 'SCF Done:'
        
                            # Combine the parts, skipping the text between 'Distance matrix' and 'SCF Done:'
                            filtered_section = part_before_distancematrix + part_after_scf
                        elif distancematrix_end != -1:
                            # If 'SCF Done:' is not found, just cut before 'Distance matrix'
                            filtered_section = filtered_section[:distancematrix_end + 1]

                    scf_done_index = filtered_section.find('SCF Done:')
                    if scf_done_index != -1:
                        newline_after_scf_done = filtered_section.find('\n', scf_done_index)
                        if newline_after_scf_done != -1:
                            # Find the next '-------------------------------------------------------------------' after 'SCF Done:'
                            next_dash_index = filtered_section.find('-------------------------------------------------------------------', newline_after_scf_done)
                            if next_dash_index != -1:
                                # Extract everything before 'SCF Done:' and everything from the '-------------------------------------------------------------------'
                                part_before_scf_done = filtered_section[:newline_after_scf_done + 1]  # include the newline after 'SCF Done:'
                                part_after_dash = filtered_section[next_dash_index:]  # start from '-------------------------------------------------------------------'

                                # Combine the parts, skipping the text between 'SCF Done:' and the next '-------------------------------------------------------------------'
                                filtered_section = part_before_scf_done + part_after_dash
                    lines = filtered_section.strip().split('\n')
                    sections = filtered_section.split("-----------------------------------------------------------------")

#                    for i, section in enumerate(sections):
#                        print(f"Section {i}:\n{section}\n")

                    xyz_section = sections[2].strip()
                    xyz_lines = xyz_section.split('\n')
                    xyz_data = []
                    atom_data = []
 
                    for line in xyz_lines:
                        parts = line.split()
                        if len(parts) == 6:
                            x, y, z = map(float, parts[3:6])
                            xyz_data.append([x, y, z])

                            atomic_number = int(parts[1])
                            atom_data.append(atomic_number)

                    xyz_array = np.array(xyz_data)

                    parts = sections[3].split("=")
                    energy_str = parts[1].split("A.U.")[0].strip()
                    energy = float(energy_str)

                    force_section = sections[5].strip()
                    force_lines = force_section.split('\n')
                    force_data = []
                    force_atom_data = []
 
                    for line in force_lines:
                        parts = line.split()
                        if len(parts) == 5:
                            x, y, z = map(float, parts[2:5])
                            force_data.append([x, y, z])

                            atomic_number = int(parts[1])
                            force_atom_data.append(atomic_number)
                    force_array = np.array(force_data)

############
#                    print("XYZ coordinates (NumPy array):")
#                    print(xyz_array)
#                    print("Atomic numbers (List):")
#                    print(atom_data)
#                    print("Force (NumPy array):")
#                    print(force_array)
#                    print("Atomic numbers (List):")
#                    print(force_atom_data)
#                    print("Total energy :")
#                    print(energy)
#                    print("Nuclear Repulsion Energy:")
#                    print(nuclear_repulsion_energy)
############
                    step_data = { "atomic coordinates": xyz_array,
                                  "atomic numbers": atom_data,
                                  "force": force_array,
                                  "atomic numbers for force": force_atom_data,
                                  "total energy": energy,
                                  "nuclear repulsion energy": nuclear_repulsion_energy
                    }
                    step_count += 1        
                    trajectory[f"{step_count}"] = step_data
                trajectory['number of conformers'] = step_count
        except Exception as e:
            print(f"Error while parsing conformers for {filename}: {str(e)}")
            return None
#################################################################################################################################################################
    try:
        with lzma.open(filename, "rt") as file:
            data = cclib.io.ccread(file)
            attributes = dir(data)
            print(f"Available attributes in {filename}:")
            for attr in data._attrlist:
                if hasattr(data, attr):
                    print(f"{attr}")
    
            data_dict = {}
            if re.match(pattern, filename):  # processing gas.opt_freq.log.xz
                if not hasattr(data, "atomcoords"):
                    print("ccdata object does not have atomic coordinates, setting to None")
                    _atomcoords = None
                else:
                    _atomcoords = data.atomcoords
                if not hasattr(data, "atomnos"):
                     print("ccdata object does not have atomic numbers, setting to None")
                     _atomnos = None
                else:
                    _atomnos = data.atomnos
                if not hasattr(data, "charge"):
                    print("ccdata object does not have charge, setting to 0")
                    _charge = 0
                else:
                    _charge = data.charge
                if not hasattr(data, "mult"):
                    print("ccdata object does not have spin multiplicity, setting to 1")
                    _mult = 1
                else:
                    _mult = data.mult
                obmol = makeopenbabel(atomcoords=_atomcoords, atomnos=_atomnos, charge=_charge, mult=_mult)
                data_dict['formula']=pybel.Molecule(obmol).formula.strip()
                data_dict['inchi']=pybel.Molecule(obmol).write("inchi").strip()
                data_dict['inchikey']=pybel.Molecule(obmol).write("inchikey").strip()
                data_dict['canonical smiles']=pybel.Molecule(obmol).write("can").strip()
                data_dict['smiles']=pybel.Molecule(obmol).write("smi").strip()
                data_dict['molecular weight']= f"{pybel.Molecule(obmol).molwt:.4f}"
                data_dict['exactmass']= f"{pybel.Molecule(obmol).exactmass:.4f}"

                data_dict['trajectory'] = trajectory
            for attr in data._attrlist:
                if hasattr(data, attr) and attr not in excluded_attributes:
                    value = getattr(data, attr)
#                    if isinstance(value, np.ndarray):
#                        value = value.tolist()		    
                    data_dict[attr] = value
            if 'metadata' in data_dict and 'methods' in data_dict['metadata']:
                methods_list = data_dict['metadata']['methods']
                if 'DFT' in methods_list:
                    data_dict['metadata']['methods'] = list(set(methods_list))

            data_dict["properties"] = dict()

            if hasattr(data, "moenergies") and hasattr(data, "homos"):
                if "energy" not in data_dict["properties"]:
                    data_dict["properties"]["energy"] = dict()

                data_dict["properties"]["energy"]["alpha"] = dict()
                data_dict["properties"]["energy"]["beta"] = dict()

                homo_idx_alpha = int(data.homos[0])
                homo_idx_beta = int(data.homos[-1])
                energy_alpha_homo = data.moenergies[0][homo_idx_alpha]
                energy_alpha_lumo = data.moenergies[0][homo_idx_alpha + 1]
                energy_alpha_gap = energy_alpha_lumo - energy_alpha_homo
                energy_beta_homo = data.moenergies[-1][homo_idx_beta]
                energy_beta_lumo = data.moenergies[-1][homo_idx_beta + 1]
                energy_beta_gap = energy_beta_lumo - energy_beta_homo

                data_dict["properties"]["energy"]["alpha"]["homo"] = energy_alpha_homo
                data_dict["properties"]["energy"]["alpha"]["gap"] = energy_alpha_gap
                data_dict["properties"]["energy"]["beta"]["homo"] = energy_beta_homo
                data_dict["properties"]["energy"]["beta"]["gap"] = energy_beta_gap
                data_dict["properties"]["energy"]["total"] = data.scfenergies[-1]

            if "mocoeffs" in data_dict:
                shapes = [arr.shape for arr in data_dict["mocoeffs"]]
                try:
                    data_dict["mocoeffs"] = [arr.astype(np.float32) for arr in data_dict["mocoeffs"]]
                except Exception as e:
                    print(f"Error converting 'mocoeffs' to float32: {e}")
                    traceback.print_exc()

            if "aooverlaps" in data_dict:
                try:
                    data_dict["aooverlaps"] = [arr.astype(np.float32) for arr in data_dict["aooverlaps"]]
                except Exception as e:
                    print(f"Error converting 'aooverlaps' to float32: {e}")
                    traceback.print_exc()

            if "moments" in data_dict:
                try:
                    if len(data_dict["moments"]) >= 1:
                        dipole_moment = np.linalg.norm(data_dict["moments"][1])
                        data_dict["total dipole moment"] = dipole_moment
                    else:
                        print(f"lacking the elements for the moments")
                except Exception as e:
                        print(f"lacking the elements for the moments")

            return data_dict
    except Exception as e:
        print(f"Error while parsing {filename}: {str(e)}")
        return None

def print_data(data):
    json_string = json.dumps(data)
    print(json_string)

def custom_json_serializer(obj):
    if isinstance(obj, np.integer):
        return int(obj)
    elif isinstance(obj, np.floating):
        return float(obj)
    elif isinstance(obj, np.ndarray):
        return obj.tolist()
    elif isinstance(obj, timedelta):
        return obj.total_seconds()
    else:
        raise TypeError(f"Object of type {obj.__class__.__name__} is not JSON serializable")

def custom_bson_serializer(obj):
    """Recursively convert unsupported BSON types in the obj to supported types."""
    if isinstance(obj, dict):
        return {k: custom_bson_serializer(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [custom_bson_serializer(v) for v in obj]
    elif isinstance(obj, np.ndarray):
        # Convert numpy array to list
        return obj.tolist()
    elif isinstance(obj, np.generic):
        # Convert numpy numbers to standard Python numbers using .item() method
        return obj.item()
    elif isinstance(obj, timedelta):
        # Convert timedelta to total seconds as a float
        return obj.total_seconds()
    return obj

def custom_msgpack_serializer(obj):
    """ Convert unsupported msgpack types to supported types. """
    if isinstance(obj, dict):
        return {k: custom_msgpack_serializer(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [custom_msgpack_serializer(v) for v in obj]
    elif isinstance(obj, np.ndarray):
        if obj.dtype == np.float32:
#            print(f"I'm processing {obj} of type {type(obj)}")
#            print("This is binary32 (float32)")
            return ExtType(FLOAT32_EXT_TYPE, obj.tobytes())
        elif obj.dtype == np.float64:
            return ExtType(FLOAT64_EXT_TYPE, obj.tobytes())
        return obj.tolist()
    elif isinstance(obj, np.generic):
        if np.issubdtype(obj.dtype, np.floating):
            return float(obj) 
        elif np.issubdtype(obj.dtype, np.integer):
            return int(obj)
    elif isinstance(obj, timedelta):
        # Convert timedelta to total seconds as a float
        return obj.total_seconds()
    return obj

def process_one_molecule(base_dir, compound_dir, save_dir, molecules_pubchem_cid):
    base_dir = os.path.abspath(base_dir)
    base_name = os.path.basename(base_dir)  # Extract the last part of the path
    print("Processing files in directory:", base_dir)

    pairs = ["gas.opt_freq", "gas.cation", "gas.anion", "gas.tddft"]
    file_types = ["log.xz", "fchk.xz"]
    pair_data = {pair: {} for pair in pairs}
    for pair in pairs:
        print("Current pair:", pair)

        log_file = os.path.join(base_dir, f"{base_name}.{pair}.log.xz")
        fchk_file = os.path.join(base_dir, f"{base_name}.{pair}.fchk.xz")

        if os.path.exists(log_file):
            print("Extracting and parsing", log_file)
            data = extract_and_parse(log_file)
            if data:
                pair_data[pair].update(data)
            else:
                print(f"Skipping {log_file} due to missing data.")

        if os.path.exists(fchk_file):
            print("Extracting and parsing", fchk_file)
            data = extract_and_parse(fchk_file)
            # remove duplicated data
            if data:
                original_metadata = pair_data[pair].get('metadata', None)
                data.pop('metadata', None)
                pair_data[pair].update(data)
                if original_metadata is not None:
                    pair_data[pair]['metadata'] = original_metadata
                if 'atomcoords' in pair_data[pair]:
                    data.pop('atomcoords', None)
                pair_data[pair].update(data)
            else:
                print(f"Skipping {fchk_file} due to missing data.")

    all_success = True
    failed_pairs = []

    for pair in pairs:
        if not ('metadata' in pair_data[pair] and 'success' in pair_data[pair]['metadata'] and pair_data[pair]['metadata']['success']):
            failed_pairs.append(pair)
            all_success = False
    if all_success:
        print("All pairs are successfully calculated for:", base_name)
    else:
        print("Failed or incomplete pairs:", ", ".join(failed_pairs), base_name)
    final_data = {base_name: {}}
    essential_pairs = ["gas.opt_freq", "gas.tddft"]
    if all(pair in pair_data and 'metadata' in pair_data[pair] and 'success' in pair_data[pair]['metadata'] and pair_data[pair]['metadata']['success'] for pair in essential_pairs):
        molecules_pubchem_cid_filtered = {
            key: value
            for key, value in molecules_pubchem_cid.items()
            if key not in {"MOL Chiral Flag", "OpenBabel Symmetry Classes"}
        }
        final_data[base_name] = {"pubchem": molecules_pubchem_cid_filtered}
        final_data[base_name]["wB97X-D_def2-SVP"] = {"neutral": pair_data["gas.opt_freq"]}
        final_data[base_name]["wB97X-D_def2-SVPD"] = {"neutral": pair_data["gas.tddft"]}

        for optional_pair in ["gas.cation", "gas.anion"]:
            if optional_pair in pair_data and 'metadata' in pair_data[optional_pair] and 'success' in pair_data[optional_pair]['metadata'] and pair_data[optional_pair]['metadata']['success']:
                print(f"Checking optional_pair: {optional_pair}")
                if optional_pair == "gas.cation":
                    final_data[base_name]["wB97X-D_def2-SVPD"]["cation"] = pair_data[optional_pair]

                    neutral_energy = final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["total"]
                    cation_energy = final_data[base_name]["wB97X-D_def2-SVPD"]["cation"]["properties"]["energy"]["total"]
                    ionization_potential = cation_energy - neutral_energy
                    final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["ionization potential"] = ionization_potential
#                   print("ionization potential", final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["ionization potential"])
                elif optional_pair == "gas.anion":
                    # https://en.wikipedia.org/wiki/Electron_affinity
                    final_data[base_name]["wB97X-D_def2-SVPD"]["anion"] = pair_data[optional_pair]

                    neutral_energy = final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["total"]
                    anion_energy = final_data[base_name]["wB97X-D_def2-SVPD"]["anion"]["properties"]["energy"]["total"]
                    electron_affinity = neutral_energy - anion_energy
                    final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["electron affinity"] = electron_affinity
#                    print("electron affinity", final_data[base_name]["wB97X-D_def2-SVPD"]["neutral"]["properties"]["energy"]["electron affinity"])


    else:
        print(f"Essential pairs failed or incomplete, not saving data for: {base_name}")


    if final_data[base_name]:
        print(f"Data saving for {base_name}")
    else:
        print(f"No data saved for {base_name}, due to failures.")
        return
############msgpack############
    _dir= f"{save_dir}/msgpack/{compound_dir}"
    os.makedirs(_dir, exist_ok=True)
    msgpackxz_filename = f"{save_dir}/msgpack/{compound_dir}/{base_name}.gas.msgpack.xz"
    print(f"Saving merged data to {msgpackxz_filename}")
    with lzma.open(msgpackxz_filename, "wb") as f:
        packed_data = msgpack.packb(final_data, default=custom_msgpack_serializer, use_bin_type=True)
        f.write(packed_data)

############JSON############
    _dir= f"{save_dir}/json/{compound_dir}"
    os.makedirs(_dir, exist_ok=True)
    json_data = final_data.copy()
    remove_key_recursively(json_data, 'aooverlaps')
    remove_key_recursively(json_data, 'mocoeffs')
    json_filename = f"{save_dir}/json/{compound_dir}/{base_name}.gas.json"
    xz_filename = f"{json_filename}.xz"
    print(f"Saving compressed JSON data to {xz_filename}")
    with lzma.open(xz_filename, "wt") as f:
        json.dump(json_data, f, default=custom_json_serializer)
############BSON############
#    bson_filename = f"{base_dir}/{base_name}.gas.bson"
#    print(f"BSON data saving to {bson_filename}")
#    processed_data = custom_bson_serializer(final_data)
#    encoded_bson = bson.encode(processed_data)
#    with open(bson_filename, 'wb') as file:
#        file.write(encoded_bson)

def extract_25000_chunk(top_dir, compound_id, tar_files, save_dir, tmp_top_dir, stamps_dir, dry_run=False):
    """
    Process all tar.xz files for a single Compound_* ID across all 00done_new* directories.

    * No stamp management is done here (handled in main()).
    * All tarballs listed in tar_files are extracted into a single temporary directory.
    * Each molecule directory under the temporary directory is processed exactly once.
    """
    last_dir_name = compound_id
    tmp_dir = os.path.join(tmp_top_dir, last_dir_name)

    # Create temporary directory even in dry-run mode
    os.makedirs(tmp_dir, exist_ok=True)

    print(f"Temporary directory: {tmp_dir}")

    # Path to the .sdf.xz file (shared for this 25000-chunk)
    sdf_xz_file = os.path.join(top_dir, "SDF", f"{last_dir_name}.sdf.xz")

    # Dictionary to store all molecules by PubChem CID
    molecules_dict = {}

    if not os.path.exists(sdf_xz_file):
        print(f"File not found: {sdf_xz_file}")
    else:
        print(f"Reading file: {sdf_xz_file}")

        try:
            with lzma.open(sdf_xz_file, "rt") as f:
                sdf_lines = []
                for line in f:
                    sdf_lines.append(line)

                    # End of one molecule
                    if line.strip() == "$$$$":
                        molecule_data = "".join(sdf_lines)
                        sdf_lines = []

                        try:
                            molecule = pybel.readstring("sdf", molecule_data)
                            molecule_entry = dict(molecule.data.items())

                            pubchem_cid = molecule_entry.get("PUBCHEM_COMPOUND_CID")
                            if pubchem_cid is None or not pubchem_cid.isdigit():
                                raise ValueError("Invalid or missing PUBCHEM_COMPOUND_CID")

                            molecule_cid = int(pubchem_cid)
                            molecules_dict[molecule_cid] = molecule_entry

                        except Exception as molecule_error:
                            print(f"Error processing molecule: {molecule_error}")

        except Exception as file_error:
            print(f"Error processing {sdf_xz_file}: {file_error}")

        print(f"Successfully processed {len(molecules_dict)} molecules from {sdf_xz_file}")

    # Extract all tarballs for this Compound_* into tmp_dir
    for ts, full_path in tar_files:
        base_directory_path = os.path.dirname(full_path)
        entry = os.path.basename(full_path)

        if dry_run:
            # Do not actually run tar in dry-run mode
            print(f"[DRY-RUN] would extract from {base_directory_path}: {entry}")
        else:
            print(f"extracting from {base_directory_path}: {entry}")
            try:
                subprocess.run(
                    ["tar", "-xJf", full_path, "-C", tmp_dir, "--strip-components=1"],
                    check=True,
                )
            except subprocess.CalledProcessError as e:
                print(f"Error extracting {entry}: {e}")

    print("processing....", last_dir_name)
    print("tmp_dir", tmp_dir)
    print("save_dir", save_dir)

    # Use the 25000-chunk directory name as grouping key for output
    _base_part = last_dir_name

    if dry_run:
        # Do not touch tmp_dir contents or call process_molecules in dry-run mode
        print(f"[DRY-RUN] would process molecules in {tmp_dir} and write outputs under {save_dir}")
        # Clean up the empty tmp_dir
        if os.path.exists(tmp_dir):
            shutil.rmtree(tmp_dir)
            print(f"[DRY-RUN] removed temporary directory {tmp_dir}")
        return

    # Only process directories inside tmp_dir
    compounds = sorted(
        d for d in os.listdir(tmp_dir)
        if os.path.isdir(os.path.join(tmp_dir, d))
    )

    process_molecules(compounds, tmp_dir, save_dir, _base_part, molecules_dict)

    print("completed....", last_dir_name)

    # Clean up temporary directory
    if os.path.exists(tmp_dir):
        shutil.rmtree(tmp_dir)
        print(f"{tmp_dir} has been removed.")


############################
def get_directory_size(directory):
    """Compute directory size in bytes. (Currently unused but kept for debugging)."""
    total_size = 0
    for dirpath, dirnames, filenames in os.walk(directory):
        for filename in filenames:
            filepath = os.path.join(dirpath, filename)
            if os.path.isfile(filepath):
                total_size += os.path.getsize(filepath)
    return total_size


# Hard-coded 00done_new* directories to scan
DONE_DIRS = [
    "/mnt1/pubchemqc/noraneko/00done_new.20250131",
    "/mnt1/pubchemqc/noraneko/00done_new.20250624",
    "/mnt1/pubchemqc/noraneko/00done_new.20250625",
    "/mnt1/pubchemqc/noraneko/00done_new_camphor.20250625",
    "/mnt2/pubchemqc/noraneko/00done_new.20250822",
    "/mnt2/pubchemqc/noraneko/00done_new.20250919",
    "/mnt2/pubchemqc/noraneko/00done_new.20250920",
    "/mnt2/pubchemqc/noraneko/00done_new_camphor.20250802",
    "/mnt2/pubchemqc/noraneko/00done_new_camphor.20250919",
    "/mnt2/pubchemqc/noraneko/00done_new_camphor.20250920",
]

COMPOUND_DIR_RE = re.compile(r"^Compound_\d+_\d+$")


def collect_compound_dirs(done_dirs):
    """
    Scan all hard-coded 00done_new* directories and collect
    all Compound_* subdirectories.

    Returns a dict:
        compound_id (str) ->
            {
                "dirs": set of full directory paths,
                "canonical_dir": path with newest mtime (for information),
                "canonical_mtime": float mtime
            }
    """
    compounds = {}

    for base in done_dirs:
        if not os.path.isdir(base):
            print(f"WARNING: done_dir does not exist: {base}")
            continue

        try:
            entries = os.listdir(base)
        except OSError as e:
            print(f"WARNING: cannot list {base}: {e}")
            continue

        for entry in entries:
            if not COMPOUND_DIR_RE.match(entry):
                continue

            full_dir = os.path.join(base, entry)
            if not os.path.isdir(full_dir):
                continue

            compound_id = entry
            info = compounds.setdefault(
                compound_id,
                {"dirs": set(), "canonical_dir": None, "canonical_mtime": None},
            )
            info["dirs"].add(full_dir)

            try:
                mtime = os.path.getmtime(full_dir)
            except OSError:
                mtime = 0.0

            if info["canonical_mtime"] is None or mtime > info["canonical_mtime"]:
                info["canonical_mtime"] = mtime
                info["canonical_dir"] = full_dir

    return compounds


def collect_tar_files_for_compound(compound_id, dirs_for_compound):
    """
    For a given Compound_* ID and its directories, collect all
    tar.xz files of the form:

        Compound_xxx_xxx.YYYYMMDDHHMMSS.tar.xz

    Returns:
        tar_files: list of (timestamp_str, full_tar_path), sorted by timestamp_str.
    """
    tar_files = []
    tar_re = re.compile(rf"^{re.escape(compound_id)}\.(\d{{14}})\.tar\.xz$")

    for d in dirs_for_compound:
        try:
            names = os.listdir(d)
        except OSError as e:
            print(f"  WARNING: cannot list {d}: {e}")
            continue

        for name in names:
            m = tar_re.match(name)
            if not m:
                continue
            ts = m.group(1)
            full_path = os.path.join(d, name)
            tar_files.append((ts, full_path))

    tar_files.sort(key=lambda x: x[0])  # YYYYMMDDHHMMSS: lexicographic == chronological
    return tar_files


def get_latest_stamp_timestamp(stamps_dir, compound_id):
    """
    Find the latest completed stamp for a given compound_id.

    Stamp files have the form:
        .completed.Compound_xxx_xxx.YYYYMMDDHHMMSS

    Returns:
        latest_ts (str) or None if no stamp exists.
    """
    if not os.path.isdir(stamps_dir):
        return None

    prefix = f".completed.{compound_id}."
    latest_ts = None

    for name in os.listdir(stamps_dir):
        if not name.startswith(prefix):
            continue
        ts = name[len(prefix):]
        if len(ts) != 14 or not ts.isdigit():
            continue
        if latest_ts is None or ts > latest_ts:
            latest_ts = ts

    return latest_ts


def create_stamp(stamps_dir, compound_id, latest_timestamp, dry_run=False):
    """
    Create the stamp file:
        stamps_dir/.completed.Compound_xxx_xxx.YYYYMMDDHHMMSS

    In dry-run mode, only print what would be created.
    """
    stamp_name = f".completed.{compound_id}.{latest_timestamp}"
    stamp_path = os.path.join(stamps_dir, stamp_name)

    if dry_run:
        print(f"  [DRY-RUN] would create stamp: {stamp_path}")
        return

    os.makedirs(stamps_dir, exist_ok=True)
    try:
        with open(stamp_path, "w") as fp:
            fp.write(f"{compound_id} latest {latest_timestamp}\n")
        print(f"  [STAMP] created: {stamp_path}")
    except OSError as e:
        print(f"  ERROR: failed to create stamp {stamp_path}: {e}")


def main(top_dir, extract_top_dir, save_dir, tmp_top_dir, stamps_dir, dry_run=False):
    """
    Main workflow:

      * Use hard-coded DONE_DIRS instead of base_dir.
      * Collect all Compound_* directories from all 00done_new*.
      * For each compound_id:
          - gather all *.tar.xz files across all 00done_new*,
          - sort them by timestamp,
          - compute the latest timestamp,
          - compare with existing .completed.Compound_...YYYYMMDDHHMMSS stamp,
          - if outdated (or no stamp), process that compound (all tarballs),
          - then create a new stamp using the newest timestamp.
      * In dry-run mode, extract_25000_chunk is called with dry_run=True,
        so it only prints what it would do (no tar, no processing, no output files).
    """
    compounds = collect_compound_dirs(DONE_DIRS)

    if not compounds:
        print("No Compound_* directories found in DONE_DIRS.")
        return

    # Sort by compound_id (smallest range first)
    ordered = sorted(compounds.items(), key=lambda kv: kv[0])

    for compound_id, info in ordered:
        dirs_for_compound = sorted(info["dirs"])

        print(f"=== Compound: {compound_id} ===")
        print(f"  Directories ({len(dirs_for_compound)}):")
        for d in dirs_for_compound:
            print(f"    {d}")

        # Collect tarballs for this compound
        tar_files = collect_tar_files_for_compound(compound_id, dirs_for_compound)

        if not tar_files:
            print("  [SKIP] No tar.xz files found for this compound.")
            continue

        print(f"  Tarballs to process ({len(tar_files)} total):")
        for ts, path in tar_files:
            print(f"    {ts}  {path}")

        latest_timestamp = tar_files[-1][0]
        print(f"  Latest timestamp among tarballs: {latest_timestamp}")

        # Check existing stamp
        existing_stamp_ts = get_latest_stamp_timestamp(stamps_dir, compound_id)
        if existing_stamp_ts is not None:
            print(f"  Existing completed stamp timestamp: {existing_stamp_ts}")
        else:
            print("  Existing completed stamp timestamp: (none)")

        # Decide whether this compound needs processing
        if existing_stamp_ts is not None and existing_stamp_ts >= latest_timestamp:
            print("  [SKIP] up-to-date (existing stamp is newer or equal to latest tarball).")
            if dry_run:
                print("  [DRY-RUN] would not create a new stamp.")
            continue

        # Dry-run: only show what would happen (no actual extraction or processing)
        if dry_run:
            print("  [DRY-RUN] would process all tarballs for this compound.")
            extract_25000_chunk(
                top_dir,
                compound_id,
                tar_files,
                save_dir,
                tmp_top_dir,
                stamps_dir,
                dry_run=True,
            )
            # Stamp is also only simulated
            create_stamp(stamps_dir, compound_id, latest_timestamp, dry_run=True)
            continue

        # Real run: use a processing stamp per Compound_* for safety
        os.makedirs(stamps_dir, exist_ok=True)
        processing_stamp_path = os.path.join(stamps_dir, f".processing.{compound_id}")

        if os.path.exists(processing_stamp_path):
            print("  [SKIP] processing already underway for this compound.")
            continue

        with open(processing_stamp_path, "w") as fp:
            fp.write("")

        try:
            print(f"  [RUN] processing all tarballs for compound: {compound_id}")
            extract_25000_chunk(
                top_dir,
                compound_id,
                tar_files,
                save_dir,
                tmp_top_dir,
                stamps_dir,
                dry_run=False,
            )

            # After all tarballs for this compound are processed, create completed stamp
            create_stamp(stamps_dir, compound_id, latest_timestamp, dry_run=False)

        finally:
            if os.path.exists(processing_stamp_path):
                os.remove(processing_stamp_path)

if __name__ == "__main__":
    import argparse

    top_dir = "/home/docker/pubchemqc_noraneko/extract/"
    extract_top_dir = "/home/docker/pubchemqc_noraneko/extract/"
    save_dir = "/home/docker/processed/"
    tmp_top_dir = "/home/docker/pubchemqc_noraneko/extract/tmp/"
    stamps_dir = "/home/docker/pubchemqc_noraneko/extract/stamps/"

    parser = argparse.ArgumentParser(description="Extract and merge PubChemQC chunks.")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Do not run extract_25000_chunk or create stamps; only print what would be done.",
    )
    args = parser.parse_args()

    main(top_dir, extract_top_dir, save_dir, tmp_top_dir, stamps_dir, dry_run=args.dry_run)

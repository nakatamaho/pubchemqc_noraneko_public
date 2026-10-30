from pathlib import Path
import shutil
import json as json
import csv
import os
import sys
import glob

filenames = [ filename for filename in glob.glob('a_*') ] 

for _filename in filenames:
    json_open = open(_filename)
    mol_json = json.load(json_open)

    CID=mol_json["CID"]
    _cid=CID.zfill(12)
    print(_cid)
    os.makedirs(_cid, exist_ok=True)
    src=_filename
    copy=_cid + "/" + _cid + ".json"
    shutil.copyfile(src,copy)

    filename = _cid + "/" + _cid + ".mw_" + str(mol_json["MW"])
    Path(filename).touch()

    if 'ISO_SMILES' in mol_json:
        root, ext = os.path.splitext(_filename)
        filename = _cid + "/" + _cid + ".isosmiles"
        iso_smiles = mol_json["ISO_SMILES"]
        with open(filename, "w") as f:
            print(iso_smiles, file=f)

    if 'CHARGE' in mol_json:
        root, ext = os.path.splitext(_filename)
        filename = _cid + "/" + _cid + ".charge"
        charge = mol_json["CHARGE"]
        with open(filename, "w") as f:
            print(charge, file=f)

    if 'XYZ' in mol_json:
        xyz_list = mol_json["XYZ"]
        for _key in xyz_list[0].keys():
            key = _key
        atoms = int(key)
        root, ext = os.path.splitext(_filename)
        filename = _cid + "/" + _cid + ".pubchem3d.xyz"
        with open(filename, "w") as f:
            print(atoms, file=f)
            for line in range(atoms+1):
                _str = list(xyz_list[line].values())[0]
                print(_str, file=f)
    else:
        print("%s does not contain xyzfile!" % _cid)
    os.remove(_filename)


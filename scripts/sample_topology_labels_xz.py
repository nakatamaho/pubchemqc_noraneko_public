import csv, lzma, random, sys
tiers=["TAUTOMER_INCHI","TAUTOMER_RDKIT","SKELETON","REARRANGED","COMPOSITION_CHANGED"]
k=20; rng=random.Random(42); res={t:[] for t in tiers}; seen={t:0 for t in tiers}
keep=["compound_id","topology_match_level","pubchem_smiles","svp_canonical_smiles","pubchem_molecular_formula","svp_formula","pubchem_inchi","svp_inchi"]
with lzma.open(sys.argv[1],"rt",newline="") as fh:
    for row in csv.DictReader(fh):
        t=row["topology_match_level"]
        if t not in res: continue
        seen[t]+=1
        if len(res[t])<k: res[t].append({c:row[c] for c in keep})
        else:
            j=rng.randrange(seen[t])
            if j<k: res[t][j]={c:row[c] for c in keep}
w=csv.DictWriter(open("examples.csv","w",newline=""),fieldnames=keep); w.writeheader()
for t in tiers: w.writerows(res[t])
print(seen)

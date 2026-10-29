"""Collect <S**2> before annihilation from cation/anion Gaussian logs in a raw block tar.xz.

Usage: python3 s2_from_logs.py <block.tar.xz> > out.tsv
Output columns: cid, state (cation|anion), s2_before, s2_after, normal_termination
"""
import lzma, re, subprocess, sys, tarfile
PAT = re.compile(rb"S\*\*2 before annihilation\s+([0-9.]+),\s+after\s+([0-9.]+)")
proc = subprocess.Popen(["xz", "-dc", "-T4", sys.argv[1]], stdout=subprocess.PIPE)
with tarfile.open(fileobj=proc.stdout, mode="r|") as tf:
    for m in tf:
        name = m.name
        for state in ("cation", "anion"):
            if name.endswith(f".gas.{state}.log.xz"):
                text = lzma.decompress(tf.extractfile(m).read())
                hits = PAT.findall(text)
                ok = b"Normal termination" in text[-3000:]
                cid = name.rsplit("/", 1)[-1].split(".")[0]
                b, a = (hits[-1][0].decode(), hits[-1][1].decode()) if hits else ("", "")
                print(f"{cid}\t{state}\t{b}\t{a}\t{int(ok)}", flush=False)
proc.wait()

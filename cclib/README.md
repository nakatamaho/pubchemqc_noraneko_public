# cclib used for extraction

The records were extracted with cclib (https://github.com/cclib/cclib,
BSD 3-Clause License) at upstream commit
`5cd33870c8` (4 June 2024) with `cclib-5cd33870-pubchemqc.patch` applied.
The patch adds the attributes `nn_energy`, `en_energy` and `k_energy`
(nuclear repulsion, electron-nuclear attraction and kinetic energies, parsed
from the Gaussian `N-N= ... E-N= ... KE= ...` line) and makes cosmetic ASCII
changes to comments.

    git clone https://github.com/cclib/cclib.git
    cd cclib && git checkout 5cd33870
    patch -p1 < ../cclib-5cd33870-pubchemqc.patch

Applying the patch to that commit reproduces the `cclib/` package used in
production file for file.

`fchk-polarizability-fix.patch` (applied on top) is the correction planned
for release 1.1.0: the fchk parser otherwise also reads the first ten values
of the "Polarizability Derivatives" block as a 4x4 polarizability. It was
not used for release 1.0.0.

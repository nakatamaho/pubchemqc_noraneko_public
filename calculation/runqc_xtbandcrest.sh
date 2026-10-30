#!/bin/sh
#export OMP_NUM_THREADS=1,1
#export OMP_DYNAMIC=0
#export OMP_MAX_ACTIVE_LEVELS=1
#export OPENBLAS_NUM_THREADS=1

TIMEOUT_GEN3D=3600 
TIMEOUT_CREST=36000
if [ $# -ne 2 ]; then
    echo "$0 <CID> <THREADS>"
    exit 1
fi

cid=$1
THREADS=$2

cd $cid
CHARGE=`cat ${cid}.charge`

export LD_LIBRARY_PATH=/lib64:/usr/lib64:$PUBCHEMQCPKGDIR/lib:$PUBCHEMQCPKGDIR/lib64b

mkdir -p $PUBCHEMQCRAMDISKDIR/status/
#### initial guess generation:START ####
# generation of 3d initial guess by openbabel
if [ x$CHARGE = x"0" ]; then
    /usr/bin/time timeout -s9 $TIMEOUT_GEN3D obabel -ismi ${cid}.isosmiles --addh --gen3d -oxyz -O ${cid}.openbabel.xyz 
else
    exit 0 
fi

# xtb geometry optimization
if [ -f ${cid}.openbabel.xyz ]; then
    /usr/bin/time xtb --json ${cid}.openbabel.xyz --opt > ${cid}.openbabel.xtbopt.log 2> ${cid}.openbabel.xtbopt.err.log 
    cat ${cid}.openbabel.xtbopt.log ${cid}.openbabel.xtbopt.err.log  > _${cid}.openbabel.xtbopt.log 
    mv _${cid}.openbabel.xtbopt.log ${cid}.openbabel.xtbopt.log
    rm ${cid}.openbabel.xtbopt.err.log
    mv xtbopt.xyz ${cid}.openbabel.xtbopt.xyz
    mv xtbout.json ${cid}.openbabel.xtbopt.json
    grep "normal termination of xtb" ${cid}.openbabel.xtbopt.log
    if [ $? = 0 ]; then 
        OPENBABEL_XTB_ENERGY=`sed -n 2p ${cid}.openbabel.xtbopt.xyz | awk '{print $2}'`
    else
        OPENBABEL_XTB_ENERGY="99999999"
    fi
    rm -f xtb* wbo* .xtboptok xtbtop.mol charge
else
    echo "no openbabel initial guess"
    OPENBABEL_XTB_ENERGY="99999999"
fi

if [ -f ${cid}.pubchem3d.xyz ]; then
    /usr/bin/time xtb --json ${cid}.pubchem3d.xyz --opt > ${cid}.pubchem3d.xtbopt.log 2>${cid}.pubchem3d.xtbopt.err.log 
    cat ${cid}.pubchem3d.xtbopt.log ${cid}.pubchem3d.xtbopt.err.log  > _${cid}.pubchem3d.xtbopt.log 
    mv _${cid}.pubchem3d.xtbopt.log ${cid}.pubchem3d.xtbopt.log
    rm ${cid}.pubchem3d.xtbopt.err.log
    mv xtbopt.xyz ${cid}.pubchem3d.xtbopt.xyz
    mv xtbout.json ${cid}.pubchem3d.xtbopt.json
    grep "normal termination of xtb" ${cid}.pubchem3d.xtbopt.log
    if [ $? = 0 ]; then 
        PUBCHEM3D_XTB_ENERGY=`sed -n 2p ${cid}.pubchem3d.xtbopt.xyz | awk '{print $2}'`
    else
        PUBCHEM3D_XTB_ENERGY="99999999"
    fi
    rm -f xtb* wbo* .xtboptok xtbtop.mol charge
else
    echo "no pubchem3d initial guess"
    PUBCHEM3D_XTB_ENERGY="99999999"
fi

if [ x"$PUBCHEM3D_XTB_ENERGY" = x"99999999" ] && [ x$"OPENBABEL_XTB_ENERGY" = x"99999999" ]; then
    echo "no initial guesses, exitting" > $PUBCHEMQCRAMDISKDIR/status/${cid}
    exit 0 
fi

if [ `echo "$PUBCHEM3D_XTB_ENERGY > $OPENBABEL_XTB_ENERGY" | bc` = 1 ]; then
    echo "openbabel initial guess is better"
    cp ${cid}.openbabel.xtbopt.xyz ${cid}.xtbopt.xyz
    cp ${cid}.openbabel.xtbopt.json ${cid}.xtbopt.json
else
    echo "pubchem3d initial guess is better"
    cp ${cid}.pubchem3d.xtbopt.xyz ${cid}.xtbopt.xyz
    cp ${cid}.pubchem3d.xtbopt.json ${cid}.xtbopt.json
fi
#### initial guess generation: DONE ####

SOLVENTS="gas"
for _solvent in $SOLVENTS; do
    if [ x"${_solvent}" = x"gas" ]; then
     /usr/bin/time timeout -s9 $TIMEOUT_CREST crest ${cid}.xtbopt.xyz -gfn2 -quick -prop ohess -T $THREADS > ${cid}.${_solvent}.crest.log 2> ${cid}.${_solvent}.crest.2.log
#        /usr/bin/time timeout -s9 $TIMEOUT_CREST crest ${cid}.xtbopt.xyz -gfn2 -quick -prop ohess > ${cid}.${_solvent}.crest.log 2> ${cid}.${_solvent}.crest.2.log
    else
        /usr/bin/time timeout -s9 $TIMEOUT_CREST crest ${cid}.xtbopt.xyz -gfn2 --alpb ${_sovent} -quick -prop ohess -T $THREADS > ${cid}.${_solvent}.crest.log 2> ${cid}.${_solvent}.crest.2.log
#        /usr/bin/time timeout -s9 $TIMEOUT_CREST crest ${cid}.xtbopt.xyz -gfn2 --alpb ${_sovent} -quick -prop ohess > ${cid}.${_solvent}.crest.log 2> ${cid}.${_solvent}.crest.2.log
    fi
    mv crest_best.xyz ${cid}.${_solvent}.xyz
    mv crest_conformers.xyz ${cid}.${_solvent}.conformers.xyz
    mv crest_rotamers.xyz ${cid}.${_solvent}.rotamers.xyz
    if [ x"${_solvent}" = x"gas" ]; then
        /usr/bin/time xtb --vfukui --ohess --opt --json ${cid}.${_solvent}.xyz > ${cid}.${_solvent}.log
    else
        /usr/bin/time xtb --alpb ${_solvent} --vfukui --ohess --opt --json ${cid}.${_solvent}.xyz > ${cid}.${_solvent}.log
    fi
    mv xtbout.json ${cid}.${_solvent}.json

    TMP1="$(echo $cid | sed 's/^0*//')"
    TMP2=`echo "(($TMP1-1)/25000)*25000+1" | bc`
    TMP3=`echo "(($TMP1-1)/25000+1)*25000" | bc`
    TMP4=`printf "%012d" $TMP2`
    TMP5=`printf "%012d" $TMP3`
    PUBCHEM_COMPOUND_DIR="Compound_${TMP4}_${TMP5}"

    mkdir -p $PUBCHEMQCRAMDISKDIR/00done/$PUBCHEM_COMPOUND_DIR/${cid}
    cat ${cid}.${_solvent}.crest.log  ${cid}.${_solvent}.crest.2.log  > _${cid}.${_solvent}.crest.log 
    mv _${cid}.${_solvent}.crest.log ${cid}.${_solvent}.crest.log
    rm ${cid}.${_solvent}.crest.2.log
    mv ${cid}.${_solvent}.crest.log ${cid}.${_solvent}.xyz ${cid}.${_solvent}.json ${cid}.${_solvent}.log ${cid}.${_solvent}.conformers.xyz ${cid}.${_solvent}.rotamers.xyz $PUBCHEMQCRAMDISKDIR/00done/$PUBCHEM_COMPOUND_DIR/${cid}
done
mv ${cid}.${_solvent}.all.log $PUBCHEMQCRAMDISKDIR/00done/${cid}/
cd $PUBCHEMQCRAMDISKDIR/
rm -rf $PUBCHEMQCRAMDISKDIR/${cid}

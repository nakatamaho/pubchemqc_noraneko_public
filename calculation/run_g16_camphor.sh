#!/bin/bash

set -x
echo "Starting run_g16_camphor.sh for input: $1, PROCS: $2"

CMDNAME=`basename $0`
moledir="$1"
filename="$1"".gas"
filename_base=`basename $1`

molecule_optfreq="${filename}.opt_freq"
molecule_neutral="${filename}.neutral"
molecule_cation="${filename}.cation"
molecule_anion="${filename}.anion"
molecule_tddft="${filename}.tddft"
molecule_nmr="${filename}.nmr"

numofprocs=$2
module load gaussian16/c02

export PUBCHEMQCTOPDIR=/LARGE0/hp260098/pubchemqc/
rungaussian=/LARGE0/hp260098/pubchemqc/pkg/bin/g16_C.02
# following three lines are for debugging
export LD_LIBRARY_PATH=$PUBCHEMQCTOPDIR/pkg/openbabel/lib:$PUBCHEMQCTOPDIR/pkg/lib64:$LD_LIBRARY_PATH
export PATH=${JOBTMPDIR}/pkg/bin:$PUBCHEMQCTOPDIR/pkg/openbabel/bin:$PATH:/opt/system/app/gaussian16/c02/:/opt/system/app/gaussian16/c02/bsd/
export BABEL_LIBDIR=/LARGE0/hp260098/pubchemqc//pkg/openbabel/lib/openbabel/3.1.0/


which formchk

strip_fchk_fields() {
    local fchk="$1"
    [ -f "$fchk" ] || return 0
    awk '
    function start_skip(line, nstr) {
        if (match(line, /N=[[:space:]]*[0-9]+/)) {
            nstr = substr(line, RSTART, RLENGTH)
            gsub(/[^0-9]/, "", nstr)
            skip_n = nstr + 0
            return 1
        }
        return 0
    }
    /^Alpha MO coefficients[[:space:]]+R[[:space:]]+N=/ { start_skip($0); next }
    /^Orthonormal basis[[:space:]]+R[[:space:]]+N=/ { start_skip($0); next }
    /^Magnetic Field P1 \(GIAO\)[[:space:]]+R[[:space:]]+N=/ { start_skip($0); next }
    skip_n > 0 { skip_n -= NF; next }
    { print }
    ' "$fchk" > "$fchk.tmp" && mv "$fchk.tmp" "$fchk"
}

mkdir -p ${JOBTMPDIR}
hostname
pwd
cd $moledir
ls
cat ${filename}.xyz

# The CREST program outputs an xyz file with the elements written in uppercase, and since openbabel cannot read elements written in uppercase, the following elements are required.
cat ${filename}.xyz | tr '[A-Z]' '[a-z]' > l
mv l ${filename}.xyz

number=$(echo "$moledir" | sed 's/^0*//')
start_value=$(( (number-1) / 25000 * 25000 + 1))
end_value=$((start_value + 25000 - 1))
upper=$(printf "%012d" $start_value)
lower=$(printf "%012d" $end_value)

######################################################
# Geom opt/freq calculation (wB97X-D/def2-SVP) start #
######################################################
if [ ! -e ${JOBTMPDIR}/$moledir/.done.${molecule_optfreq} ]; then
obabel --title "$filename_base Gaussian16 wB97X-D/def2-SVP opt freq nosymm" -ixyz ${filename}.xyz -O ${molecule_optfreq}.gjf
sed -i '2d' ${molecule_optfreq}.gjf
sed -i "s/\!Put Keywords Here, check Charge and Multiplicity./\# wB97XD\/gen opt=tight freq=raman/" ${molecule_optfreq}.gjf
sed -i "1i%nproc=$numofprocs" ${molecule_optfreq}.gjf
sed -i "2i%chk=${molecule_optfreq}.chk" ${molecule_optfreq}.gjf
sed -i "7c 0 1" ${molecule_optfreq}.gjf
echo "@/LARGE0/hp260098/pubchemqc/pkg/g16_basis/def2svp.gbs" >> ${molecule_optfreq}.gjf
echo "" >> ${molecule_optfreq}.gjf
${rungaussian} ${molecule_optfreq}.gjf >& ${molecule_optfreq}.log
sed -i '/AtFile(1): \/LARGE0\/hp260098\/pubchemqc\/pkg\/g16_basis/,/Initial command:/d' ${molecule_optfreq}.log
sed -i '/The following atomic basis set will be ignored./,/\*\*\*\*/d' ${molecule_optfreq}.log
formchk -3 ${molecule_optfreq}.chk ${molecule_optfreq}.fchk
strip_fchk_fields ${molecule_optfreq}.fchk
if ls core-formchk.* 1> /dev/null 2>&1; then
    echo "'core-formchk.*' files found. Will not delete '*.chk' files."
    rm -f *.fchk
else
    # If no 'core-formchk.*' files are found, delete all '*.chk' files
    echo "'core-formchk.*' files not found. Deleting '*.chk' files..."
    rm -f *.chk
fi
rm fort.7 core-* Gau*
xz -T$numofprocs ${molecule_optfreq}.*
mkdir -p ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir
cp ${molecule_optfreq}.* ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/
touch ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/.done.${molecule_optfreq}
fi
unxz ${molecule_optfreq}.log.xz
######################################################
# Geom opt/freq calculation (wB97X-D/def2-SVP) end   #
######################################################

##################################
# cation def2-SVPD wB97X-D start #
##################################
if [ ! -e ${JOBTMPDIR}/$moledir/.done.${molecule_cation} ]; then
obabel --title "$filename_base Gaussian16 cation wB97X-D/def2-SVPD//wB97X-D/def2-SVP" -ig09 ${molecule_optfreq}.log -o gjf -O ${molecule_cation}.gjf
sed -i '2d' ${molecule_cation}.gjf
sed -i "s/\!Put Keywords Here, check Charge and Multiplicity./\# wB97XD\/gen nosymm/" ${molecule_cation}.gjf
sed -i "1i%nproc=$numofprocs" ${molecule_cation}.gjf
sed -i "2i%chk=${molecule_cation}.chk" ${molecule_cation}.gjf
sed -i "7c 1 2" ${molecule_cation}.gjf
echo "@/LARGE0/hp260098/pubchemqc/pkg/g16_basis/def2svpd.gbs" >> ${molecule_cation}.gjf
echo "" >> ${molecule_cation}.gjf
${rungaussian} ${molecule_cation}.gjf >& ${molecule_cation}.log
sed -i '/AtFile(1): \/LARGE0\/hp260098\/pubchemqc\/pkg\/g16_basis/,/Initial command:/d' ${molecule_cation}.log
sed -i '/The following atomic basis set will be ignored./,/\*\*\*\*/d' ${molecule_cation}.log
formchk -3 ${molecule_cation}.chk ${molecule_cation}.fchk
strip_fchk_fields ${molecule_cation}.fchk
if ls core-formchk.* 1> /dev/null 2>&1; then
    echo "'core-formchk.*' files found. Will not delete '*.chk' files."
    rm -f *.fchk
else
    # If no 'core-formchk.*' files are found, delete all '*.chk' files
    echo "'core-formchk.*' files not found. Deleting '*.chk' files..."
    rm -f *.chk
fi
rm fort.7 core-* Gau*
xz -T$numofprocs ${molecule_cation}.*
mkdir -p ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir
cp ${molecule_cation}.* ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/
touch ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/.done.${molecule_cation}
fi
################################
# cation def2-SVPD wB97X-D end #
################################

##################################
# anion def2-SVPD wB97X-D start #
##################################
if [ ! -e ${JOBTMPDIR}/$moledir/.done.${molecule_anion} ]; then
obabel --title "$filename_base Gaussian16 anion wB97X-D/def2-SVPD//wB97X-D/def2-SVP" -ig09 ${molecule_optfreq}.log -o gjf -O ${molecule_anion}.gjf
sed -i '2d' ${molecule_anion}.gjf
sed -i "s/\!Put Keywords Here, check Charge and Multiplicity./\#wB97XD\/gen nosymm/" ${molecule_anion}.gjf
sed -i "1i%nproc=$numofprocs" ${molecule_anion}.gjf
sed -i "2i%chk=${molecule_anion}.chk" ${molecule_anion}.gjf
sed -i "7c -1 2" ${molecule_anion}.gjf
echo "@/LARGE0/hp260098/pubchemqc/pkg/g16_basis/def2svpd.gbs" >> ${molecule_anion}.gjf
echo "" >> ${molecule_anion}.gjf
${rungaussian} ${molecule_anion}.gjf >& ${molecule_anion}.log
sed -i '/AtFile(1): \/LARGE0\/hp260098\/pubchemqc\/pkg\/g16_basis/,/Initial command:/d' ${molecule_anion}.log
sed -i '/The following atomic basis set will be ignored./,/\*\*\*\*/d' ${molecule_anion}.log
formchk -3 ${molecule_anion}.chk ${molecule_anion}.fchk
strip_fchk_fields ${molecule_anion}.fchk
if ls core-formchk.* 1> /dev/null 2>&1; then
    echo "'core-formchk.*' files found. Will not delete '*.chk' files."
    rm -f *.fchk
else
    # If no 'core-formchk.*' files are found, delete all '*.chk' files
    echo "'core-formchk.*' files not found. Deleting '*.chk' files..."
    rm -f *.chk
fi
rm fort.7 core-* Gau*
xz -T$numofprocs ${molecule_anion}.*
mkdir -p ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir
cp ${molecule_anion}.* ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/
touch ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/.done.${molecule_anion}
fi
################################
# anion def2-SVPD wB97X-D  end #
################################

#################################
# TDDFT def2-SVPD wB97X-D start #
#################################
if [ ! -e ${JOBTMPDIR}/$moledir/.done.${molecule_tddft} ]; then
obabel --title "$filename_base Gaussian16 TD-DFT wB97X-D/def2-SVPD//wB97X-D/def2-SVP" -ig09 ${molecule_optfreq}.log -o gjf -O ${molecule_tddft}.gjf
sed -i '2d' ${molecule_tddft}.gjf
#iop(3/33)=1 -> print AO overlap
#iop(9/40=2) -> print TDDDFT coeff > 10^-2
sed -i "s/\!Put Keywords Here, check Charge and Multiplicity./\# wB97XD\/gen TD=(nstates=10,singlets,triplets) nosymm iop\(3\/33=1\) iop\(9\/40=2\)/" ${molecule_tddft}.gjf
sed -i "1i%nproc=$numofprocs" ${molecule_tddft}.gjf
sed -i "2i%chk=${molecule_tddft}.chk" ${molecule_tddft}.gjf
sed -i "7c 0 1" ${molecule_tddft}.gjf
echo "@/LARGE0/hp260098/pubchemqc/pkg/g16_basis/def2svpd.gbs" >> ${molecule_tddft}.gjf
echo "" >> ${molecule_tddft}.gjf
${rungaussian} ${molecule_tddft}.gjf >& ${molecule_tddft}.log
sed -i '/AtFile(1): \/LARGE0\/hp260098\/pubchemqc\/pkg\/g16_basis/,/Initial command:/d' ${molecule_tddft}.log
sed -i '/The following atomic basis set will be ignored./,/\*\*\*\*/d' ${molecule_tddft}.log
formchk -3 ${molecule_tddft}.chk ${molecule_tddft}.fchk
strip_fchk_fields ${molecule_tddft}.fchk
if ls core-formchk.* 1> /dev/null 2>&1; then
    echo "'core-formchk.*' files found. Will not delete '*.chk' files."
    rm -f *.fchk
else
    # If no 'core-formchk.*' files are found, delete all '*.chk' files
    echo "'core-formchk.*' files not found. Deleting '*.chk' files..."
    sed '/G to E trans densities/,/^[A-Za-z]/{/^[A-Za-z]/!d}' ${molecule_tddft}.fchk | grep -v 'G to E trans densities' > ll ; mv ll ${molecule_tddft}.fchk 
    sed '/Excited state densities/,/^[A-Za-z]/{/^[A-Za-z]/!d}' ${molecule_tddft}.fchk | grep -v 'Excited state densities' > ll ; mv ll ${molecule_tddft}.fchk 
    rm -f *.chk
fi
rm fort.7 core-* Gau*
xz -T$numofprocs ${molecule_tddft}.*
mkdir -p ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir
cp ${moledir}.gas.xyz ${molecule_tddft}.* ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/
touch ${JOBTMPDIR}/00done/Compound_${upper}_${lower}/$moledir/.done.${molecule_tddft}
fi
#################################
# TDDFT def2-SVPD wB97X-D end   #
#################################
cd ..
rm -rf $moledir

#!/bin/bash -x

### remove unnecessary stuffs for GW hokusai ###
unset MKLROOT IPPROOT INTEL_LICENSE_FILE GDBSERVER_MIC LIBRARY_PATH FPATH MIC_LD_LIBRARY_PATH
unset MIC_LIBRARY_PATH MANPATH CPATH NLSPATH TBBROOT GDB_CROSS MPM_LAUNCHER
unset INTEL_PYTHONHOME INFOPATH INCLUDE I_MPI_ROOT _LMFILES_ I_MPI_HYDRA_HOST_FILE I_MPI_PIN
### remove unnecessary stuffs for GW hokusai ###

# Get the node name passed as argument
NODE_ARG="$1"

# Get the current hostname
CURRENT_HOST=$(hostname)

# Check if node argument is provided and doesn't match current hostname
if [ -n "$NODE_ARG" ] && [ "$NODE_ARG" != "$CURRENT_HOST" ]; then
    echo "This job is assigned to node $NODE_ARG but is running on $CURRENT_HOST. Exiting."
    exit 0
fi

# If we've reached here, either no node was specified or we're on the right node
# Shift the arguments to remove the node name (if it was provided)
if [ -n "$NODE_ARG" ]; then
    shift
fi

set -x

TIMEOUT_JOB_SECOND=%%TIMEOUT_JOB_SECOND%%
JOBS=112
PROCS=1
date "+%Y%m%d %H:%M:%S"
_DATE=`date "+%Y%m%d"`
__START_TIME=`date +%s`

export PUBCHEMQCTOPDIR=/LARGE0/hp260098/pubchemqc/
#export JOBTMPDIR=/tmp/noraneko/%%_DATE%%/%%CHUNKNAME%%/
export JOBTMPDIR=$PUBCHEMQCTOPDIR/noraneko/00tmp/%%_DATE%%/%%CHUNKNAME%%/

if [ -z "${JOBTMPDIR}" ]; then
    echo "JOBTMPDIR 環境変数が空です。スクリプトを終了します。"
    exit 1
fi

STAMPFILE="${JOBTMPDIR}/.stamp_done"

# If the stamp file already exists, skip execution
if [ -f "$STAMPFILE" ]; then
    echo "Job already executed (${STAMPFILE}). Exiting."
    exit 0
fi

rm -rf ${JOBTMPDIR}
/bin/mkdir -p ${JOBTMPDIR}
touch "$STAMPFILE"

cd ${JOBTMPDIR}
CHUNKFULLDIR=$PUBCHEMQCTOPDIR/noraneko/00work/%%_DATE%%/%%CHUNKNAME%%
_DATE=%%_DATE%%
CHUNKBASENAME=`basename $CHUNKFULLDIR`
cp -r $CHUNKFULLDIR/[0-9]* . #do not copy do_chunk.sh and do_chunk.sh.oxxxx (log file)
cp $PUBCHEMQCTOPDIR/noraneko/run_g16_camphor.sh .

export LD_LIBRARY_PATH=$PUBCHEMQCTOPDIR/pkg/openbabel/lib:$PUBCHEMQCTOPDIR/pkg/lib64:$LD_LIBRARY_PATH
export PATH=${JOBTMPDIR}/pkg/bin:$PUBCHEMQCTOPDIR/pkg/bin:$PATH

/bin/mkdir -p $PUBCHEMQCTOPDIR/noraneko/00stamp/${_DATE}
/usr/bin/touch $PUBCHEMQCTOPDIR/noraneko/00stamp/${_DATE}/PROCESSING_%%CHUNKNAME%%

SORT_BY="size"

if [ "$SORT_BY" = "weight" ]; then
    DIRS=$(cd "$CHUNKFULLDIR" && ls -d [0-9]* | sort -k2n | grep -v sh)
    rm -f WEIGHTLIST
    for dir in $DIRS; do
	cat "${dir}/${dir}.gas.xyz" | tr '[A-Z]' '[a-z]' > l
	mv l "${dir}/${dir}.gas.xyz"
	molecular_weight=$(obprop "${dir}/${dir}.gas.xyz" 2>/dev/null | grep "exact_mass" | awk '{print $2}')
	echo "${dir} $molecular_weight" >> WEIGHTLIST
    done
    sort -k2n WEIGHTLIST > ll && mv ll WEIGHTLIST
    DIRS=$(cat WEIGHTLIST | awk '{print $1}')
elif [ "$SORT_BY" = "size" ]; then
    DIRS=$(cd "$CHUNKFULLDIR" && ls -d [0-9]* | grep -v sh)
    rm -f FILESIZE
    for dir in $DIRS; do
	file_size=$(stat -c%s "${CHUNKFULLDIR}/${dir}/${dir}.gas.xyz")
	echo "${dir} $file_size" >> FILESIZE
    done
    sort -k2n FILESIZE > ll && mv ll FILESIZE
    DIRS=$(cat FILESIZE | awk '{print $1}')
else
    echo "SORT_BY変数を 'weight' または 'size' に設定してください。"
    exit 1
fi

/usr/bin/time timeout -s9 $TIMEOUT_JOB_SECOND parallel --delay $(shuf -i 1-2 -n 1) --jobs $JOBS "/usr/bin/time bash -x run_g16_camphor.sh {} $PROCS >& {}.all.log" ::: $DIRS

if [ -e ${JOBTMPDIR}/00done/ ]; then
    cd ${JOBTMPDIR}/00done/ 
    DIRS=`ls -d */ | sed 's/\///g' `
    for _dir in $DIRS; do
        cd ${JOBTMPDIR}/00done
        tar cvf - ${_dir} | xz -T 112 > ${_dir}.${CHUNKBASENAME}.tar.xz
        /bin/mkdir -p $PUBCHEMQCTOPDIR/noraneko/00done_new/${_dir}
        A=`tar tvf ${_dir}.${CHUNKBASENAME}.tar.xz | grep xyz | wc -l`
        echo $A ${_dir}.${CHUNKBASENAME}.tar.xz > ${_dir}.${CHUNKBASENAME}.tar.xz.counts
        md5sum ${_dir}.${CHUNKBASENAME}.tar.xz  > ${_dir}.${CHUNKBASENAME}.tar.xz.md5sum
        /bin/mkdir -p $PUBCHEMQCTOPDIR/noraneko/00done_new/${_dir}
        mv ${_dir}.${CHUNKBASENAME}.tar.xz* $PUBCHEMQCTOPDIR/noraneko/00done_new/${_dir}/
    done
fi 

mv $PUBCHEMQCTOPDIR/noraneko/00stamp/${_DATE}/PROCESSING_%%CHUNKNAME%% $PUBCHEMQCTOPDIR/noraneko/00stamp/${_DATE}/DONE_%%CHUNKNAME%%
rm -rf $PUBCHEMQCTOPDIR/noraneko/00work/%%_DATE%%/%%CHUNKNAME%%

cd 
rm -rf ${JOBTMPDIR}

__END_TIME=`date +%s`
__ELAPSED=$(( $__END_TIME - $__START_TIME ))
date "+%Y%m%d %H:%M:%S"

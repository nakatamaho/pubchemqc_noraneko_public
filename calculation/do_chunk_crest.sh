#!/bin/sh -x
#PJM -L rscunit=bwmpc
#PJM -L rscgrp=batch
#PJM -L elapse=%%ELAPSE%%
#PJM -L vnode=1
#PJM -L vnode-core=40
#PJM -j

### remove unnecessary stuffs for GW hokusai ###
unset MKLROOT IPPROOT INTEL_LICENSE_FILE GDBSERVER_MIC LIBRARY_PATH FPATH MIC_LD_LIBRARY_PATH
unset MIC_LIBRARY_PATH MANPATH CPATH NLSPATH TBBROOT MODULEPATH GDB_CROSS LOADEDMODULES MPM_LAUNCHER
unset INTEL_PYTHONHOME INFOPATH INCLUDE I_MPI_ROOT _LMFILES_ I_MPI_HYDRA_HOST_FILE I_MPI_PIN
### remove unnecessary stuffs for GW hokusai ###

export LD_LIBRARY_PATH=/lib64

_CHUNK=%%CHUNK%%
__CHUNK=`basename $_CHUNK`

TIMEOUT_JOB_SECOND=%%TIMEOUT_JOB_SECOND%%
JOBS=2
THREADS=40
_DATE=`date "+%Y%m%d"`
__START_TIME=`date +%s`

source /home/maho/pubchemqc/pubchemqc_settings.sh

_CHUNKMD5=`md5sum $PUBCHEMQCTOPDIR/kuroneko/01chunks/${__CHUNK} | awk '{print $1}'`
declare -a array=();
array=(${__CHUNK//_/ });
last_index=`expr ${#array[@]} - 1`
CHUNKMD5=${array[${last_index}]}

if [ x"$_CHUNKMD5" != x"$CHUNKMD5" ]; then
    echo "Wrong md5"
    exit 0
fi 
donestampcount=`ls $PUBCHEMQCTOPDIR/kuroneko/00stamp/*/DONE_${__CHUNK} | wc -l` 
if [ x"$donestampcount" != x"0" ]; then
    echo "Already done"
    exit 0
fi

processingstampcount=`ls $PUBCHEMQCTOPDIR/kuroneko/00stamp/*/PROCESSING_${__CHUNK} | wc -l` 
if [ x"$processingstampcount" != x"0" ]; then
    echo "Processing by other job"
    exit 0
fi

rm -rf /dev/shm/*
rm -rf $PUBCHEMQCRAMDISKDIR
/bin/mkdir -p $PUBCHEMQCRAMDISKDIR

cd $PUBCHEMQCRAMDISKDIR
CHUNK=$PUBCHEMQCTOPDIR/kuroneko/01chunks/${__CHUNK}
CHUNKBASENAME=`basename $CHUNK`
cp $CHUNK .
cp $PUBCHEMQCTOPDIR/kuroneko/setupdir.py .
cp $PUBCHEMQCTOPDIR/kuroneko/runqc_xtbandcrest.sh .
cp $PUBCHEMQCTOPDIR/pkg/bin/

export LD_LIBRARY_PATH=$PUBCHEMQCRAMDISKDIR/pkg/lib64:$LD_LIBRARY_PATH
export PATH=$PUBCHEMQCRAMDISKDIR/pkg/bin:$PATH

/bin/mkdir -p $PUBCHEMQCTOPDIR/kuroneko/00stamp/${_DATE}
/usr/bin/touch $PUBCHEMQCTOPDIR/kuroneko/00stamp/${_DATE}/PROCESSING_${__CHUNK}

split -l 1 $CHUNKBASENAME a_
python3 setupdir.py

# sort by molecular weight. lighter molecules run faster than heavier molecules
ls  */*mw* | sed -e 's/_/ /g' -e 's/\// /g' | awk '{print $1 " " $3}' | sort -k2g  > __cidlist
cat __cidlist | awk '{print $1}'>  _cidlist

DIRS=`cat _cidlist`
/usr/bin/time timeout -s9 $TIMEOUT_JOB_SECOND parallel --jobs $JOBS "/usr/bin/time bash -x runqc_xtbandcrest.sh {} $THREADS >& {}.all.log" ::: $DIRS
#for _dir in $DIRS; do
#    /usr/bin/time timeout -s9 $TIMEOUT_JOB_SECOND bash -x runqc_xtbandcrest.sh ${_dir} >& ${_dir}/${_dir}.all.log 
#done

if [ -e $PUBCHEMQCRAMDISKDIR/00done/ ]; then
    cd $PUBCHEMQCRAMDISKDIR/00done/ 
    DIRS=`ls -d */ | sed 's/\///g' `
    for _dir in $DIRS; do
        cd $PUBCHEMQCRAMDISKDIR/00done
        tar cvfz ${_dir}.${CHUNKBASENAME}.tar.gz ${_dir}
        /bin/mkdir -p $PUBCHEMQCTOPDIR/kuroneko/00done/${_dir}
        mv ${_dir}.${CHUNKBASENAME}.tar.gz $PUBCHEMQCTOPDIR/kuroneko/00done/${_dir}/${_dir}.${_DATE}.${CHUNKMD5}.tar.gz
    done
fi 
cd $PUBCHEMQCRAMDISKDIR/
CHUNKNAME=`echo ${__CHUNK} | sed "s/_$CHUNKMD5//g"`
notyetjsons=`ls 0*/[0-9]*[0-9].json | wc -l` 
if [ x"$notyetjsons" != x"0" ]; then
    mkdir -p $PUBCHEMQCTOPDIR/kuroneko/00notyet/${_DATE}
    cat 0*/[0-9]*[0-9].json > $PUBCHEMQCTOPDIR/kuroneko/00notyet/${_DATE}/${__CHUNK}_notyet
    NOTYETCHUNKMD5=`md5sum $PUBCHEMQCTOPDIR/kuroneko/00notyet/${_DATE}/${__CHUNK}_notyet | awk '{print $1}'`  
    mv $PUBCHEMQCTOPDIR/kuroneko/00notyet/${_DATE}/${__CHUNK}_notyet $PUBCHEMQCTOPDIR/kuroneko/00notyet/${_DATE}/${__CHUNK}_notyet_${NOTYETCHUNKMD5}
fi

rm -rf /dev/shm/*
mv $PUBCHEMQCTOPDIR/kuroneko/00stamp/${_DATE}/PROCESSING_${__CHUNK} $PUBCHEMQCTOPDIR/kuroneko/00stamp/${_DATE}/DONE_${__CHUNK}
rm $PUBCHEMQCTOPDIR/kuroneko/01chunks/$__CHUNK
__END_TIME=`date +%s`
__ELAPSED=$(( $__END_TIME - $__START_TIME ))


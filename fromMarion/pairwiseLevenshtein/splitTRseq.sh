#!/bin/bash -l


inputFile=$1
#inputFile="Tps_cleaned_input.txt"

nSeqPerBlock=$2

echo STARTING AT `date`
echo "Will split ${inputFile}\n into chuncks of ${nSeqPerBlock} TR sequences per block"

curPath=`dirname $inputFile`

rm ${splitDir}inputSeq_block_* 2> /dev/null
srcDir=${PWD}
cd ${curPath}
mkdir -p split

splitDir=${curPath}"/split/"

##split input file in N chuncks (of nSeqPerBlock sequences per block) 
split -d -l ${nSeqPerBlock} ${inputFile} ${splitDir}inputSeq_block_ --additional-suffix=".txt" --suffix-length=4

wc -l ${inputFile} 
wc -l ${splitDir}/inputSeq_block_*

echo `ls ${splitDir}/inputSeq_block_*|wc -l`" files to treat" 
echo "Done!"

cd ${srcDir}

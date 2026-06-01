#!/bin/bash -l

curSpecie="Tps"

mkdir -p logs/Levenshtein_allTRs/

outdir="pairwiseLevenstein/allTRs/${curSpecie}/Levenshtein_allTRs/"
mkdir -p ${outdir}

for curBlock_i in `ls ./split/inputSeq_block_*`; do
	#echo ${curBlock_i}
	i=$(echo `basename ${curBlock_i}`| sed 's/inputSeq_block_//' | sed 's/.txt//')
	ii=$(echo $i | sed 's/^0*//')
	for curBlock_j in `ls /scratch/mleleu/Tanja/TR_annotation/${curSpecie}*/split/inputSeq_block_*`; do
	       #echo ${curBlock_j}
		j=$(echo `basename ${curBlock_j}`| sed 's/inputSeq_block_//' | sed 's/.txt//')
		jj=$(echo $j | sed 's/^0*//')
		if [[ "$ii" -le "$jj" ]]; then 
			jobName=${curSpecie}"_TR_LD_PPCM_"${i}"_"${j}
			logfile="logs/Levenshtein_allTRs/${jobName}.log"
			errfile="logs/Levenshtein_allTRs/${jobName}.err"
			curOutfile="${outdir}/outSeq_block_${i}_${j}.out"

			if ! [ -f ${curOutfile} ]; then
			  y=`cut -d' ' -f4 runningJobs.list | grep -c $curOutfile `
			  if [[ "$y" -eq 0 ]]; then
			    #call sbatch...
			    reqTime="72:00:00"; 
			    fromSeq=`head -n1 ${curBlock_i} | cut -f1| sed 's/>seq_//'`
			   echo "Will call:sbatch --job-name=${jobName} --output=${logfile} --error=${errfile}  call_single_leveinstein_perBlocks_PPCMopt_fromSeq.run ${curBlock_i} ${curBlock_j} ${curOutfile} ${fromSeq}"
			   sbatch --job-name=${jobName} --output=${logfile} --error=${errfile} call_single_leveinstein_perBlocks_PPCMopt_fromSeq.run ${curBlock_i} ${curBlock_j} ${curOutfile} ${fromSeq}

			  else
				  echo "Already submitted:${curOutfile}"
		  	  fi
			else
			  echo "Exists:$curOutfile"
			fi
		fi
	done
done



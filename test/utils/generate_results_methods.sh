collect_final_estimate()
{
	local DATASET=${1}
	local EXTFILE=${2}
	local OUTFILE=${3}

	# first run needs a header
	local NEEDHEADER=0
	if [ ! -f "${OUTFILE}" ]; then
		NEEDHEADER=1
	fi

	# extract the final line
	gawk '{
		if ('${NEEDHEADER}' && $1 == "ITERATION")
			printf("DATASET %s\n", $0)
		if ($1 == -1000000000)
			lastline = $0
	}
	END {
		printf("'${DATASET}' %s\n", lastline)
	}' <"${EXTFILE}" >>"${OUTFILE}"
}

collect_final_estimate_lower()
{
	local DATASET=${1}
	local EXTFILE=${2}
	local OUTFILE=${3}

	# first run needs a header
	local NEEDHEADER=0
	if [ ! -f "${OUTFILE}" ]; then
		NEEDHEADER=1
	fi

	# extract the final line
	gawk '{
		if ('${NEEDHEADER}' && $1 == "ITERATION")
			printf("DATASET %s\n", $0)
		if ($1 == -2000000008)
			lastline = $0
	}
	END {
		printf("'${DATASET}' %s\n", lastline)
	}' <"${EXTFILE}" >>"${OUTFILE}"
}

collect_final_estimate_upper()
{
	local DATASET=${1}
	local EXTFILE=${2}
	local OUTFILE=${3}

	# first run needs a header
	local NEEDHEADER=0
	if [ ! -f "${OUTFILE}" ]; then
		NEEDHEADER=1
	fi

	# extract the final line
	gawk '{
		if ('${NEEDHEADER}' && $1 == "ITERATION")
			printf("DATASET %s\n", $0)
		if ($1 == -2000000009)
			lastline = $0
	}
	END {
		printf("'${DATASET}' %s\n", lastline)
	}' <"${EXTFILE}" >>"${OUTFILE}"
}

###################
# NONMEM estimation
nonmem()
{
	DATASET=${1}
	RUNNAME=${FUNCNAME[0]}
	
	MAXNUMBERNODES=$(($(nproc --all) - 4))
	NUMBERNODES="${DO_NONMEM_RUN_NODES:-${MAXNUMBERNODES}}"

	cat >control.${DATASET}.txt <<-CONTROLFILE
	${NONMEM_MODEL_PREFIX}
	\$DATA "simdata/data.${DATASET}.txt" IGNORE=@
	${NONMEM_MODEL_CODE}
	${NONMEM_MODEL_INITIAL}
	\$ESTM SIG=5 MAX=5000 METHOD=1 INTERACT NOABORT POSTHOC PRINT=1
CONTROLFILE
	cat control.${DATASET}.txt
	start=$(date +%s%3N)
	${DO_NONMEM_SCRIPT} "control.${DATASET}.txt" "${NUMBERNODES}"
	end=$(date +%s%3N)
	runtime=$((end - start))
	echo "${DATASET} $runtime" >> "${SCRIPTNAME}.${RUNNAME}.runtime_ms.txt"
    
	# collect NONMEM results and cleanup
	collect_final_estimate "${DATASET}" "control.${DATASET}.ext" "${SCRIPTNAME}.${RUNNAME}.txt"
	rm control.*
	rm gfortran.txt
	rm nmpathlist.txt
}

###################
# NONMEM SAEM estimation
nonmem_saem()
{
	DATASET=${1}
	RUNNAME=${FUNCNAME[0]}
	
	MAXNUMBERNODES=$(($(nproc --all) - 4))
	NUMBERNODES="${DO_NONMEM_RUN_NODES:-${MAXNUMBERNODES}}"

	local BASE_ESTIM="\$EST METHOD=SAEM INTERACTION NBURN=1000 NITER=500 ISAMPLE=2 CTYPE=3 PRINT=50 NOABORT SEED=12345"

	cat >control.${DATASET}.txt <<-CONTROLFILE
	${NONMEM_MODEL_PREFIX}
	\$DATA "simdata/data.${DATASET}.txt" IGNORE=@
	${NONMEM_MODEL_CODE}
	${NONMEM_SAEM_MODEL_INITIAL:-${NONMEM_MODEL_INITIAL}}
	${NONMEM_MODIFIED_ESTIM:-${BASE_ESTIM}}

CONTROLFILE
	cat control.${DATASET}.txt
	start=$(date +%s%3N)
	${DO_NONMEM_SCRIPT} "control.${DATASET}.txt" "${NUMBERNODES}"
	end=$(date +%s%3N)
	runtime=$((end - start))
	echo "${DATASET} $runtime" >> "${SCRIPTNAME}.${RUNNAME}.runtime_ms.txt"
	
	# collect NONMEM results and cleanup
	collect_final_estimate "${DATASET}" "control.${DATASET}.ext" "${SCRIPTNAME}.${RUNNAME}.txt"
	rm control.*
	rm gfortran.txt
	rm nmpathlist.txt

}

###################
# GRONMEM estimation
openpmx()
{
	DATASET=${1}
	RUNNAME=${FUNCNAME[0]}

	MAXNUMBERNODES=$(($(nproc --all) - 4))
	NUMBERNODES="${DO_NONMEM_RUN_NODES:-${MAXNUMBERNODES}}"
	echo nnodes ${NUMBERNODES} >openpmx_nodes.txt

	cat >control.${DATASET}.gr <<-CONTROLFILE
	\$DATA("simdata/data.${DATASET}.txt")
	${OPENPMX_MODEL_INITIAL}
//	openpmx.nthread = ${NUMBERNODES};
	estimate();
CONTROLFILE
	cat control.${DATASET}.gr
	start=$(date +%s%3N)
	../../openpmx control.${DATASET}.gr
	end=$(date +%s%3N)
	runtime=$((end - start))
	echo "${DATASET} $runtime" >> "${SCRIPTNAME}.${RUNNAME}.runtime_ms.txt"

	# collect GRONMEM results and cleanup
	collect_final_estimate "${DATASET}" "control.${DATASET}.gr.ext" "${SCRIPTNAME}.${RUNNAME}.txt"
#	collect_final_estimate_lower "${DATASET}" "control.${DATASET}.gr.cov.ext" "${SCRIPTNAME}.${RUNNAME}.lower.txt"
#	collect_final_estimate_upper "${DATASET}" "control.${DATASET}.gr.cov.ext" "${SCRIPTNAME}.${RUNNAME}.upper.txt"
	rm control.*
}

###################
# validate method, same as openpmx
validate()
{
	DATASET=${1}
	RUNNAME=${FUNCNAME[0]}

	MAXNUMBERNODES=$(($(nproc --all) - 4))
	NUMBERNODES="${DO_NONMEM_RUN_NODES:-${MAXNUMBERNODES}}"
	echo nnodes ${NUMBERNODES} >openpmx_nodes.txt

	cat >control.${DATASET}.gr <<-CONTROLFILE
	\$DATA("simdata/data.${DATASET}.txt")
	${OPENPMX_MODEL_INITIAL}
//	openpmx.nthread = ${NUMBERNODES};
//	estimate(.stage1.laplace=true);
	estimate(.stage1.eigensample=true);
CONTROLFILE
	cat control.${DATASET}.gr
	start=$(date +%s%3N)
	../../openpmx control.${DATASET}.gr
	end=$(date +%s%3N)
	runtime=$((end - start))
	echo "${DATASET} $runtime" >> "${SCRIPTNAME}.${RUNNAME}.runtime_ms.txt"

	# collect GRONMEM results and cleanup
	collect_final_estimate "${DATASET}" "control.${DATASET}.gr.ext" "${SCRIPTNAME}.${RUNNAME}.txt"
#	collect_final_estimate_lower "${DATASET}" "control.${DATASET}.gr.cov.ext" "${SCRIPTNAME}.${RUNNAME}.lower.txt"
#	collect_final_estimate_upper "${DATASET}" "control.${DATASET}.gr.cov.ext" "${SCRIPTNAME}.${RUNNAME}.upper.txt"
	rm control.*
}

###################
# find if run has been done before
run_exists()
{
	DATASET="${1}"

	if [ -f "${SCRIPTNAME}.${METHODNAME}.txt" ]; then
		gawk '{
			if ($1 == "'${DATASET}'") 
				print "TRUE"
		}' <"${SCRIPTNAME}.${METHODNAME}.txt"
	fi
}


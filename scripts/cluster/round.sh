#!/bin/bash
# A round on the cluster in short commands (the user types them from an email: no long command lines). This file's
# copy in the transfer folder has the round filled in (below); it goes into <base> (~/data/fhhos4) beside the
# tarballs, then, on the login node:
#   bash ~/data/fhhos4/round.sh [email]   unpacks the trees and submits the jobs (email: PBS mails when each job
#                                         begins, ends or aborts)
#   bash ~/data/fhhos4/round.sh status    the jobs' states (Q: queued, H: held until another ends, R: running, F: done)
#   bash ~/data/fhhos4/round.sh collect   the archive to bring back (scripts/cluster/collect.sh; a running job gives
#                                         what it has written so far)
set -eu

# The round. TREES: the tarballs fhhos4-src-<tree>.tar.gz; the jobs run in the first, the others are its OTHERS.
TREES=(v1.6.0-28-g140f0042-diag)
round_jobs() {
	# submit <nodes> <walltime> [VAR=value]...: a job of run.pbs with these variables (STEPS, CTEST_ARGS, PMIN...).
	# AFTER=$build submit ...: starts when the job $build ends (it reuses its build; LAST: the job submitted last).
	# MEM=256gb submit ...: the memory per node (default 512gb). CPUS=...: the cores per node (default 128: whole `par`
	# nodes, never a shape fitted to several node types; run.pbs uses them all, one process each on several nodes).
	# The shape: the build alone in a short job, then all the measurements at the same time, each job after the build:
	# the points of a scaling step up to one node in a job of one node, the others in a job of 8 with PMIN=256.
	submit 1 00:30:00 STEPS="machine build aster_build"
	build=$LAST
	AFTER=$build submit 1 02:00:00 STEPS="machine mpi ctest memory omp" CTEST_ARGS="-R MPI_np"
	AFTER=$build submit 1 02:00:00 STEPS="machine weak strongnodes hybrid"
	AFTER=$build submit 1 02:00:00 STEPS="machine aster_scale"
	AFTER=$build submit 8 02:00:00 PMIN=256 STEPS="machine net weak strongnodes crash hybrid"
	AFTER=$build submit 8 02:00:00 STEPS="machine net coarsesweep"
	AFTER=$build submit 8 02:30:00 PMIN=256 STEPS="machine aster_probe aster_scale"
}

cd "$(dirname "$(realpath "$0")")"
first=src/${TREES[0]}
ids_file=$first/job-ids
EMAIL=

submit() {
	local nodes=$1
	local walltime=$2
	shift 2
	[ ${#TREES[@]} -eq 1 ] || set -- OTHERS="${TREES[*]:1}" "$@"
	local names
	names=$(printf '%s\n' "$@" | sed 's/=.*//' | paste -sd,)
	local place=excl
	[ "$nodes" -eq 1 ] || place=scatter:excl
	local id
	id=$(cd "$first" && env "$@" qsub ${names:+-v "$names"} \
		-l select="$nodes":ncpus=${CPUS:-128}:mpiprocs=${CPUS:-128}:mem=${MEM:-512gb} \
		-l place=$place \
		-l walltime="$walltime" \
		${EMAIL:+-m abe -M "$EMAIL"} \
		${AFTER:+-W depend=afterany:"$AFTER"} \
		scripts/cluster/run.pbs)
	echo "$id" >> "$ids_file"
	echo "Submitted $id: $nodes node(s), $walltime, $*"
	LAST=$id
}

case ${1:-} in
status) qstat -x $(cat "$ids_file") ;;
collect) bash "$first/scripts/cluster/collect.sh" $(cat "$ids_file") ;;
"" | *@*)
	EMAIL=${1:-}
	if [ -s "$ids_file" ]; then
		echo "Already submitted: $(tr '\n' ' ' < "$ids_file")(delete $(pwd)/$ids_file to submit again)"
		exit 1
	fi
	for tree in "${TREES[@]}"; do tar xzf "fhhos4-src-$tree.tar.gz"; done
	round_jobs
	echo "When done: bash $(pwd)/round.sh collect"
	;;
*)
	sed -n '2,10s/^# \?//p' "$0"
	exit 1
	;;
esac

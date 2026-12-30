#!/bin/bash
# Scaling of the distributed U-AMG (MPI): processes x threads per process, the processes bound to their cores (MPICH's
# -bind-to core:<threads>), elapsed setup and solve times (best of REPS, default 2) and iterations. Run nothing else
# meanwhile.
# Mind the memory: PERFORMANCE.md "Distributed memory (MPI)" gives the peak per process of the program.
#
# Usage (from build-mpi/, conda env activated): scaling_mpi.sh <output dir> <arguments of fhhos4...>
# CONFIGS: the configurations "processes,threads" (default: "1,1 1,8 2,1 2,4 4,1 4,2 8,1").
# CORES: the CPUs to use, in order (e.g. "0 1 2 3"): rank r is bound to the threads of CPUs from the r * threads-th;
# without it, -bind-to core:<threads> (mpiexec ignores a taskset mask: it would bind to the first cores anyway).
# WRAPPER: a command before fhhos4 in each process (e.g. "time -f maxrss_kB=%M"). TIMEOUT: per run (s, default 1800).
# MPIEXEC_ARGS: more options of mpiexec (e.g. "-ppn 4": the processes per node, on several nodes).
# Writes one log per run and summary.txt.
OUT=${1:?Usage: scaling_mpi.sh <output dir> <arguments of fhhos4...>}
shift
ARGS=("$@")
mkdir -p "$OUT"
: > "$OUT/summary.txt"
CONFIGS=${CONFIGS:-"1,1 1,8 2,1 2,4 4,1 4,2 8,1"}
for config in $CONFIGS; do
	np=${config%,*}; th=${config#*,}
	bind=core:$th
	if [ -n "${CORES:-}" ]; then
		cores=($CORES)
		bind=user:$(for ((r = 0; r < np; r++)); do echo "${cores[@]:r*th:th}" | tr ' ' '+'; done | paste -sd,)
	fi
	best_setup=999999; best_solve=999999
	for rep in $(seq ${REPS:-2}); do
		log="$OUT/np${np}_t${th}_r${rep}.log"
		OMP_NUM_THREADS=$th timeout ${TIMEOUT:-1800} mpiexec -n $np ${MPIEXEC_ARGS:-} -bind-to $bind ${WRAPPER:-} ./bin/fhhos4 "${ARGS[@]}" > "$log" 2>&1
		# The rows of the table after the solve: "Setup | CPU | Elapsed | ...", "Solving | ..."
		setup=$(awk -F'|' '/^Setup /{gsub(/ /,"",$3); split($3,t,":"); print t[1]*3600+t[2]*60+t[3]}' "$log")
		solve=$(awk -F'|' '/^Solving /{gsub(/ /,"",$3); split($3,t,":"); print t[1]*3600+t[2]*60+t[3]}' "$log")
		its=$(grep -m1 -oE "^[0-9]+ iterations" "$log")
		[ -n "$setup" ] && best_setup=$(echo "$setup $best_setup" | awk '{print ($1<$2)?$1:$2}')
		[ -n "$solve" ] && best_solve=$(echo "$solve $best_solve" | awk '{print ($1<$2)?$1:$2}')
	done
	echo "$np processes x $th threads: setup $best_setup s, solve $best_solve s, $its" | tee -a "$OUT/summary.txt"
done

#!/bin/bash
# Resume a build that stopped (node reset, killed job, out of time):  scripts/resume_build.sh <build>
#   1. reads the Snakemake command that build_isolated.sh recorded in <build>/launch.log (`command:` line)
#   2. runs it once with --unlock: a killed run leaves its lock in <build>/.snakemake/locks, and the next run then
#      stops with "Directory cannot be locked"
#   3. relaunches it detached from the build folder, as build_isolated.sh does (PYTHONHASHSEED=0, setsid nohup),
#      appending to <build>/snakemake.log; the recorded --rerun-incomplete reruns the jobs that were interrupted
#   4. appends "resumed: <time> host <host> pid <pid>" to launch.log (the `pid:` line of the first launch is kept)
# Refuses while a Snakemake process of this build runs on this machine (--unlock would remove its live lock). A run on
# another node cannot be seen from here: check that it is gone before resuming.
# Manual equivalent (docs/REBUILD.md section 5): cd <build>; <command> --unlock;
#   PYTHONHASHSEED=0 setsid nohup <command> >> snakemake.log 2>&1 < /dev/null &
set -euo pipefail
BDIR=${1:?usage: resume_build.sh <build>}
BDIR=$(cd "$BDIR" && pwd)
LOG="$BDIR/launch.log"
[ -f "$LOG" ] || { echo "refusing: $LOG not found (not a build_isolated.sh build)" >&2; exit 2; }
CMD=$(sed -n 's/^command: //p' "$LOG" | head -1)
REC=$(sed -n 's/^build_dir: //p' "$LOG" | head -1)
[ -n "$CMD" ] || { echo "refusing: no 'command:' line in $LOG" >&2; exit 2; }
if [ -n "$REC" ] && [ "$REC" != "$BDIR" ]; then
  echo "refusing: $LOG records build_dir $REC, not $BDIR (a moved build: its command writes to the old folder)" >&2
  exit 2
fi
if pgrep -f -- "--directory $BDIR " > /dev/null; then
  echo "refusing: a Snakemake process of $BDIR is still running on this machine (pgrep -af -- '--directory $BDIR ')" >&2
  exit 3
fi
read -r -a ARGS <<< "$CMD"
cd "$BDIR"
echo "unlocking $BDIR"
PYTHONHASHSEED=0 "${ARGS[@]}" --unlock < /dev/null
{ echo; echo "=== resumed $(date -Iseconds) on $(hostname) (scripts/resume_build.sh) ==="; } >> "$BDIR/snakemake.log"
rm -f "$BDIR/exit.status" "$BDIR/exit.status.tmp."*
PYTHONHASHSEED=0 WHOLECELL_EXIT_STATUS_FILE="$BDIR/exit.status" setsid nohup bash -c '
  "$@"
  rc=$?
  tmp="${WHOLECELL_EXIT_STATUS_FILE}.tmp.$$"
  printf "%s\n" "$rc" > "$tmp"
  mv "$tmp" "$WHOLECELL_EXIT_STATUS_FILE"
  exit "$rc"
' _ "${ARGS[@]}" >> "$BDIR/snakemake.log" 2>&1 < /dev/null &
echo "resumed: $(date -Iseconds) host $(hostname) pid $!" >> "$LOG"
echo "$BDIR"

#!/usr/bin/env bash
# remote.sh: the only entry point for running commands in the cluster repository
# Commands always run at the repository root. -T must come right after the subcommand.
# Usage:
#   ./remote.sh run    '<command>'                      run in the foreground and return its exit code
#   ./remote.sh bg     -T <task_dir> <name> '<command>'  run in the background, logged to <task_dir>/logs/<name>.log
#   ./remote.sh status -T <task_dir> <name>              show background job status and the end of its log
#   ./remote.sh wait   -T <task_dir> <name>              block until the job ends; exit with its exit code
# <task_dir> is an existing folder under tasks/, relative to the repository root, e.g. tasks/20261105_umap
set -euo pipefail

usage() { sed -n '2,9p' "$0" >&2; exit 2; }

# Host and remote path are derived from the sshfs mount that contains this script
ROOT=$(cd "$(dirname "$0")" && pwd)
read -r SRC TGT < <(findmnt -n -o SOURCE,TARGET -T "$ROOT")
[[ "$SRC" == *:* ]] || { echo "$ROOT is not on an sshfs mount" >&2; exit 2; }
HOST=${SRC%%:*}
RPATH=${SRC#*:}
RDIR=${RPATH:-.}${ROOT#"$TGT"}

remote() {
  # PATH is set explicitly because a non-interactive login shell does not read ~/.bashrc
  # PYTHONPATH puts the repository root first so that scripts can `import src`
  local setup='export PATH="$HOME/.local/bin:$PATH"'
  ssh "$HOST" "bash -lc $(printf %q "$setup; cd $(printf %q "$RDIR") && export PYTHONPATH=\"\$PWD\${PYTHONPATH:+:\$PYTHONPATH}\" && $1")"
}

# Sets TASK and NAME from: -T <task_dir> <name>
parse_task() {
  [[ "${1:-}" == -T && $# -ge 3 ]] || usage
  TASK=${2%/}
  NAME=$3
  [[ "$TASK" =~ ^tasks/[A-Za-z0-9_/-]+$ ]] || { echo "task_dir must be a folder under tasks/, using letters, digits, _, - and /" >&2; exit 2; }
  [[ "$NAME" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "job name may contain only letters, digits, underscores and hyphens" >&2; exit 2; }
}

case "${1:-}" in
  run)
    [[ $# -eq 2 ]] || usage
    remote "$2"
    ;;
  bg)
    [[ $# -eq 5 ]] || usage
    parse_task "$2" "$3" "$4"
    LOG=$TASK/logs/$NAME
    # The wrapper runs the job in its own bash, then appends an end line to the log and writes
    # the exit code to $LOG.exit through a temporary file, so a reader never sees a partial file.
    # setsid makes the wrapper's pid, saved in $LOG.pid, also the process group id of the whole job.
    WRAP="bash -c $(printf %q "$5"); code=\$?; echo \"end \$(date -Is) exit \$code\"; echo \$code > $LOG.exit.tmp && mv $LOG.exit.tmp $LOG.exit"
    remote "[ -d $TASK ] || { echo 'no such task folder: $TASK' >&2; exit 2; }
mkdir -p $TASK/logs
if [ -f $LOG.pid ] && kill -0 -- -\$(cat $LOG.pid) 2>/dev/null; then
  echo 'a job with this name is still running' >&2; exit 1
fi
rm -f $LOG.exit
echo \"start \$(date -Is) code \$(git describe --always --dirty 2>/dev/null)\" > $LOG.log
nohup setsid bash -c $(printf %q "$WRAP") >> $LOG.log 2>&1 < /dev/null &
echo \$! > $LOG.pid
echo \"started pid \$!, log $LOG.log\""
    ;;
  status)
    [[ $# -eq 4 ]] || usage
    parse_task "$2" "$3" "$4"
    LOG=$TASK/logs/$NAME
    remote "[ -d $TASK ] || { echo 'no such task folder: $TASK' >&2; exit 2; }
[ -f $LOG.pid ] || { echo 'no job $NAME in $TASK' >&2; exit 1; }
ps -s \$(cat $LOG.pid) -o pid,etime,%cpu,rss,args || echo 'job is not running'
[ -f $LOG.exit ] && echo \"exit code \$(cat $LOG.exit)\"
tail -n 40 $LOG.log"
    ;;
  wait)
    # Exits with the job's exit code, or with 2: no such job, 3: the job ended without an exit code,
    # 4: ssh failed repeatedly or the state was not recognized
    [[ $# -eq 4 ]] || usage
    parse_task "$2" "$3" "$4"
    LOG=$TASK/logs/$NAME
    INTERVAL=${REMOTE_WAIT_INTERVAL:-30}
    fails=0
    while true; do
      # Prints one of: exit <code> | running | gone | nojob
      # .exit is checked again after the process group, in case the job ended between the two checks
      if ! state=$(remote "if [ -f $LOG.exit ]; then echo exit \$(cat $LOG.exit)
elif [ ! -f $LOG.pid ]; then echo nojob
elif kill -0 -- -\$(cat $LOG.pid) 2>/dev/null; then echo running
elif [ -f $LOG.exit ]; then echo exit \$(cat $LOG.exit)
else echo gone; fi"); then
        (( ++fails >= 20 )) && { echo "ssh failed $fails times in a row" >&2; exit 4; }
        sleep "$INTERVAL"; continue
      fi
      fails=0
      case "$state" in
        running) sleep "$INTERVAL" ;;
        exit\ *) remote "tail -n 40 $LOG.log" || true; exit "${state#exit }" ;;
        gone)    remote "tail -n 40 $LOG.log" || true
                 echo "job ended without an exit code (killed, container restarted, or started before wait existed)" >&2; exit 3 ;;
        nojob)   echo "no job $NAME in $TASK" >&2; exit 2 ;;
        *)       echo "unexpected state: $state" >&2; exit 4 ;;
      esac
    done
    ;;
  *)
    usage
    ;;
esac

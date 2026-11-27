@AGENTS.md

# Remote Execution

AGENTS.md describes the project as seen from the cluster. This session runs on a local machine, so the rules below apply on top of it.

## Rule 0: No local execution

The working directory is an sshfs mount of a remote cluster. The local machine has no project environment, and running programs here reads data over the network and can corrupt files.

- The ONLY command you may run with the Bash tool is `./remote.sh` (`run`, `bg`, `status`, `wait`).
- Everything else runs on the cluster through it, including `ls`, `grep`, `find`, `wc`, `head`, `cat`, `uv`, `python`, `Rscript`, `R`, `git`, `make`, `bash -c`, `ssh`, `scp`, and `rsync`.
- Pass the remote command in single quotes. Do not chain local commands around `./remote.sh` (`&&`, `;`, `|`, `>`, `$(...)`); put pipes and redirects inside the quoted remote command.
- Local tools are limited to Read, Edit, and Write on code, text, and image files.
- If a task seems to need a local command, stop and ask me. Do not look for a workaround.
- These rules apply equally to subagents.
- A PreToolUse hook (`.claude/hooks/only-remote.sh`) enforces this. If a command is blocked, rewrite it with `./remote.sh`; do not try to get around the hook or edit `.claude/`.

## Using remote.sh

`remote.sh`, at the repository root, is the only way to run commands on the cluster. Every command shown in AGENTS.md, such as `Rscript ...`, `uv run --no-sync python ...`, and read-only `git ...`, is run by wrapping it, for example `./remote.sh run 'Rscript tasks/<task>/scripts/example.R'`.

- Commands always run at the repository root, whatever the local cwd. The examples assume the local cwd is the repository root. If it is not, call the script by its actual path.
- Short commands: `./remote.sh run '<command>'`
- Long jobs: `./remote.sh bg -T <task_dir> <name> '<command>'`, logged to `<task_dir>/logs/<name>.log`. `-T` is required and must come right after the subcommand. `<task_dir>` is the existing task or subtask folder the job belongs to, for example `./remote.sh bg -T tasks/20261105_umap umap 'uv run --no-sync python tasks/20261105_umap/scripts/umap.py'`.
- Job progress: `./remote.sh status -T <task_dir> <name>`, with the same `-T` used to start the job. Do not restart a job that is still running.
- Waiting for a job: right after `bg`, run `./remote.sh wait -T <task_dir> <name>` with the Bash tool's `run_in_background`. It exits when the job ends, and the harness then wakes you. Do not poll `status` while it runs.
- `wait` exits with the job's own exit code, or with 2 (no such job), 3 (the job ended without an exit code: killed, container restarted, or started before `wait` existed), or 4 (ssh failed repeatedly). These can coincide with the job's own codes, so read the output: a job that finished normally ends its log with `end <time> exit <code>`. After 4, or in a new session, check the job with `status` and start `wait` again if it is still running.
- To stop a job, kill its whole process group: `./remote.sh run 'kill -- -$(cat <task_dir>/logs/<name>.pid)'`. Killing only that pid leaves the job's child processes running.
- Use `./remote.sh bg -T <task_dir>` for any command expected to run longer than about two minutes, including anything that loads a full dataset.
- `remote.sh` puts the repository root on `PYTHONPATH`, so scripts can `from src.utils import ...`.
- Images such as PNG or PDF plots can be viewed with the local Read tool.
- Never open files under `data/` or large binary files anywhere in the repository with local tools. To learn the structure of a dataset, run a summary command on the cluster through `./remote.sh` (see Data in AGENTS.md).

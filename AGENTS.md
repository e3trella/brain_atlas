# Agent Instructions

## Project

Integrated single-cell atlas of the human brain across neurological and psychiatric diseases.
- Question: cell types and cell states of the human brain across diseases, compared with healthy brain
- Samples: 499 samples from datasets of 23 publications. Diseases: Healthy, MS, AD, PD, MDD, COVID-19, Huntington, FTLD, ALS, TDP, Alcohol, Drug, ASD, PTSD. Alcohol has very few samples and is likely to be excluded; ask me before including or excluding it
- Data: a mosaic of scRNA-seq, snRNA-seq, snATAC-seq and 10x Multiome (snRNA-seq + snATAC-seq)
- Tools: MIDAS for mosaic integration (Python, done in the legacy pipeline); R with Seurat v5 and Signac for downstream analysis

## Scope and Style

Keep code direct, concise, and readable. Add defensive checks, wrappers, abstractions, or configuration layers only when they solve a specific problem in the current task.

When I propose a specific approach during a discussion, do not carry it out right away. First evaluate it, explain how you would implement it, and state its strengths and weaknesses with reasons.

## Environment

- The repository lives on a remote compute cluster. The local working directory is an sshfs mount of it.
- Use local file tools only to read and edit code and text files, and to view image files, such as PNG or PDF plots. Run every command on the cluster through `./remote.sh`. Never call `ssh`, `scp`, or `rsync` directly, and never run `python`, `Rscript`, `git`, or other programs locally inside the mount.
  - Commands always run at the repository root, whatever the local cwd. Write every path in commands and scripts relative to the root, for example `data/...` for inputs and `tasks/<task>/...` for outputs. The examples assume the local cwd is the repository root. If it is not, call the script by its actual path.
  - Short commands: `./remote.sh run '<command>'`
  - Long jobs: `./remote.sh bg -T <task_dir> <name> '<command>'`, logged to `<task_dir>/logs/<name>.log`. `-T` is required and must come right after the subcommand. `<task_dir>` is the existing task or subtask folder the job belongs to, for example `./remote.sh bg -T tasks/20261105_umap umap 'uv run --no-sync python tasks/20261105_umap/scripts/umap.py'`.
  - Job progress: `./remote.sh status -T <task_dir> <name>`, with the same `-T` used to start the job. Do not restart a job that is still running.
- Commands on the cluster run as root inside a Docker container. Keep all operations inside the repository and never modify the container environment or files outside the repository.
- Set thread counts explicitly in every job, for example `OMP_NUM_THREADS`, `n_jobs`, or `future::plan()`. Use at most 16 cores.
- The user also edits code directly on the cluster, especially plotting code. Re-read a file immediately before editing it.
- Use `./remote.sh bg -T <task_dir>` for any command expected to run longer than about two minutes, including anything that loads a full dataset.

## Repository Layout

```
<repo>/
├── AGENTS.md / CLAUDE.md       project-wide agent rules
├── remote.sh                   the only way to run commands on the cluster
├── data/                       input data, read-only
├── src/                        functions reused across tasks, e.g. io.R, utils.py
└── tasks/
    └── YYYYMMDD_xxxxxx/        one folder per analysis task
        ├── TASK.md             goal, inputs, expected outputs, validation, how to run, decisions
        ├── config.yaml         all parameters of the task
        ├── scripts/            task-specific scripts
        ├── results/            all outputs of the task
        ├── logs/               background job logs, written by remote.sh
        └── YYYYMMDD_xxxxxx/    subtask with the same structure; may read its parent's results/
```

- Organize work by task, not by file type. Before writing code, check `src/` and use the functions already there instead of writing new ones. Do not change existing functions in `src/`; if one has a bug or does not fit the task, tell me and I will change it.
- Read the task's `TASK.md`, and its parent's for a subtask, before working on it. Record analysis decisions and changes of plan in `TASK.md`, not in separate files. Tasks have no README.md or decisions.md.
- Scripts find their own task folder from their path: `task_dir()` in R and `task_dir(__file__)` in Python, both from `src/`. Load parameters with `read_config()` in R or `read_config(__file__)` in Python, which read the task's own `config.yaml`. There is no global config; each task keeps all of its parameters, including data paths, in its own `config.yaml`.

## Legacy

Work before 2026-11-05 used a different layout. Leave it in place.
- `code/scripts/`: the earlier preprocessing and MIDAS integration pipeline. `code/src/r/` and `code/src/py/`: its helpers. `results/`, `archive/`, `planning/`: its outputs and notes. Read them, and source helpers from `code/src/` if useful, but do not edit or extend them.
- `parameters/`: reference files and sample sheets, read-only. Tasks refer to them by path in their `config.yaml`.
- `data/processed/Atlas_*/`: integrated objects produced by the pipeline, read-only inputs for tasks.
- Tasks created before 2026-11-05 (`20260721_preprocessing`, `20261031_micro_primed_cells`, `20261104_micro`, `20261104_TandMicro_cellchat`) keep their own layout. Follow their `plan.md` or `CLAUDE.md` instead of the `TASK.md` and `config.yaml` conventions.

## Data

- Never open files under `data/` or large binary files anywhere in the repository with local tools. This includes `*.h5ad`, `*.h5`, `*.rds`, `*.qs`, `*.loom`, `*.mtx`, `*.tsv.gz`, and `*fragments*`.
- To learn the structure of a dataset, run a command on the cluster that prints only a summary, such as dimensions, metadata columns, or label values. Never print expression matrices or full tables.
- `data/` is read-only. Everything else may be edited, except as limited for `src/` above.
- Scripts write all outputs, such as processed data, plots, and tables, to their own task's `results/` and may overwrite only their own outputs there. Do not delete or move existing files, or overwrite files produced by other scripts or tasks, without explicit approval.

## R

- Run R scripts with `Rscript`, for example `./remote.sh run 'Rscript tasks/<task>/scripts/example.R'`. Load shared code with `source("src/io.R")`. Use the default R installation; the project does not use `.Rprofile` or renv.
- Use Seurat v5 APIs, for example `Seurat::GetAssayData(layer = "counts")` rather than the deprecated `slot = "counts"`.
- When working with Seurat objects, complete the task from `obj@meta.data` where possible, for example filtering samples there, instead of subsetting or rebuilding the object.

## Python

- Run Python only through `uv run --no-sync`, for example `./remote.sh run 'uv run --no-sync python tasks/<task>/scripts/example.py'`. The `--no-sync` flag prevents uv from modifying or rebuilding the environment. `remote.sh` puts the repository root on `PYTHONPATH`, so scripts can `from src.utils import ...`.
- The project `.venv` is a symbolic link to an environment stored elsewhere. Never delete, recreate, replace, or relink `.venv` or its target.

## Dependencies

- Never install anything yourself, including R packages, Python packages, system packages, and command-line tools.
- If a dependency is missing, report it and give the exact installation command for the user to run, using `pak` for R and `uv` for Python. Continue only after the user has installed it.

## Git

- Run only read-only git commands through `./remote.sh`, such as `git status`, `git diff`, and `git log`. Never run git commands that change the working tree, the index, or history.

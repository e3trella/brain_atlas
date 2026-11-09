# Shared I/O helpers. Load with source("src/io.R").

# Task folder of the running script, i.e. the parent of its scripts/ folder.
# Works for scripts run as `Rscript tasks/<task>/scripts/<script>.R` from the repository root.
task_dir <- function() {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg) == 0) stop("task_dir() works only in scripts run with Rscript")
  dirname(dirname(sub("^--file=", "", arg[1])))
}

# Parameters from the task's own config.yaml
read_config <- function() yaml::read_yaml(file.path(task_dir(), "config.yaml"))

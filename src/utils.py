from pathlib import Path

import yaml


def task_dir(file):
    """Task folder of a script, i.e. the parent of its scripts/ folder. Call as task_dir(__file__)."""
    return Path(file).resolve().parent.parent


def read_config(file):
    """Parameters from the task's own config.yaml. Call as read_config(__file__)."""
    return yaml.safe_load((task_dir(file) / "config.yaml").read_text())

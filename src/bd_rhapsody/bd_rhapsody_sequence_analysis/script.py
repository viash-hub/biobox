import glob
import json
import os
import re
import shutil
import tempfile
from typing import Any

import psutil
import yaml
from cwltool.executors import MultithreadedJobExecutor, SingleJobExecutor
from cwltool.main import main as cwltool_main

## VIASH START
par = {
    'reads': [
        'WTAreads_R1.fq.gz',
        'WTAreads_R2.fq.gz'
    ],
    'reads_atac': None,
    'reference_archive': "Rhap_reference.tar.gz",
    'targeted_reference': None,
    'abseq_reference': None,
    'supplemental_reference': None,
    'output_dir': 'output_dir',
    'output_mudata': 'output.h5mu',
    'sample_tag_counts': None,
    'exact_cell_count': None,
    'tag_names': None,
    'run_name': "sample",
    'generate_bam': False,
    'parallel': True,
    'timestamps': False
}
meta = {
    'config': "target/executable/bd_rhapsody/bd_rhapsody_sequence_analysis/.config.vsh.yaml",
    'temp_dir': os.getenv("VIASH_TEMP"),
    'memory_mb': None,
    'cpus': None
}
## VIASH END

CWL_FILE = "/var/bd_rhapsody_cwl/v4.0/rhapsody_pipeline_4.0.cwl"

# Memory kept for cwltool itself and the OS
RESERVED_MEMORY_MB = 2000

def clean_arg(argument):
    argument["clean_name"] = argument["name"].lstrip("-")
    return argument

def read_config(path: str) -> dict[str, Any]:
    with open(path, 'r') as f:
        config = yaml.safe_load(f)
    
    config["arguments"] = [
        clean_arg(arg)
        for grp in config["argument_groups"]
        for arg in grp["arguments"]
    ]
    
    return config

def process_params(par: dict[str, Any], config: dict[str, Any]) -> dict[str, Any]:
    # check input parameters
    assert par["reads"] or par["reads_atac"], "Pass at least one set of inputs to --reads or --reads_atac."

    # checking sample prefix
    if par["run_name"] and re.search("[^A-Za-z0-9-]", par["run_name"]):
        print("--run_name should only consist of letters, numbers or hyphens. Replacing all '[^A-Za-z0-9-]' with '-'.", flush=True)
        par["run_name"] = re.sub("[^A-Za-z0-9-]", "-", par["run_name"])

    # make paths absolute
    for argument in config["arguments"]:
        arg_clean_name = argument["clean_name"]
        if not par[arg_clean_name] or not argument["type"] == "file":
            continue
        par_value = par[arg_clean_name]
        if isinstance(par_value, list):
            par_value_absolute = list(map(os.path.abspath, par_value))
        else:
            par_value_absolute = os.path.abspath(par_value)
        par[arg_clean_name] = par_value_absolute
    
    return par

def read_cgroup_values(path: str) -> list[int]:
    """Read a cgroup file. Returns an empty list if it does not exist or does not set a limit."""
    try:
        with open(path, "r") as f:
            fields = f.read().split()
    except OSError:
        return []
    # no limit is 'max' in cgroup v2 and -1 in cgroup v1
    return [int(field) for field in fields] if all(field.isdigit() for field in fields) else []

def available_memory_mb() -> int:
    """The memory that this process can use. In a container, psutil only knows the memory of the host."""
    available = [psutil.virtual_memory().available]
    for limit_file, usage_file in [
        ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.current"),
        ("/sys/fs/cgroup/memory/memory.limit_in_bytes", "/sys/fs/cgroup/memory/memory.usage_in_bytes"),
    ]:
        limit, usage = read_cgroup_values(limit_file), read_cgroup_values(usage_file)
        if limit and usage:
            available.append(limit[0] - usage[0])
    return min(available) // 2**20

def available_cpus() -> int:
    """The number of cpus that this process can use."""
    available = [len(os.sched_getaffinity(0))]
    for quota_and_period in [
        read_cgroup_values("/sys/fs/cgroup/cpu.max"),
        read_cgroup_values("/sys/fs/cgroup/cpu/cpu.cfs_quota_us") + read_cgroup_values("/sys/fs/cgroup/cpu/cpu.cfs_period_us"),
    ]:
        if len(quota_and_period) == 2:
            available.append(max(1, quota_and_period[0] // quota_and_period[1]))
    return min(available)

def get_resources(meta: dict[str, Any]) -> tuple[int, int]:
    """The memory (in MB) and number of cpus that the pipeline steps can use together."""
    total_memory = int(meta["memory_mb"] or available_memory_mb())
    memory = total_memory - RESERVED_MEMORY_MB
    if memory <= 0:
        raise ValueError(f"The pipeline needs more than {RESERVED_MEMORY_MB} MB of memory, but only {total_memory} MB is available.")
    return memory, int(meta["cpus"] or available_cpus())

def generate_config_file(par: dict[str, Any], config: dict[str, Any], meta: dict[str, Any], temp_dir: str) -> str:
    """Write the input parameters of the CWL pipeline to a file."""
    def as_cwl_file(path: str) -> dict[str, str]:
        return {"class": "File", "location": path}

    cwl_inputs = {}
    for argument in config["arguments"]:
        config_key = (argument.get("info") or {}).get("config_key") # Note: .info might be None
        value = par[argument["clean_name"]]
        # Note: 'false' needs to be passed on, e.g. 'Long_Reads' is only autodetected when it is not set
        if not config_key or value is None or value == []:
            continue
        if argument["type"] == "file":
            value = list(map(as_cwl_file, value)) if isinstance(value, list) else as_cwl_file(value)
        cwl_inputs[config_key] = value

    if meta["cpus"]:
        cwl_inputs["Maximum_Threads"] = int(meta["cpus"])

    config_file = os.path.join(temp_dir, "config.yml")
    with open(config_file, "w") as f:
        yaml.safe_dump(cwl_inputs, f, sort_keys=False)
    return config_file

def cap_resource(value: int | str, maximum: int) -> int | str:
    """Limit a resource requirement, which is a number or a JavaScript function body ('${ ... }')."""
    if isinstance(value, str):
        function_body = value.strip().removeprefix("$")
        return f"${{ return Math.min((function() {function_body})(), {maximum}); }}"
    return min(value, maximum)

def cap_resource_requirements(node: Any, memory: int, cpus: int):
    """Limit all resource requirements in a CWL document. They can be set on tools, but also on workflow steps."""
    if isinstance(node, list):
        for child in node:
            cap_resource_requirements(child, memory, cpus)
    elif isinstance(node, dict):
        if node.get("class") == "ResourceRequirement":
            for key, maximum in [("ramMin", memory), ("coresMin", cpus)]:
                if key in node:
                    node[key] = cap_resource(node[key], maximum)
        for child in node.values():
            cap_resource_requirements(child, memory, cpus)

def generate_cwl_file(memory: int, cpus: int, temp_dir: str) -> str:
    """
    Limit the resource requirements of each step to the available resources.

    The steps ask for up to 64 GB of memory. cwltool does not start a step that asks for
    more than what is available.
    """
    with open(CWL_FILE, "r") as f:
        f.readline() # skip the shebang
        cwl = json.load(f)

    cap_resource_requirements(cwl, memory, cpus)

    cwl_file = os.path.join(temp_dir, "pipeline.cwl")
    with open(cwl_file, "w") as f:
        json.dump(cwl, f, indent=2)
    return cwl_file

def run_pipeline(par: dict[str, Any], cwl_file: str, config_file: str, memory: int, cpus: int, temp_dir: str):
    cwl_args = [
        "--no-container",
        "--preserve-entire-environment",
        "--outdir", par["output_dir"],
        "--tmpdir-prefix", os.path.join(temp_dir, ""),
    ]
    if par["timestamps"]:
        cwl_args.append("--timestamps")

    if par["parallel"]:
        cwl_args.append("--parallel")
        # cwltool schedules the steps based on the resources of the host and has no
        # argument to change this, so run it from Python instead of with cwl-runner.
        executor = MultithreadedJobExecutor()
        executor.max_ram = memory
        executor.max_cores = cpus
    else:
        executor = SingleJobExecutor()

    cwl_args += [cwl_file, config_file]

    print("> cwltool " + " ".join(cwl_args), flush=True)
    exit_code = cwltool_main(argsl=cwl_args, executor=executor)
    if exit_code != 0:
        raise RuntimeError(f"The BD Rhapsody pipeline failed with exit code {exit_code}.")

def copy_outputs(par: dict[str, Any], config: dict[str, Any]):
    for arg in config["arguments"]:
        par_value = par[arg["clean_name"]]
        templates = (arg.get("info") or {}).get("template") # Note: .info might be None
        if not par_value or not templates:
            continue

        # use the first template that matches
        if isinstance(templates, str):
            templates = [templates]
        for template in templates:
            template_glob = template.replace("[sample_name]", par["run_name"])
            files = sorted(glob.glob(os.path.join(par["output_dir"], template_glob)))
            if files:
                break

        # which files are generated depends on the assay, so this is not an error
        if not files:
            print(f"Warning: the pipeline did not generate an output for {arg['name']}.", flush=True)
        elif arg["multiple"]:
            # replace '*' in the output path with the name of the file, without run name and extension
            for file in files:
                name = os.path.splitext(os.path.basename(file))[0].removeprefix(f"{par['run_name']}_")
                shutil.copy(file, par_value[0].replace("*", name))
        elif len(files) > 1:
            raise ValueError(f"Expected a single output file for {arg['name']}, but found multiple: {files}")
        else:
            shutil.copy(files[0], par_value)


def main(par: dict[str, Any], meta: dict[str, Any], temp_dir: str):
    config = read_config(meta["config"])
    par = process_params(par, config)
    memory, cpus = get_resources(meta)

    cwl_file = generate_cwl_file(memory, cpus, temp_dir)
    config_file = generate_config_file(par, config, meta, temp_dir)

    os.makedirs(par["output_dir"], exist_ok=True)
    run_pipeline(par, cwl_file, config_file, memory, cpus, temp_dir)
    copy_outputs(par, config)

if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="cwl-bd_rhapsody-", dir=meta["temp_dir"]) as temp_dir:
        main(par, meta, temp_dir)

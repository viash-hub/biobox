import os
import re
import subprocess
import tempfile
from typing import Any
import yaml
import shutil

## VIASH START
par = {
    "genome_fasta": [],
    "gtf": [],
    "extra_sequences": None,
    "transcription_factor_motif_pfm": None,
    "mitochondrial_contigs": ["chrM", "chrMT", "M", "MT"],
    "filtering_off": False,
    "disable_readthrough_filtering": False,
    "filter_pars": False,
    "combine_same_gene_names": False,
    "wta_only_index": False,
    "disable_fasta_validation": False,
    "repair_gtf": False,
    "gtf_validation_complete_mode": False,
    "extra_star_params": None,
    "reference_archive": "output.tar.gz",
}
meta = {
    "config": "target/nextflow/bd_rhapsody/bd_rhapsody_make_reference/.config.vsh.yaml",
    "resources_dir": os.path.abspath("src/bd_rhapsody/bd_rhapsody_make_reference"),
    "temp_dir": os.getenv("VIASH_TEMP"),
    "memory_mb": None,
    "cpus": None
}
## VIASH END

CWL_FILE = "/var/bd_rhapsody_cwl/v4.0/Extra_Utilities/make_rhap_reference_4.0.cwl"

# The reference generator fails if a FASTA file has another extension than these,
# or if a compressed file does not end with .gz. The first extension is added to
# the name of files that have another extension.
EXPECTED_EXTENSIONS = {
    "Genome_fasta": (".fa", ".fasta", ".fna"),
    "Extra_sequences": (".fa", ".fasta", ".fna"),
    "Gtf": (".gtf",),
}

def clean_arg(argument):
    argument["clean_name"] = re.sub("^-*", "", argument["name"])
    return argument

def read_config(path: str) -> dict[str, Any]:
    with open(path, "r") as f:
        config = yaml.safe_load(f)
    
    config["all_arguments"] = [
        clean_arg(arg)
        for grp in config["argument_groups"]
        for arg in grp["arguments"]
    ]
    
    return config

def process_params(par: dict[str, Any], config: dict[str, Any]) -> dict[str, Any]:
    # check input parameters
    assert par["genome_fasta"], "Pass at least one set of inputs to --genome_fasta."
    assert par["gtf"], "Pass at least one set of inputs to --gtf."
    assert par["reference_archive"].endswith(".tar.gz"), "Output reference_archive must end with .tar.gz."

    # make paths absolute
    for argument in config["all_arguments"]:
        if par[argument["clean_name"]] and argument["type"] == "file":
            if isinstance(par[argument["clean_name"]], list):
                par[argument["clean_name"]] = [ os.path.abspath(f) for f in par[argument["clean_name"]] ]
            else:
                par[argument["clean_name"]] = os.path.abspath(par[argument["clean_name"]])
    
    return par

def is_gzipped(path: str) -> bool:
    with open(path, "rb") as f:
        return f.read(2) == b"\x1f\x8b"

def basename_with_extension(path: str, config_key: str) -> str:
    name = os.path.basename(path)
    extensions = EXPECTED_EXTENSIONS.get(config_key)
    if not extensions:
        return name
    name = name.removesuffix(".gz")
    if not name.endswith(extensions):
        name += extensions[0]
    # look at the contents, because the original name can be wrong
    return name + (".gz" if is_gzipped(path) else "")

def generate_config(par: dict[str, Any], meta: dict[str, Any], config: dict[str, Any]) -> str:
    """Generate the input parameters of the CWL tool."""
    cwl_inputs = {}
    for argument in config["all_arguments"]:
        config_key = (argument.get("info") or {}).get("config_key") # Note: .info might be None
        value = par[argument["clean_name"]]
        if not value or not config_key:
            continue
        if argument["type"] == "file":
            # all input files accept multiple values
            value = [
                {
                    "class": "File",
                    "location": path,
                    "basename": basename_with_extension(path, config_key),
                }
                for path in value
            ]
        cwl_inputs[config_key] = value

    if meta["cpus"]:
        cwl_inputs["Maximum_threads"] = int(meta["cpus"])

    return yaml.safe_dump(cwl_inputs, sort_keys=False)

def main(par: dict[str, Any], meta: dict[str, Any]):
    config = read_config(meta["config"])
        
    # Preprocess params
    par = process_params(par, config)

    # Create output dir if not exists
    outdir = os.path.dirname(par["reference_archive"])
    os.makedirs(outdir, exist_ok=True)

    ## Run pipeline
    with tempfile.TemporaryDirectory(prefix="cwl-bd_rhapsody_wta-", dir=meta["temp_dir"]) as temp_dir:
        # Create params file
        config_file = os.path.join(temp_dir, "config.yml")
        config_content = generate_config(par, meta, config)
        with open(config_file, "w") as f:
            f.write(config_content)

        cmd = [
            "cwl-runner",
            "--no-container",
            "--preserve-entire-environment",
            "--outdir",
            temp_dir,
            "--tmpdir-prefix",
            os.path.join(temp_dir, ""),
            CWL_FILE,
            config_file
        ]

        print("> " + " ".join(cmd), flush=True)
        _ = subprocess.check_call(
            cmd,
            cwd=temp_dir
        )

        shutil.move(os.path.join(temp_dir, "Rhap_reference.tar.gz"), par["reference_archive"])

if __name__ == "__main__":
    main(par, meta)

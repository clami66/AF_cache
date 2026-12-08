#!/usr/bin/env python
# Copyright 2021 DeepMind Technologies Limited
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Full AlphaFold protein structure prediction script."""

import enum
import json
import os
import pathlib
import pickle
import random
import shutil
import sys
import time
from typing import Any, Dict, Mapping, Union

from absl import app
from absl import flags
from absl import logging
from alphafold.common import protein
from alphafold.common import residue_constants
from alphafold.data import pipeline
from alphafold.data import pipeline_multimer
from alphafold.data import templates
from alphafold.data.tools import hhsearch
from alphafold.data.tools import hmmsearch
from alphafold.model import config
from alphafold.model import data
from alphafold.model import model
from alphafold.relax import relax
import jax
import jax.numpy as jnp
import numpy as np

# The same random numbers for a given --random_seed in every jax version. jax 0.5
# changed its default random number scheme (jax_threefry_partitionable = True); without
# this line a seed would give other predictions in a newer jax than in jax 0.4.
try:
    jax.config.update("jax_threefry_partitionable", False)
except Exception as e:  # a jax version without this option
    logging.warning("Could not set jax_threefry_partitionable=False: %s", e)

# Internal import (7716).

logging.set_verbosity(logging.INFO)


@enum.unique
class ModelsToRelax(enum.Enum):
    ALL = 0
    BEST = 1
    NONE = 2


flags.DEFINE_list(
    "fasta_paths",
    None,
    "Paths to FASTA files, each containing a prediction "
    "target that will be folded one after another. If a FASTA file contains "
    "multiple sequences, then it will be folded as a multimer. Paths should be "
    "separated by commas. All FASTA paths must have a unique basename as the "
    "basename is used to name the output directories for each prediction.",
)

flags.DEFINE_string("data_dir", None, "Path to directory of supporting data.")
flags.DEFINE_string(
    "output_dir", None, "Path to a directory that will " "store the results."
)
flags.DEFINE_string(
    "jackhmmer_binary_path",
    shutil.which("jackhmmer"),
    "Path to the JackHMMER executable.",
)
flags.DEFINE_string(
    "hhblits_binary_path", shutil.which("hhblits"), "Path to the HHblits executable."
)
flags.DEFINE_string(
    "hhsearch_binary_path", shutil.which("hhsearch"), "Path to the HHsearch executable."
)
flags.DEFINE_string(
    "hmmsearch_binary_path",
    shutil.which("hmmsearch"),
    "Path to the hmmsearch executable.",
)
flags.DEFINE_string(
    "hmmbuild_binary_path", shutil.which("hmmbuild"), "Path to the hmmbuild executable."
)
flags.DEFINE_string(
    "kalign_binary_path", shutil.which("kalign"), "Path to the Kalign executable."
)
flags.DEFINE_string(
    "mmseqs2_binary_path", None, "Path to the MMseqs2 executable (GPU version)."
)
flags.DEFINE_string(
    "mmseqs2_uniref_database_path",
    None,
    "Path to the Uniref30 " "database for use by MMseqs2.",
)
flags.DEFINE_string(
    "mmseqs2_env_database_path",
    None,
    "Path to the environmental " "database for use by MMseqs2.",
)
flags.DEFINE_boolean("mmseqs2_gpu", False, "Use GPU version of mmseqs2")
flags.DEFINE_string(
    "uniref90_database_path",
    None,
    "Path to the Uniref90 " "database for use by JackHMMER.",
)
flags.DEFINE_string(
    "mgnify_database_path", None, "Path to the MGnify " "database for use by JackHMMER."
)
flags.DEFINE_string(
    "bfd_database_path", None, "Path to the BFD " "database for use by HHblits."
)
flags.DEFINE_string(
    "small_bfd_database_path",
    None,
    "Path to the small " 'version of BFD used with the "reduced_dbs" preset.',
)
flags.DEFINE_string(
    "uniref30_database_path",
    None,
    "Path to the UniRef30 " "database for use by HHblits.",
)
flags.DEFINE_string(
    "uniprot_database_path",
    None,
    "Path to the Uniprot " "database for use by JackHMMer.",
)
flags.DEFINE_string(
    "pdb70_database_path", None, "Path to the PDB70 " "database for use by HHsearch."
)
flags.DEFINE_string(
    "pdb_seqres_database_path",
    None,
    "Path to the PDB " "seqres database for use by hmmsearch.",
)
flags.DEFINE_string(
    "template_mmcif_dir",
    None,
    "Path to a directory with " "template mmCIF structures, each named <pdb_id>.cif",
)
flags.DEFINE_string(
    "max_template_date",
    None,
    "Maximum template release date "
    "to consider. Important if folding historical test sets.",
)
flags.DEFINE_string(
    "obsolete_pdbs_path",
    None,
    "Path to file containing a "
    "mapping from obsolete PDB IDs to the PDB IDs of their "
    "replacements.",
)
flags.DEFINE_string(
    "pickle_cache", None, "Path to a cache directory for monomer .pkl features"
)
flags.DEFINE_string(
    "jax_compile_cache_dir",
    None,
    "Path to a directory for the JAX persistent compilation cache. When set, "
    "compiled XLA executables are reused across chunks/processes with the same "
    "pad shape, which saves the compile time (50-130 s on A100) of each new "
    "AF2 chunk. A shared filesystem path lets multiple nodes share the cache.",
)
flags.DEFINE_enum(
    "matmul_precision",
    "default",
    ["default", "highest", "float32", "tensorfloat32", "bfloat16"],
    "JAX default matmul precision. 'default' leaves JAX's setting unchanged "
    "(fastest for AF2 in our benchmarks). "
    "'tensorfloat32' was 5-25% slower for AF2 on A100 in our benchmarks; "
    "'bfloat16' is not validated for AF2 weights.",
)

flags.DEFINE_enum(
    "db_preset",
    "full_dbs",
    ["full_dbs", "reduced_dbs"],
    "Choose preset MSA database configuration - "
    "smaller genetic database config (reduced_dbs) or "
    "full genetic database config  (full_dbs)",
)
flags.DEFINE_enum(
    "model_preset",
    "monomer",
    [
        "monomer",
        "monomer_casp14",
        "monomer_ptm",
        "multimer",
        "multimer_v1",
        "multimer_v2",
        "multimer_v3",
    ],
    "Choose preset model configuration - the monomer model, "
    "the monomer model with extra ensembling, monomer model with "
    "pTM head, or multimer model",
)
flags.DEFINE_boolean(
    "benchmark",
    False,
    "Run multiple JAX model evaluations "
    "to obtain a timing that excludes the compilation time, "
    "which should be more indicative of the time required for "
    "inferencing many proteins.",
)
flags.DEFINE_integer(
    "random_seed",
    None,
    "The random seed for the data "
    "pipeline. By default, this is randomly generated. Note "
    "that even if this is set, Alphafold may still not be "
    "deterministic, because processes like GPU inference are "
    "nondeterministic.",
)
flags.DEFINE_integer(
    "num_multimer_predictions_per_model",
    5,
    "How many "
    "predictions (each with a different random seed) will be "
    "generated per model. E.g. if this is 2 and there are 5 "
    "models then there will be 10 predictions per input. "
    "Note: this FLAG only applies if model_preset=multimer",
)
flags.DEFINE_integer(
    "num_monomer_predictions_per_model",
    1,
    "How many "
    "predictions (each with a different random seed) will be "
    "generated per monomer model. E.g. if this is 2 and there are 5 "
    "models then there will be 10 predictions per input. "
    "Note: this FLAG only applies if model_preset=monomer",
)
flags.DEFINE_integer(
    "nstruct_start",
    1,
    "model to start with, can be used to parallelize jobs, "
    "e.g --nstruct 20 --nstruct_start 20 will only make model _20"
    "e.g --nstruct 21 --nstruct_start 20 will make model _20 and _21 etc.",
)
flags.DEFINE_boolean(
    "use_precomputed_msas",
    True,
    "Whether to read MSAs that "
    "have been written to disk instead of running the MSA "
    "tools. The MSA files are looked up in the output "
    "directory, so it must stay the same between multiple "
    "runs that are to reuse the MSAs. WARNING: This will not "
    "check if the sequence, database or configuration have "
    "changed.",
)
flags.DEFINE_integer("max_recycles", 3, "Max recycles")
flags.DEFINE_integer("uniprot_max_hits", 50000, "Max hits in uniprot MSA")
flags.DEFINE_integer("mgnify_max_hits", 500, "Max hits in uniprot MSA")
flags.DEFINE_integer("uniref_max_hits", 10000, "Max hits in uniprot MSA")
flags.DEFINE_integer("bfd_max_hits", 10000, "Max hits in uniprot MSA")
flags.DEFINE_float("early_stop_tolerance", 0.5, "early stopping threshold")
flags.DEFINE_enum_class(
    "models_to_relax",
    ModelsToRelax.BEST,
    ModelsToRelax,
    "The models to run the final relaxation step on. "
    "If `all`, all models are relaxed, which may be time "
    "consuming. If `best`, only the most confident model "
    "is relaxed. If `none`, relaxation is not run. Turning "
    "off relaxation might result in predictions with "
    "distracting stereochemical violations but might help "
    "in case you are having issues with the relaxation "
    "stage.",
)
flags.DEFINE_boolean(
    "use_gpu_relax",
    None,
    "Whether to relax on GPU. "
    "Relax on GPU can be much faster than CPU, so it is "
    "recommended to enable if possible. GPUs must be available"
    " if this setting is enabled.",
)
flags.DEFINE_boolean(
    "dropout", False, "Turn on drop out during inference to get more diversity"
)
flags.DEFINE_list(
    "dropout_rates",
    [0.15, 0.25],
    "List of two dropout rates for msa_row_attention_with_pair_bias and triangle_*",
)
flags.DEFINE_boolean(
    "cross_chain_templates",
    False,
    "Whether to include cross-chain distances in multimer templates",
)
flags.DEFINE_boolean(
    "cross_chain_templates_only",
    False,
    "Whether to include cross-chain distances in multimer templates",
)
flags.DEFINE_boolean(
    "separate_homomer_msas",
    False,
    "Whether to force separate processing of homomer MSAs",
)
flags.DEFINE_boolean("no_uniref", False, "Do not run/use Uniref90 alignments")
flags.DEFINE_boolean("no_mgnify", False, "Do not run/use mgnify alignments")
flags.DEFINE_boolean(
    "no_feature_pickle", False, "Do not save feature.pkl in the output folder"
)
flags.DEFINE_boolean(
    "reduce_outputs",
    False,
    "Save fewer dictionary elements in results pickles and skips unnecessary files to save disk space",
)
flags.DEFINE_list(
    "models_to_use", None, "specify which models in model_preset that should be run"
)
flags.DEFINE_boolean(
    "alignments_only",
    False,
    "Whether to generate only alignments. "
    "Only alignments will be generated by the data pipeline, "
    "the modelling will not be performed",
)
flags.DEFINE_integer(
    "redundancy_reduce_templates",
    100,
    "Percentage of redundancy reduction for template hits",
)
flags.DEFINE_list(
    "pad_to_size",
    [None, None],
    "Pad input features to a given seq. length x MSA depth. "
    "This is useful when processing multiple sequences at once to avoid re-compiling the models",
)
flags.DEFINE_boolean(
    "templates", True, "Enable template search in monomer and multimer pipeline"
)
flags.DEFINE_enum(
    "fast_kernels",
    "off",
    ["off", "auto", "on"],
    "Experimental. Use ColabFold's fused GPU kernels (colabfold-kernels package) for "
    "attention, LayerNorm and triangle multiplication in AlphaFold-Multimer. "
    "off: the standard code. on: use the kernels, stop with an error if they cannot "
    "run here. auto: use them if they can run here, otherwise the standard code. "
    "They need jax >= 0.5.3, the colabfold-kernels package and an NVIDIA GPU with "
    "compute capability >= 8.0 (e.g. A100). Predictions are not bit-identical to off.",
)

FLAGS = flags.FLAGS

MAX_TEMPLATE_HITS = 20
RELAX_MAX_ITERATIONS = 0
RELAX_ENERGY_TOLERANCE = 2.39
RELAX_STIFFNESS = 10.0
RELAX_EXCLUDE_RESIDUES = []
RELAX_MAX_OUTER_ITERATIONS = 3


def _check_flag(flag_name: str, other_flag_name: str, should_be_set: bool):
    if should_be_set != bool(FLAGS[flag_name].value):
        verb = "be" if should_be_set else "not be"
        raise ValueError(
            f"{flag_name} must {verb} set when running with "
            f'"--{other_flag_name}={FLAGS[other_flag_name].value}".'
        )


FAST_KERNELS_MIN_COMPUTE_CAPABILITY = 80  # NVIDIA compute capability 8.0


def _fast_kernels_problem():
    """Checks whether the fused kernels (--fast_kernels) can run here.

    Returns (problem, compute_capability): problem is None if they can run, otherwise
    a text that says what is missing. The last check compiles and runs one small
    kernel, so a broken setup shows up here and not in the middle of a prediction.
    """
    import importlib.util

    import jax

    if importlib.util.find_spec("colabfold_kernels") is None:
        return "the colabfold-kernels package is not installed", None
    try:
        from jax.experimental.pallas import triton  # noqa: F401
    except ImportError:
        return (
            f"jax {jax.__version__} has no Pallas/Triton backend (jax >= 0.5.3 is needed)",
            None,
        )
    try:
        devices = jax.devices("gpu")
    except RuntimeError:
        devices = []
    if not devices:
        return "JAX sees no GPU", None
    capability = getattr(devices[0], "compute_capability", None)
    if capability is None:
        return f"{devices[0].device_kind} is not an NVIDIA CUDA GPU", None
    capability = str(capability)
    capability = (
        int(round(float(capability) * 10)) if "." in capability else int(capability)
    )
    if capability < FAST_KERNELS_MIN_COMPUTE_CAPABILITY:
        return (
            f"{devices[0].device_kind} has compute capability {capability / 10:.1f}, "
            f"the kernels need {FAST_KERNELS_MIN_COMPUTE_CAPABILITY / 10:.1f} or newer",
            capability,
        )
    try:
        from alphafold.model import fused_kernels

        kernel = fused_kernels.layer_norm({"use_pallas": True}, jnp.bfloat16)
        if kernel is None:
            raise RuntimeError("colabfold-kernels offered no bf16 LayerNorm kernel")
        kernel(
            jnp.ones((64, 128), jnp.bfloat16),
            jnp.ones((128,), jnp.float32),
            jnp.zeros((128,), jnp.float32),
            eps=1e-5,
        ).block_until_ready()
    except Exception as e:  # anything that fails here would also fail in the model
        return f"a test kernel failed on {devices[0].device_kind}: {e}", capability
    return None, capability


def _resolve_fast_kernels(run_multimer_system: bool):
    """Returns the GPU's compute capability if the fused kernels will be used, else None."""
    mode = FLAGS.fast_kernels
    if mode == "off":
        logging.info("Fused kernels: off (--fast_kernels=off)")
        return None
    if not run_multimer_system:
        logging.info(
            "Fused kernels: off (monomer models run in fp32, the kernels need bf16)"
        )
        return None
    problem, capability = _fast_kernels_problem()
    if problem is None:
        import importlib.metadata

        try:
            version = importlib.metadata.version("colabfold-kernels")
        except importlib.metadata.PackageNotFoundError:
            version = "unknown version"
        logging.info(
            "Fused kernels: ON (--fast_kernels=%s, colabfold-kernels %s, GPU compute "
            "capability %.1f)",
            mode,
            version,
            capability / 10,
        )
        return capability
    if mode == "on":
        raise ValueError(f"--fast_kernels=on, but {problem}.")
    logging.warning("Fused kernels: off (--fast_kernels=auto, but %s)", problem)
    return None


def _jnp_to_np(output: Dict[str, Any]) -> Dict[str, Any]:
    """Recursively changes jax arrays to numpy arrays."""
    for k, v in output.items():
        if isinstance(v, dict):
            output[k] = _jnp_to_np(v)
        elif isinstance(v, jnp.ndarray):
            output[k] = np.array(v)
    return output


def predict_structure(
    fasta_path: str,
    fasta_name: str,
    output_dir_base: str,
    data_pipeline: Union[pipeline.DataPipeline, pipeline_multimer.DataPipeline],
    run_multimer_system: bool,
    num_ensemble: int,
    num_predictions_per_model: int,
    benchmark: bool,
    models_to_relax: ModelsToRelax,
    alignments_only: bool,
):
    """Predicts structure using AlphaFold for the given sequence."""
    logging.info("Predicting %s", fasta_name)
    timings = {}
    output_dir = os.path.join(output_dir_base, fasta_name)
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    msa_output_dir = os.path.join(output_dir, "msas")
    if not os.path.exists(msa_output_dir):
        os.makedirs(msa_output_dir)

    # Get features.
    t_0 = time.time()
    feature_dict = data_pipeline.process(
        input_fasta_path=fasta_path, msa_output_dir=msa_output_dir
    )
    timings["features"] = time.time() - t_0

    if alignments_only:
        logging.info("Finished running alignments, exiting now")
        return

    if not FLAGS.no_feature_pickle:
        # Write out features as a pickled dictionary.
        features_output_path = os.path.join(output_dir, "features.pkl")
        # faster than using deepcopy
        if "original_seq_length" in feature_dict:
            feature_dict_to_disk = pickle.loads(pickle.dumps(feature_dict, -1))
            o_seq_l = feature_dict["original_seq_length"]
            o_msa_d = np.where(~feature_dict_to_disk["msa_mask"].any(axis=1))[0][0]
            feature_dict_to_disk["bert_mask"] = np.delete(
                feature_dict_to_disk["bert_mask"], np.s_[o_msa_d:], 0
            )
            feature_dict_to_disk["bert_mask"] = np.delete(
                feature_dict_to_disk["bert_mask"], np.s_[o_seq_l:], 1
            )
            feature_dict_to_disk["msa_mask"] = np.delete(
                feature_dict_to_disk["msa_mask"], np.s_[o_msa_d:], 0
            )
            feature_dict_to_disk["msa_mask"] = np.delete(
                feature_dict_to_disk["msa_mask"], np.s_[o_seq_l:], 1
            )
            feature_dict_to_disk["all_atom_positions"] = np.delete(
                feature_dict_to_disk["all_atom_positions"], np.s_[o_seq_l:], 0
            )

            if (
                "msa" in feature_dict_to_disk
                and "deletion_matrix" in feature_dict_to_disk
            ):
                feature_dict_to_disk["msa"] = np.delete(
                    feature_dict_to_disk["msa"], np.s_[o_msa_d:], 0
                )
                feature_dict_to_disk["msa"] = np.delete(
                    feature_dict_to_disk["msa"], np.s_[o_seq_l:], 1
                )
                feature_dict_to_disk["deletion_matrix"] = np.delete(
                    feature_dict_to_disk["deletion_matrix"], np.s_[o_msa_d:], 0
                )
                feature_dict_to_disk["deletion_matrix"] = np.delete(
                    feature_dict_to_disk["deletion_matrix"], np.s_[o_seq_l:], 1
                )

            with open(features_output_path, "wb") as f:
                pickle.dump(feature_dict_to_disk, f, protocol=4)
        else:
            with open(features_output_path, "wb") as f:
                pickle.dump(feature_dict, f, protocol=4)
    global model_runners
    if not model_runners:
        model_runners, amber_relaxer = get_models(
            run_multimer_system=run_multimer_system,
            num_ensemble=num_ensemble,
            num_predictions_per_model=num_predictions_per_model,
        )

    random_seed = (
        FLAGS.random_seed
        if FLAGS.random_seed
        else random.randrange(sys.maxsize // len(model_runners))
    )
    logging.info("Using random seed %d for the data pipeline", random_seed)

    unrelaxed_pdbs = {}
    unrelaxed_proteins = {}
    relaxed_pdbs = {}
    relax_metrics = {}
    ranking_confidences = {}

    # Run the models.
    num_models = len(model_runners)
    for model_index, (model_name, model_runner) in enumerate(model_runners.items()):
        logging.info("Running model %s on %s", model_name, fasta_name)
        t_0 = time.time()
        model_random_seed = model_index + random_seed * num_models
        processed_feature_dict = model_runner.process_features(
            feature_dict,
            random_seed=model_random_seed,
            pad_length=int(FLAGS.pad_to_size[0]) if FLAGS.pad_to_size[0] else None,
        )
        timings[f"process_features_{model_name}"] = time.time() - t_0

        t_0 = time.time()
        prediction_result = model_runner.predict(
            processed_feature_dict, random_seed=model_random_seed
        )

        t_diff = time.time() - t_0
        timings[f"predict_and_compile_{model_name}"] = t_diff
        logging.info(
            "Total JAX model %s on %s predict time (includes compilation time, see --benchmark): %.1fs",
            model_name,
            fasta_name,
            t_diff,
        )

        if benchmark:
            t_0 = time.time()
            model_runner.predict(processed_feature_dict, random_seed=model_random_seed)
            t_diff = time.time() - t_0
            timings[f"predict_benchmark_{model_name}"] = t_diff
            logging.info(
                "Total JAX model %s on %s predict time (excludes compilation time): %.1fs",
                model_name,
                fasta_name,
                t_diff,
            )

        plddt = prediction_result["plddt"]
        ranking_confidences[model_name] = prediction_result["ranking_confidence"]

        # Remove jax dependency from results.
        np_prediction_result = _jnp_to_np(dict(prediction_result))

        # Save the model outputs.
        result_output_path = os.path.join(output_dir, f"result_{model_name}.pkl")

        if FLAGS.reduce_outputs:
            keep = [
                "distogram",
                "predicted_aligned_error",
                "plddt",
                "ptm",
                "iptm",
                "ranking_confidence",
            ]
            np_prediction_result = {
                k: v for k, v in np_prediction_result.items() if k in keep
            }

        with open(result_output_path, "wb") as f:
            pickle.dump(np_prediction_result, f, protocol=4)

        # Add the predicted LDDT in the b-factor column.
        # Note that higher predicted LDDT value means higher model confidence.
        plddt_b_factors = np.repeat(
            plddt[:, None], residue_constants.atom_type_num, axis=-1
        )

        unrelaxed_protein = protein.from_prediction(
            features=processed_feature_dict,
            result=prediction_result,
            b_factors=plddt_b_factors,
            remove_leading_feature_dimension=not model_runner.multimer_mode,
        )

        unrelaxed_proteins[model_name] = unrelaxed_protein
        unrelaxed_pdbs[model_name] = protein.to_pdb(unrelaxed_protein)
        unrelaxed_pdb_path = os.path.join(output_dir, f"unrelaxed_{model_name}.pdb")
        with open(unrelaxed_pdb_path, "w") as f:
            f.write(unrelaxed_pdbs[model_name])

    # Rank by model confidence.
    ranked_order = [
        model_name
        for model_name, confidence in sorted(
            ranking_confidences.items(), key=lambda x: x[1], reverse=True
        )
    ]

    # Relax predictions.
    if models_to_relax == ModelsToRelax.BEST:
        to_relax = [ranked_order[0]]
    elif models_to_relax == ModelsToRelax.ALL:
        to_relax = ranked_order
    elif models_to_relax == ModelsToRelax.NONE:
        to_relax = []

    for model_name in to_relax:
        t_0 = time.time()
        relaxed_pdb_str, _, violations = amber_relaxer.process(
            prot=unrelaxed_proteins[model_name]
        )
        relax_metrics[model_name] = {
            "remaining_violations": violations,
            "remaining_violations_count": sum(violations),
        }
        timings[f"relax_{model_name}"] = time.time() - t_0

        relaxed_pdbs[model_name] = relaxed_pdb_str

        # Save the relaxed PDB.
        relaxed_output_path = os.path.join(output_dir, f"relaxed_{model_name}.pdb")
        with open(relaxed_output_path, "w") as f:
            f.write(relaxed_pdb_str)

    # Write out relaxed PDBs in rank order.
    for idx, model_name in enumerate(ranked_order):
        ranked_output_path = os.path.join(output_dir, f"ranked_{idx}.pdb")
        if not os.path.exists(ranked_output_path):
            if model_name in relaxed_pdbs:
                os.symlink(f"relaxed_{model_name}.pdb", ranked_output_path)
            else:
                os.symlink(f"unrelaxed_{model_name}.pdb", ranked_output_path)

    ranking_output_path = os.path.join(output_dir, "ranking_debug.json")
    with open(ranking_output_path, "w") as f:
        label = "iptm+ptm" if "iptm" in prediction_result else "plddts"
        f.write(
            json.dumps({label: ranking_confidences, "order": ranked_order}, indent=4)
        )

    logging.info("Final timings for %s: %s", fasta_name, timings)

    if not FLAGS.reduce_outputs:
        timings_output_path = os.path.join(output_dir, "timings.json")
        with open(timings_output_path, "w") as f:
            f.write(json.dumps(timings, indent=4))
        if models_to_relax != ModelsToRelax.NONE:
            relax_metrics_path = os.path.join(output_dir, "relax_metrics.json")
            with open(relax_metrics_path, "w") as f:
                f.write(json.dumps(relax_metrics, indent=4))


def get_models(run_multimer_system, num_ensemble, num_predictions_per_model):
    model_runners = {}
    model_names = config.MODEL_PRESETS[FLAGS.model_preset]
    if FLAGS.models_to_use:
        model_names = [m for m in model_names if m in FLAGS.models_to_use]
    if len(model_names) == 0:
        raise ValueError(
            f"No models to run: {FLAGS.models_to_use} is not in {config.MODEL_PRESETS[FLAGS.model_preset]}"
        )
    # experimental fused GPU kernels (--fast_kernels); None = standard code
    fast_kernels_capability = _resolve_fast_kernels(run_multimer_system)
    for model_name in model_names:
        model_config = config.model_config(model_name)
        if run_multimer_system:
            model_config.model.num_ensemble_eval = num_ensemble
            if fast_kernels_capability is not None:
                model_config.model.global_config.use_pallas = True
                model_config.model.global_config.compute_capability = (
                    fast_kernels_capability
                )
            if FLAGS.cross_chain_templates:
                logging.info("Turning cross-chain templates ON (use at your own risk)")
                model_config.model.embeddings_and_evoformer.cross_chain_templates = True
            if FLAGS.cross_chain_templates_only:
                logging.info(
                    "Turning cross-chain templates ON, in-chain templates OFF (use at your own risk)"
                )
                model_config.model.embeddings_and_evoformer.cross_chain_templates = (
                    False
                )
                model_config.model.embeddings_and_evoformer.cross_chain_templates_only = (
                    True
                )
        else:
            model_config.data.eval.num_ensemble = num_ensemble
        if FLAGS.dropout_rates:
            FLAGS.dropout_rates = [
                float(FLAGS.dropout_rates[0]),
                float(FLAGS.dropout_rates[1]),
            ]
            logging.info(f"Changing monomer dropout rates to: {FLAGS.dropout_rates}")
            model_config.model.embeddings_and_evoformer.evoformer.msa_row_attention_with_pair_bias.dropout_rate = FLAGS.dropout_rates[
                0
            ]
            model_config.model.embeddings_and_evoformer.evoformer.triangle_attention_ending_node.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.evoformer.triangle_attention_starting_node.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.evoformer.triangle_multiplication_incoming.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.evoformer.triangle_multiplication_outgoing.dropout_rate = FLAGS.dropout_rates[
                1
            ]

            model_config.model.embeddings_and_evoformer.template.template_pair_stack.triangle_attention_ending_node.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.template.template_pair_stack.triangle_attention_starting_node.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.template.template_pair_stack.triangle_multiplication_incoming.dropout_rate = FLAGS.dropout_rates[
                1
            ]
            model_config.model.embeddings_and_evoformer.template.template_pair_stack.triangle_multiplication_outgoing.dropout_rate = FLAGS.dropout_rates[
                1
            ]

        model_config.model.num_recycle = FLAGS.max_recycles
        model_config.model.global_config.eval_dropout = FLAGS.dropout
        model_config.model.recycle_early_stop_tolerance = FLAGS.early_stop_tolerance
        logging.info(f"Setting max_recycles to {model_config.model.num_recycle}")
        logging.info(
            f"Setting early stop tolerance to {model_config.model.recycle_early_stop_tolerance}"
        )
        logging.info(
            f"Setting dropout to {model_config.model.global_config.eval_dropout}"
        )

        amber_relaxer = None

        if not FLAGS.alignments_only:
            model_params = data.get_model_haiku_params(
                model_name=model_name, data_dir=FLAGS.data_dir
            )
            model_runner = model.RunModel(model_config, model_params)
            for i in range(FLAGS.nstruct_start, num_predictions_per_model + 1):
                model_runners[f"{model_name}_pred_{i}"] = model_runner

            logging.info(
                "Have %d models: %s", len(model_runners), list(model_runners.keys())
            )

            amber_relaxer = relax.AmberRelaxation(
                max_iterations=RELAX_MAX_ITERATIONS,
                tolerance=RELAX_ENERGY_TOLERANCE,
                stiffness=RELAX_STIFFNESS,
                exclude_residues=RELAX_EXCLUDE_RESIDUES,
                max_outer_iterations=RELAX_MAX_OUTER_ITERATIONS,
                use_gpu=FLAGS.use_gpu_relax,
            )

    return model_runners, amber_relaxer


def main(argv):
    if len(argv) > 1:
        raise app.UsageError("Too many command-line arguments.")

    # Enable JAX persistent compile cache and matmul precision before any
    # model code builds a jit cache key. Done in main() (not at import time)
    # so the flags have already been parsed.
    import jax
    if FLAGS.jax_compile_cache_dir:
        os.makedirs(FLAGS.jax_compile_cache_dir, exist_ok=True)
        jax.config.update("jax_compilation_cache_dir", FLAGS.jax_compile_cache_dir)
        jax.config.update("jax_persistent_cache_min_entry_size_bytes", 0)
        jax.config.update("jax_persistent_cache_min_compile_time_secs", 1)
        logging.info(f"JAX compile cache: {FLAGS.jax_compile_cache_dir}")
    if FLAGS.matmul_precision != "default":
        jax.config.update("jax_default_matmul_precision", FLAGS.matmul_precision)
        logging.info(f"JAX matmul precision: {FLAGS.matmul_precision}")

    for tool_name in (
        "jackhmmer",
        "hhblits",
        "hhsearch",
        "hmmsearch",
        "hmmbuild",
        "kalign",
    ):  # , 'mmseqs2'):
        if not FLAGS[f"{tool_name}_binary_path"].value:
            raise ValueError(
                f'Could not find path to the "{tool_name}" binary. Make '
                "sure it is installed on your system."
            )

    use_small_bfd = FLAGS.db_preset == "reduced_dbs"
    run_multimer_system = "multimer" in FLAGS.model_preset

    if FLAGS.model_preset == "monomer_casp14":
        num_ensemble = 8
    else:
        num_ensemble = 1

    # Check for duplicate FASTA file names.
    fasta_names = [pathlib.Path(p).stem for p in FLAGS.fasta_paths]
    if len(fasta_names) != len(set(fasta_names)):
        raise ValueError("All FASTA paths must have a unique basename.")

    if not FLAGS.templates:
        logging.info("Disabling templates")
        template_searcher = None
        template_featurizer = templates.HmmsearchHitFeaturizer(
            mmcif_dir=FLAGS.template_mmcif_dir,
            max_template_date=FLAGS.max_template_date,
            max_hits=MAX_TEMPLATE_HITS,
            kalign_binary_path=FLAGS.kalign_binary_path,
            release_dates_path=None,
            obsolete_pdbs_path=None,
        )
    elif run_multimer_system:
        logging.info("redundancy_reduce FLAG: %d", FLAGS.redundancy_reduce_templates)
        template_searcher = hmmsearch.Hmmsearch(
            binary_path=FLAGS.hmmsearch_binary_path,
            hmmbuild_binary_path=FLAGS.hmmbuild_binary_path,
            database_path=FLAGS.pdb_seqres_database_path,
            redundancy_reduce=FLAGS.redundancy_reduce_templates,
        )
        template_featurizer = templates.HmmsearchHitFeaturizer(
            mmcif_dir=FLAGS.template_mmcif_dir,
            max_template_date=FLAGS.max_template_date,
            max_hits=MAX_TEMPLATE_HITS,
            kalign_binary_path=FLAGS.kalign_binary_path,
            release_dates_path=None,
            obsolete_pdbs_path=FLAGS.obsolete_pdbs_path,
        )
    else:
        template_searcher = hhsearch.HHSearch(
            binary_path=FLAGS.hhsearch_binary_path,
            databases=[FLAGS.pdb70_database_path],
        )
        template_featurizer = templates.HhsearchHitFeaturizer(
            mmcif_dir=FLAGS.template_mmcif_dir,
            max_template_date=FLAGS.max_template_date,
            max_hits=MAX_TEMPLATE_HITS,
            kalign_binary_path=FLAGS.kalign_binary_path,
            release_dates_path=None,
            obsolete_pdbs_path=FLAGS.obsolete_pdbs_path,
        )

    monomer_data_pipeline = pipeline.DataPipeline(
        jackhmmer_binary_path=FLAGS.jackhmmer_binary_path,
        hhblits_binary_path=FLAGS.hhblits_binary_path,
        mmseqs2_binary_path=FLAGS.mmseqs2_binary_path,
        mmseqs2_uniref_database_path=FLAGS.mmseqs2_uniref_database_path,
        mmseqs2_env_database_path=FLAGS.mmseqs2_env_database_path,
        uniref90_database_path=FLAGS.uniref90_database_path,
        mgnify_database_path=FLAGS.mgnify_database_path,
        bfd_database_path=FLAGS.bfd_database_path,
        uniref30_database_path=FLAGS.uniref30_database_path,
        small_bfd_database_path=FLAGS.small_bfd_database_path,
        template_searcher=template_searcher,
        template_featurizer=template_featurizer,
        use_small_bfd=use_small_bfd,
        use_precomputed_msas=FLAGS.use_precomputed_msas,
        mgnify_max_hits=FLAGS.mgnify_max_hits,
        uniref_max_hits=FLAGS.uniref_max_hits,
        bfd_max_hits=FLAGS.bfd_max_hits,
        alignments_only=FLAGS.alignments_only,
        no_uniref=FLAGS.no_uniref,
        no_mgnify=FLAGS.no_mgnify,
        mmseqs2_gpu=FLAGS.mmseqs2_gpu,
    )

    if run_multimer_system:
        num_predictions_per_model = FLAGS.num_multimer_predictions_per_model
        data_pipeline = pipeline_multimer.DataPipeline(
            monomer_data_pipeline=monomer_data_pipeline,
            jackhmmer_binary_path=FLAGS.jackhmmer_binary_path,
            uniprot_database_path=FLAGS.uniprot_database_path,
            use_mmseqs2_align=(FLAGS.mmseqs2_binary_path is not None),
            use_precomputed_msas=FLAGS.use_precomputed_msas,
            max_uniprot_hits=FLAGS.uniprot_max_hits,
            separate_homomer_msas=FLAGS.separate_homomer_msas,
            feat_config=config.model_config("model_1_multimer_v3").eval.feat,
            pad_length=(
                [int(FLAGS.pad_to_size[0]), int(FLAGS.pad_to_size[1])]
                if FLAGS.pad_to_size[0]
                else None
            ),
            pickle_cache=FLAGS.pickle_cache,
        )
    else:
        num_predictions_per_model = FLAGS.num_monomer_predictions_per_model
        data_pipeline = monomer_data_pipeline

    global model_runners
    model_runners = None
    # Predict structure for each of the sequences.
    for i, fasta_path in enumerate(FLAGS.fasta_paths):
        fasta_name = fasta_names[i]
        predict_structure(
            fasta_path=fasta_path,
            fasta_name=fasta_name,
            output_dir_base=FLAGS.output_dir,
            data_pipeline=data_pipeline,
            run_multimer_system=run_multimer_system,
            num_predictions_per_model=num_predictions_per_model,
            num_ensemble=num_ensemble,
            benchmark=FLAGS.benchmark,
            models_to_relax=FLAGS.models_to_relax,
            alignments_only=FLAGS.alignments_only,
        )


if __name__ == "__main__":
    flags.mark_flags_as_required(
        [
            "fasta_paths",
            "output_dir",
            "data_dir",
            "template_mmcif_dir",
            "max_template_date",
            "obsolete_pdbs_path",
            "use_gpu_relax",
        ]
    )

    app.run(main)

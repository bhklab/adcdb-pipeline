from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import tqdm
from drug_embedders import ADC_Embedder


def fetch_antibody_sequences(
    data: pd.DataFrame,
    identifier: str,
) -> tuple[str, str]:
    temp = data[data["ADCdb.Antibody.ID"] == identifier]
    heavy_chain = temp["ADCdb.Antibody.Heavy.Chain.Sequence"].values[0]
    light_chain = temp["ADCdb.Antibody.Light.Chain.Sequence"].values[0]
    return heavy_chain, light_chain


def fetch_smiles(data: pd.DataFrame, identifier: str) -> str:
    temp = data[data["ADCdb.Payload.ID"] == identifier]
    return temp["ADCdb.Payload.Isomeric.SMILES"].values[0]


def is_missing(value: object) -> bool:
    return pd.isna(value) or not str(value).strip()


def write_tsv(frame: pd.DataFrame, path: str) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output_path, sep="\t", index=False)


def hard_token_limit(feature_pipeline: object) -> int:
    tokenizer_limit = int(feature_pipeline.tokenizer.model_max_length)
    config_limit = int(feature_pipeline.model.config.max_position_embeddings)
    plausible_limits = [
        limit for limit in [tokenizer_limit, config_limit] if limit < 1_000_000
    ]
    return min(plausible_limits)


def token_count(feature_pipeline: object, sequence: str) -> int:
    encoded = feature_pipeline.tokenizer(
        sequence,
        add_special_tokens=True,
        truncation=False,
        return_attention_mask=False,
    )
    return len(encoded["input_ids"])


if "snakemake" in globals():
    workflow = globals()["snakemake"]
    coldata_path = workflow.input["coldata"]
    antibody_data_path = workflow.input["antibody_metadata"]
    payload_data_path = workflow.input["payload_metadata"]
    antibody_output_path = workflow.output["antibody_embeddings"]
    payload_output_path = workflow.output["payload_embeddings"]
    joint_output_path = workflow.output["joint_embeddings"]
    coverage_output_path = workflow.output["coverage"]
    small_mol_model = workflow.params["small_mol_model"]
    antibody_model = workflow.params["antibody_model"]
    small_mol_readout = workflow.params["small_mol_readout"]
    antibody_readout = workflow.params["antibody_readout"]
else:
    coldata_path = "data/procdata/metadata/colData_raw.tsv"
    antibody_data_path = "data/procdata/metadata/antibody_metadata.tsv"
    payload_data_path = "data/procdata/metadata/payload_metadata.tsv"
    antibody_output_path = "data/procdata/embeddings/antibody_embeddings.tsv"
    payload_output_path = "data/procdata/embeddings/payload_embeddings.tsv"
    joint_output_path = "data/procdata/embeddings/joint_embeddings.tsv"
    coverage_output_path = "data/procdata/embeddings/embedding_coverage.tsv"
    small_mol_model = "seyonec/ChemBERTa-zinc-base-v1"
    antibody_model = "alchemab/antiberta2"
    small_mol_readout = "mean"
    antibody_readout = "mean"


metadata = pd.read_csv(
    coldata_path,
    usecols=[
        "ADCdb.ADC.ID",
        "ADCdb.Antibody.ID",
        "ADCdb.Antibody.Name",
        "ADCdb.Payload.ID",
        "ADCdb.Payload.Name",
        "ADCdb.Linker.ID",
        "ADCdb.Linker.Name",
    ],
    sep="\t",
)

antibody_data = pd.read_csv(
    antibody_data_path,
    usecols=[
        "ADCdb.Antibody.ID",
        "ADCdb.Antibody.Name",
        "ADCdb.Antibody.Heavy.Chain.Sequence",
        "ADCdb.Antibody.Light.Chain.Sequence",
    ],
    sep="\t",
)

payload_data = pd.read_csv(
    payload_data_path,
    sep="\t",
    usecols=[
        "ADCdb.Payload.ID",
        "ADCdb.Payload.Isomeric.SMILES",
    ],
)

if metadata["ADCdb.ADC.ID"].isna().any() or metadata["ADCdb.ADC.ID"].duplicated().any():
    raise ValueError("ADCdb.ADC.ID must be unique and non-missing")
if antibody_data["ADCdb.Antibody.ID"].duplicated().any():
    raise ValueError("ADCdb.Antibody.ID must be unique")
if payload_data["ADCdb.Payload.ID"].duplicated().any():
    raise ValueError("ADCdb.Payload.ID must be unique")

embedder = ADC_Embedder(
    join_ab_sequences=True,
    small_mol_model=small_mol_model,
    antibody_model=antibody_model,
    small_mol_readout=small_mol_readout,
    antibody_readout=antibody_readout,
)

antibody_results = defaultdict(list)
payload_results = defaultdict(list)
coverage_results = defaultdict(list)
antibody_embedding_cache: dict[str, np.ndarray] = {}
payload_embedding_cache: dict[str, np.ndarray] = {}
antibody_token_cache: dict[str, int] = {}
payload_token_cache: dict[str, int] = {}
payload_token_limit = hard_token_limit(embedder.small_mol_model)

for _, row in (progress := tqdm.tqdm(metadata.iterrows(), total=metadata.shape[0])):
    adc_id = row["ADCdb.ADC.ID"]
    antibody_id = row["ADCdb.Antibody.ID"]
    payload_id = row["ADCdb.Payload.ID"]
    progress.set_description(f"Working on ADC {adc_id}")

    if is_missing(antibody_id):
        heavy_chain, light_chain = np.nan, np.nan
    else:
        heavy_chain, light_chain = fetch_antibody_sequences(
            antibody_data,
            antibody_id,
        )
    if is_missing(payload_id):
        smiles = np.nan
    else:
        smiles = fetch_smiles(payload_data, payload_id)

    missing_heavy_chain = is_missing(heavy_chain)
    missing_light_chain = is_missing(light_chain)
    missing_smiles = is_missing(smiles)
    complete_source_inputs = not any(
        [missing_heavy_chain, missing_light_chain, missing_smiles]
    )
    if complete_source_inputs:
        expanded_antibody = " ".join(heavy_chain) + " [SEP] " + " ".join(light_chain)
        if antibody_id not in antibody_token_cache:
            antibody_token_cache[antibody_id] = token_count(
                embedder.antibody_model,
                expanded_antibody,
            )
        if payload_id not in payload_token_cache:
            payload_token_cache[payload_id] = token_count(
                embedder.small_mol_model,
                smiles,
            )
        antibody_token_count = antibody_token_cache[antibody_id]
        payload_token_count = payload_token_cache[payload_id]
    else:
        antibody_token_count = np.nan
        payload_token_count = np.nan
    payload_within_token_limit = (
        complete_source_inputs and payload_token_count <= payload_token_limit
    )
    available = complete_source_inputs and payload_within_token_limit

    coverage_results["ADCdb.ADC.ID"].append(adc_id)
    coverage_results["ADCdb.Antibody.ID"].append(antibody_id)
    coverage_results["ADCdb.Payload.ID"].append(payload_id)
    coverage_results["Heavy.Chain.Available"].append(not missing_heavy_chain)
    coverage_results["Light.Chain.Available"].append(not missing_light_chain)
    coverage_results["Payload.SMILES.Available"].append(not missing_smiles)
    coverage_results["Antibody.Token.Count"].append(antibody_token_count)
    coverage_results["Payload.Token.Count"].append(payload_token_count)
    coverage_results["Payload.Token.Limit"].append(payload_token_limit)
    coverage_results["Payload.Within.Token.Limit"].append(payload_within_token_limit)
    coverage_results["Embedding.Available"].append(available)

    if not available:
        continue

    if antibody_id not in antibody_embedding_cache:
        antibody_embedding_cache[antibody_id] = np.asarray(
            embedder.embed_antibody_chains(heavy_chain, light_chain)
        ).reshape(-1)
    if payload_id not in payload_embedding_cache:
        payload_embedding_cache[payload_id] = np.asarray(
            embedder.embed_small_molecule(smiles)
        ).reshape(-1)
    antibody_embedding = antibody_embedding_cache[antibody_id]
    payload_embedding = payload_embedding_cache[payload_id]

    antibody_results["ADCdb.ADC.ID"].append(adc_id)
    antibody_results["ADCdb.Antibody.ID"].append(antibody_id)
    for index, value in enumerate(antibody_embedding, start=1):
        antibody_results[f"Emb-{index}"].append(value)

    payload_results["ADCdb.ADC.ID"].append(adc_id)
    payload_results["ADCdb.Payload.ID"].append(payload_id)
    for index, value in enumerate(payload_embedding, start=1):
        payload_results[f"Emb-{index}"].append(value)


antibody_results = pd.DataFrame(antibody_results)
payload_results = pd.DataFrame(payload_results)
coverage_results = pd.DataFrame(coverage_results)

if antibody_results.empty or payload_results.empty:
    raise ValueError("No complete ADC records were available for embedding")
if not antibody_results["ADCdb.ADC.ID"].equals(payload_results["ADCdb.ADC.ID"]):
    raise ValueError("Antibody and payload embedding ADC IDs are misaligned")

antibody_joint = antibody_results.drop(
    labels=["ADCdb.Antibody.ID"],
    axis=1,
).rename(
    columns={
        column: f"Antibody.{column}"
        for column in antibody_results.columns
        if column.startswith("Emb-")
    }
)
payload_joint = payload_results.drop(
    labels=["ADCdb.Payload.ID"],
    axis=1,
).rename(
    columns={
        column: f"Payload.{column}"
        for column in payload_results.columns
        if column.startswith("Emb-")
    }
)
joint_embeddings = antibody_joint.merge(
    payload_joint,
    on="ADCdb.ADC.ID",
    validate="one_to_one",
    sort=False,
)

write_tsv(antibody_results, antibody_output_path)
write_tsv(payload_results, payload_output_path)
write_tsv(joint_embeddings, joint_output_path)
write_tsv(coverage_results, coverage_output_path)
